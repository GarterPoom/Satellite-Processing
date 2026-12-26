import math
import os
import struct
import tempfile
from statistics import median

import numpy as np
import rasterio
from rasterio.windows import Window
from rasterio.warp import calculate_default_transform, reproject, Resampling, transform


def get_shapefile_crs(shapefile_path: str):
    """Read the CRS from a shapefile's .prj file."""
    prj_path = os.path.splitext(shapefile_path)[0] + ".prj"
    if not os.path.isfile(prj_path):
        raise FileNotFoundError(f"Shapefile projection file not found: {prj_path}")

    with open(prj_path, "r", encoding="utf-8-sig") as prj_file:
        return rasterio.crs.CRS.from_wkt(prj_file.read())


def reproject_dem(input_dem_path: str, output_dem_path: str, target_crs):
    """Reproject a DEM to the target projected CRS using bilinear resampling."""
    with rasterio.open(input_dem_path) as src:
        if src.crs is None:
            raise ValueError(f"The DEM has no CRS: {input_dem_path}")

        transform_out, width_out, height_out = calculate_default_transform(
            src.crs,
            target_crs,
            src.width,
            src.height,
            *src.bounds,
        )
        profile = src.profile.copy()
        profile.update(
            crs=target_crs,
            transform=transform_out,
            width=width_out,
            height=height_out,
            compress="lzw",
            tiled=True,
            BIGTIFF="YES",
        )

        with rasterio.open(output_dem_path, "w", **profile) as dst:
            for band in range(1, src.count + 1):
                reproject(
                    source=rasterio.band(src, band),
                    destination=rasterio.band(dst, band),
                    src_transform=src.transform,
                    src_crs=src.crs,
                    src_nodata=src.nodata,
                    dst_transform=transform_out,
                    dst_crs=target_crs,
                    dst_nodata=src.nodata,
                    resampling=Resampling.bilinear,
                )


def read_polygon_block_bounds(shapefile_path: str):
    """Yield the bounding box for every Polygon record in a shapefile."""
    with open(shapefile_path, "rb") as shp_file:
        header = shp_file.read(100)
        if len(header) != 100:
            raise ValueError(f"Invalid or incomplete shapefile: {shapefile_path}")

        file_shape_type = struct.unpack("<i", header[32:36])[0]
        if file_shape_type != 5:
            raise ValueError(
                f"Expected a Polygon shapefile (type 5), got type {file_shape_type}."
            )

        feature_index = 0
        while True:
            record_header = shp_file.read(8)
            if not record_header:
                break
            if len(record_header) != 8:
                raise ValueError("Truncated shapefile record header.")

            _record_number, content_length_words = struct.unpack(">2i", record_header)
            content = shp_file.read(content_length_words * 2)
            if len(content) != content_length_words * 2:
                raise ValueError("Truncated shapefile record.")

            shape_type = struct.unpack("<i", content[:4])[0]
            if shape_type == 0:  # Null shape
                continue
            if shape_type != 5:
                raise ValueError(
                    f"Feature {feature_index + 1} has unsupported shape type {shape_type}."
                )

            # Polygon record header: shape type followed by xmin, ymin, xmax, ymax.
            xmin, ymin, xmax, ymax = struct.unpack("<4d", content[4:36])
            feature_index += 1
            yield feature_index, (xmin, ymin, xmax, ymax)


def get_median_block_size_pixels(shapefile_path: str, src: rasterio.DatasetReader):
    """Convert the median shapefile block width/height into DEM pixels."""
    shape_crs = get_shapefile_crs(shapefile_path)

    blocks = list(read_polygon_block_bounds(shapefile_path))
    if not blocks:
        raise ValueError(f"No polygon blocks found in {shapefile_path}")

    widths = [xmax - xmin for _, (xmin, _, xmax, _) in blocks]
    heights = [ymax - ymin for _, (_, ymin, _, ymax) in blocks]
    block_width = median(widths)
    block_height = median(heights)

    # The DEM is reprojected to the shapefile CRS before this calculation.
    center_x = median([(xmin + xmax) / 2 for _, (xmin, _, xmax, _) in blocks])
    center_y = median([(ymin + ymax) / 2 for _, (_, ymin, _, ymax) in blocks])
    xs, ys = transform(
        shape_crs,
        src.crs,
        [center_x - block_width / 2, center_x + block_width / 2, center_x, center_x],
        [center_y, center_y, center_y - block_height / 2, center_y + block_height / 2],
    )

    width_pixels = max(1, round(abs(xs[1] - xs[0]) / abs(src.res[0])))
    height_pixels = max(1, round(abs(ys[3] - ys[2]) / abs(src.res[1])))
    return width_pixels, height_pixels, len(blocks), block_width, block_height


def split_dem_by_shapefile_block_size(
    input_dem_path: str,
    shapefile_path: str,
    output_dir: str,
    skip_empty_tiles: bool = False,
):
    """Reproject the DEM to the shapefile CRS, then tile it by median block size."""
    os.makedirs(output_dir, exist_ok=True)
    target_crs = get_shapefile_crs(shapefile_path)
    if not target_crs.is_projected:
        raise ValueError(
            f"The shapefile CRS must be projected to divide the DEM: {target_crs}"
        )

    with rasterio.open(input_dem_path) as input_src:
        if input_src.crs is None:
            raise ValueError(f"The DEM has no CRS: {input_dem_path}")

    # Use a temporary file so large DEMs can be reprojected without holding the
    # entire raster in memory. Tiling always runs against the projected grid.
    with tempfile.TemporaryDirectory(dir=output_dir) as temp_dir:
        projected_dem_path = os.path.join(temp_dir, "projected_dem.tif")
        reproject_dem(input_dem_path, projected_dem_path, target_crs)

        with rasterio.open(projected_dem_path) as src:
            tile_width, tile_height, shape_count, block_width, block_height = (
                get_median_block_size_pixels(shapefile_path, src)
            )
            tile_cols = math.ceil(src.width / tile_width)
            tile_rows = math.ceil(src.height / tile_height)
            total_tiles = tile_rows * tile_cols
            written_tiles = 0
            skipped_tiles = 0

            for row in range(tile_rows):
                row_off = row * tile_height
                win_height = min(tile_height, src.height - row_off)

                for col in range(tile_cols):
                    col_off = col * tile_width
                    win_width = min(tile_width, src.width - col_off)
                    window = Window(col_off, row_off, win_width, win_height)
                    data = src.read(window=window)

                    if skip_empty_tiles:
                        band1 = data[0]
                        if np.issubdtype(band1.dtype, np.floating):
                            valid = ~np.isnan(band1)
                        else:
                            valid = np.ones(band1.shape, dtype=bool)
                        if src.nodata is not None:
                            valid &= band1 != src.nodata
                        if not np.any(valid):
                            skipped_tiles += 1
                            continue

                    profile = src.profile.copy()
                    profile.update(
                        {
                            "height": win_height,
                            "width": win_width,
                            "transform": src.window_transform(window),
                            "compress": "lzw",
                            "tiled": True,
                        }
                    )

                    tile_number = row * tile_cols + col + 1
                    out_name = (
                        f"FABDEM_THA_LAO_MMR_{tile_number:04d}_"
                        f"r{row + 1:02d}_c{col + 1:02d}.tif"
                    )
                    out_path = os.path.join(output_dir, out_name)
                    with rasterio.open(out_path, "w", **profile) as dst:
                        dst.write(data)
                        dst.update_tags(
                            grid_index=str(tile_number),
                            total_tiles=str(total_tiles),
                            grid_row=str(row + 1),
                            grid_col=str(col + 1),
                            cutter_width_pixels=str(tile_width),
                            cutter_height_pixels=str(tile_height),
                            median_shape_block_width=str(block_width),
                            median_shape_block_height=str(block_height),
                            shape_block_count=str(shape_count),
                        )
                    written_tiles += 1

    print(
        f"Done. Used median dimensions from {shape_count} shape blocks "
        f"({tile_width} x {tile_height} DEM pixels). Covered the full raster "
        f"with {total_tiles} tiles; wrote {written_tiles} and skipped {skipped_tiles}."
    )


if __name__ == "__main__":
    split_dem_by_shapefile_block_size(
        input_dem_path=r"FABDEM/FABDEM_THA_LAO_MMR_Mosaic.tif",
        shapefile_path=r"Flow_Index/index1501_utm47.shp",
        output_dir="FABDEM_DIV",
        skip_empty_tiles=False,
    )
