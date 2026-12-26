"""Batch-process raster DEMs into UTM-referenced Strahler stream Shapefiles.

Workflow for each DEM:
    1. Search recursively below ``INPUT_ROOT`` for supported raster files.
    2. Select a WGS84 UTM zone from the DEM center and reproject when needed.
    3. Fill depressions with the Wang & Liu method and calculate D8 routing.
    4. Calculate D8 contributing-cell accumulation and extract streams using
       ``STREAM_THRESHOLD_CELLS`` as the minimum upstream cell count.
    5. Assign Strahler order and export the ordered stream raster as polylines.

Configuration:
    Set ``INPUT_ROOT`` and ``OUTPUT_ROOT`` to the desired folders. Relative
    folder paths are resolved from the current working directory. Adjust
    ``STREAM_THRESHOLD_CELLS`` for the desired stream density.

Dependencies:
    Install with ``python -m pip install whitebox rasterio pyproj``. WhiteboxTools
    performs the hydrology operations; Rasterio handles raster reprojection; and
    PyProj determines and compares coordinate reference systems.

Outputs:
    Each DEM receives an output folder preserving its input subfolder path. The
    folder contains the Strahler order raster, its Shapefile components
    (including ``.prj`` and ``.cpg`` sidecars), and a ``working`` subfolder
    with intermediate rasters.
"""

from pathlib import Path  # Provides cross-platform path handling and recursive file search.
import sys  # Provides sys.exit for a clear stop when no DEMs are available.

import rasterio  # Reads raster metadata and pixel values, and writes reprojected DEMs.
from rasterio.warp import calculate_default_transform, reproject, Resampling  # Supplies raster reprojection tools.
from pyproj import CRS, Transformer  # Inspects CRS definitions and computes the UTM zone.
from whitebox.whitebox_tools import WhiteboxTools  # Exposes WhiteboxTools hydrology algorithms.


# Set the folder to search recursively for source DEM GeoTIFF files.
INPUT_ROOT = Path(r"FABDEM_DIV").resolve()  # Normalize the input root so the script and WhiteboxTools use absolute paths.
# Set the folder where outputs for each DEM will be placed.
OUTPUT_ROOT = Path(r"Strahler_Stream_Orders").resolve()  # Normalize the output root for reliable tool output paths.
# Set the minimum upstream contributing-cell count used to define a stream cell.
# Increase this value for a sparser stream network; decrease it for a denser network.
STREAM_THRESHOLD_CELLS = 1000
# Set WhiteboxTools to show progress and diagnostic messages in the terminal.
VERBOSE = True


def utm_crs_for_raster(src):  # Finds the UTM EPSG code for the center of one raster.
    """Choose the WGS84 UTM CRS corresponding to a raster's center point.

    Args:
        src: An open Rasterio dataset with a valid CRS and raster bounds.

    Returns:
        A ``pyproj.CRS`` object for the appropriate northern or southern
        WGS84 UTM zone.

    Raises:
        ValueError: The source raster does not have a coordinate reference
            system. Its coordinates cannot safely be interpreted in that case.
    """
    source_crs = CRS.from_user_input(src.crs)  # Parse raster CRS metadata into a pyproj CRS object.
    if source_crs is None:  # Detect rasters with missing coordinate reference metadata.
        raise ValueError("The DEM has no CRS assigned; assign its correct CRS before processing.")  # Stop rather than guess coordinates.
    to_geographic = Transformer.from_crs(source_crs, CRS.from_epsg(4326), always_xy=True)  # Build a transform into longitude/latitude.
    center_x = (src.bounds.left + src.bounds.right) / 2  # Calculate the raster center x coordinate in its own CRS.
    center_y = (src.bounds.bottom + src.bounds.top) / 2  # Calculate the raster center y coordinate in its own CRS.
    longitude, latitude = to_geographic.transform(center_x, center_y)  # Convert the center coordinate to WGS84 longitude/latitude.
    zone = int((longitude + 180) // 6) + 1  # Convert longitude to its standard six-degree UTM zone.
    zone = max(1, min(zone, 60))  # Keep the calculated zone inside the valid UTM range.
    epsg = (32600 if latitude >= 0 else 32700) + zone  # Choose northern or southern WGS84 UTM EPSG family.
    return CRS.from_epsg(epsg)  # Return the target projected coordinate reference system.


def prepare_dem(source_path, work_dir):  # Reprojects a DEM to the selected UTM CRS when needed.
    """Ensure a DEM uses its center's WGS84 UTM CRS.

    If the raster is already in the selected UTM CRS, this function returns the
    original path. Otherwise it creates a bilinear-resampled GeoTIFF in
    ``work_dir``. Bilinear resampling is used because elevation is continuous
    data.

    Args:
        source_path: Path to the input DEM raster.
        work_dir: Directory where a reprojected raster can be written.

    Returns:
        A pair ``(dem_path, target_crs)``. ``dem_path`` is either the input DEM
        or the newly reprojected DEM; ``target_crs`` is its WGS84 UTM CRS.

    Raises:
        ValueError: The DEM has no CRS assigned, so reprojection cannot be
            performed reliably.
        rasterio.errors.RasterioError: Rasterio cannot read or write a raster.
    """
    with rasterio.open(source_path) as src:  # Open the source DEM for CRS and grid inspection.
        if src.crs is None:  # Verify the file has a usable CRS before processing.
            raise ValueError("The DEM has no CRS assigned; assign its correct CRS before processing.")  # Avoid an incorrect guessed reprojection.
        target_crs = utm_crs_for_raster(src)  # Select the UTM zone based on the DEM's geographic center.
        source_crs = CRS.from_user_input(src.crs)  # Normalize the source CRS for a reliable comparison.
        if source_crs == target_crs:  # Check if this raster is already in the selected UTM CRS.
            return source_path, target_crs  # Reuse the input file when no reprojection is needed.
        transform, width, height = calculate_default_transform(  # Calculate a suitable target raster grid.
            src.crs, target_crs, src.width, src.height, *src.bounds  # Pass source CRS, target CRS, dimensions, and extent.
        )  # Finish calculating the output grid geometry.
        profile = src.profile.copy()  # Preserve source raster settings such as dtype and compression.
        profile.update(crs=target_crs, transform=transform, width=width, height=height)  # Replace grid settings with UTM target values.
        destination_path = work_dir / f"{source_path.stem}_utm.tif"  # Make a predictable temporary UTM raster filename.
        with rasterio.open(destination_path, "w", **profile) as dst:  # Create the reprojected raster file.
            for band_index in range(1, src.count + 1):  # Reproject each raster band independently.
                reproject(  # Warp one source band to the UTM grid.
                    source=rasterio.band(src, band_index),  # Read the current source band without loading the whole raster.
                    destination=rasterio.band(dst, band_index),  # Write into the corresponding destination band.
                    src_transform=src.transform,  # Supply source pixel-to-map transform.
                    src_crs=src.crs,  # Supply the source coordinate reference system.
                    dst_transform=transform,  # Supply target pixel-to-map transform.
                    dst_crs=target_crs,  # Supply target UTM coordinate reference system.
                    resampling=Resampling.bilinear,  # Interpolate continuous elevation values smoothly.
                    src_nodata=src.nodata,  # Preserve source NoData cells during reprojection.
                    dst_nodata=src.nodata,  # Mark cells outside source coverage as NoData.
                )  # Complete the band reprojection.
    return destination_path, target_crs  # Return the DEM path to use and its UTM CRS.


def process_dem(source_path, wbt):  # Runs the full hydrology workflow for one input DEM.
    """Run the complete stream-order workflow for one DEM.

    Creates a per-DEM output folder, prepares its UTM raster, runs Wang & Liu
    filling, D8 flow direction and accumulation, stream extraction, Strahler
    ordering, and exports the ordered stream raster as a polyline Shapefile.
    Intermediate rasters are stored in the output folder's ``working`` folder.

    Args:
        source_path: Path to one input DEM found below ``INPUT_ROOT``.
        wbt: An initialized ``WhiteboxTools`` object used to run the
            hydrology tools.

    Returns:
        None. Reports output locations to the console when processing succeeds.

    Raises:
        Any exception raised by Rasterio, PyProj, or WhiteboxTools. The caller
        catches the error and continues with the next DEM.
    """
    relative_path = source_path.relative_to(INPUT_ROOT)  # Retain nested folder structure in output names.
    output_dir = OUTPUT_ROOT / relative_path.parent / source_path.stem  # Create a separate output folder per DEM.
    output_dir.mkdir(parents=True, exist_ok=True)  # Ensure the per-DEM output folder exists.
    work_dir = output_dir / "working"  # Keep intermediate rasters together in a working subfolder.
    work_dir.mkdir(parents=True, exist_ok=True)  # Create the working folder if needed.

    dem_utm, target_crs = prepare_dem(source_path, work_dir)  # Use the source or create its UTM-reprojected copy.
    filled_dem = work_dir / "dem_filled_wang_liu.tif"  # Name the depression-filled DEM intermediate.
    d8_pointer = work_dir / "d8_pointer.tif"  # Name the D8 flow-direction pointer intermediate.
    flow_accumulation = work_dir / "d8_flow_accumulation_cells.tif"  # Name the flow accumulation intermediate.
    streams = work_dir / "streams_thresholded.tif"  # Name the thresholded stream-cell raster.
    strahler_raster = output_dir / f"{source_path.stem}_strahler.tif"  # Name the final ordered raster.
    stream_shapefile = output_dir / f"{source_path.stem}_strahler.shp"  # Name the final stream-line Shapefile.

    wbt.fill_depressions_wang_and_liu(  # Fill DEM depressions using the requested Wang & Liu method.
        dem=str(dem_utm.resolve()), output=str(filled_dem.resolve()), fix_flats=True  # Route over flats by enabling flat correction.
    )  # Finish the depression-filling operation.
    wbt.d8_pointer(  # Calculate the D8 flow-direction pointer from the filled DEM.
        dem=str(filled_dem.resolve()), output=str(d8_pointer.resolve())  # Save Whitebox's clockwise D8 direction codes.
    )  # Finish D8 flow direction calculation.
    wbt.d8_flow_accumulation(  # Count the number of upstream cells draining through each cell.
        i=str(filled_dem.resolve()), output=str(flow_accumulation.resolve()), out_type="cells"  # Store accumulation as contributing-cell counts.
    )  # Finish flow accumulation calculation.
    wbt.extract_streams(  # Convert accumulation counts to a binary stream network.
        flow_accum=str(flow_accumulation.resolve()), output=str(streams.resolve()), threshold=STREAM_THRESHOLD_CELLS  # Keep cells meeting the configured count.
    )  # Finish stream network extraction.
    wbt.strahler_stream_order(  # Assign Horton-Strahler order values to stream cells.
        d8_pntr=str(d8_pointer.resolve()), streams=str(streams.resolve()), output=str(strahler_raster.resolve())  # Use D8 directions and extracted stream cells.
    )  # Finish Strahler stream ordering.
    wbt.raster_streams_to_vector(  # Convert ordered stream raster cells into polyline features.
        streams=str(strahler_raster.resolve()), d8_pntr=str(d8_pointer.resolve()), output=str(stream_shapefile.resolve())  # Follow D8 connectivity when tracing lines.
    )  # Finish Shapefile line export.
    stream_shapefile.with_suffix(".prj").write_text(  # Add the CRS sidecar because WhiteboxTools may omit it.
        target_crs.to_wkt(version="WKT1_ESRI") + "\n", encoding="utf-8"  # Write the selected UTM CRS in the Shapefile-compatible ESRI WKT form.
    )  # Finish writing the projection sidecar.
    stream_shapefile.with_suffix(".cpg").write_text("UTF-8\n", encoding="ascii")  # Declare UTF-8 encoding for Shapefile attribute text.

    print(f"Completed: {source_path}")  # Report successful processing of the source DEM.
    print(f"  UTM CRS: {target_crs.to_string()}")  # Report the UTM CRS selected for this DEM.
    print(f"  Strahler raster: {strahler_raster}")  # Report the ordered raster output path.
    print(f"  Stream Shapefile: {stream_shapefile}")  # Report the vector line output path.


def main():  # Coordinates recursive discovery and per-DEM processing.
    """Find supported DEM rasters recursively and process each one.

    Supported file extensions are ``.tif``, ``.tiff``, ``.img``, and ``.dem``.
    Creates the output root, initializes WhiteboxTools, and calls
    ``process_dem`` for every discovered file. An individual DEM failure is
    reported without preventing later DEMs from being processed.

    Returns:
        None. Prints a completion summary. Exits with a message when no input
        rasters are found.

    Raises:
        FileNotFoundError: ``INPUT_ROOT`` does not exist.
        SystemExit: No supported raster files were found below ``INPUT_ROOT``.
    """
    if not INPUT_ROOT.exists():  # Check that the configured input folder exists.
        raise FileNotFoundError(f"Input folder does not exist: {INPUT_ROOT}")  # Show a direct configuration error.
    dem_paths = sorted(  # Sort paths so runs use a predictable processing order.
        path for path in INPUT_ROOT.rglob("*")  # Search files in the input root and all nested folders.
        if path.is_file() and path.suffix.lower() in {".tif", ".tiff", ".img", ".dem"}  # Keep common raster DEM formats.
    )  # Finish collecting candidate DEM files.
    if not dem_paths:  # Detect an empty search result before starting WhiteboxTools.
        sys.exit(f"No supported DEM rasters found under: {INPUT_ROOT}")  # Stop with a useful message.
    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)  # Create the configured output root if it is missing.
    wbt = WhiteboxTools()  # Create the WhiteboxTools interface used for all hydrology operations.
    wbt.set_verbose_mode(VERBOSE)  # Apply the configured verbosity setting to WhiteboxTools.
    errors = []  # Store failures so one bad raster does not stop the remaining DEMs.
    for source_path in dem_paths:  # Process every discovered GeoTIFF DEM.
        try:  # Allow the workflow to continue after an individual DEM error.
            process_dem(source_path, wbt)  # Run the full workflow for this DEM.
        except Exception as error:  # Catch and report this DEM's processing failure.
            errors.append((source_path, error))  # Record the source and its error for the summary.
            print(f"FAILED: {source_path}\n  Reason: {error}")  # Display the failure and continue.
    if errors:  # Check whether any DEM failed after all candidates were attempted.
        print(f"Finished with {len(errors)} failed DEM(s) out of {len(dem_paths)}.")  # Summarize failures.
    else:  # Handle the all-success case.
        print(f"Finished successfully: {len(dem_paths)} DEM(s) processed.")  # Summarize complete success.


if __name__ == "__main__":  # Run main only when this file is executed directly.
    main()  # Start the batch DEM workflow.
