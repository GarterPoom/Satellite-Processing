"""
Download GEM-15 / global DEM layers for Thailand directly to a local folder.

The country is split into a grid of tiles, and each tile is downloaded as a
Float32 GeoTIFF (geemap -> geedim handles Earth Engine's request size limit).
Tiles that already exist are skipped, so the script can be re-run to resume.
Once every tile of a layer is downloaded, the tiles are merged into a single
rectangular GeoTIFF covering Thailand's full bounding box (no boundary clip):
    GEM15_Thailand/<layer_name>.tif

    pip install earthengine-api geemap geedim gdal
    earthengine authenticate
    python gem15_thailand_download.py
"""
import os  # File/folder paths, existence checks, creating and renaming files
import glob  # Find tile .tif files with wildcard patterns
import shutil  # Delete a whole tile folder after merging (optional)
import ee  # Google Earth Engine Python API
import geemap  # Helper library to download Earth Engine images as GeoTIFF
from osgeo import gdal, osr  # GDAL, used to merge tiles and compare coordinate systems

# --- Settings -------------------------------------------------------------
EE_PROJECT = "ee-siripoomsu"           # <- your Earth Engine cloud project
OUT_DIR = r"GEM15_Thailand"              # <- local output folder
CRS = "EPSG:4326"                           # WGS84 geographic coordinates (longitude/latitude)
TILE_DEG = 1.0                               # tile size in degrees (~110 km)
DELETE_TILES = False                         # True = remove tile folder after merge

gdal.UseExceptions()  # Make GDAL raise Python exceptions instead of failing silently

ee.Initialize(project=EE_PROJECT)  # Connect to Earth Engine using the cloud project above

# --- Thailand boundary ----------------------------------------------------
thailand = ee.FeatureCollection("USDOS/LSIB_SIMPLE/2017").filter(  # Load world country boundaries (LSIB)
    ee.Filter.eq("country_na", "Thailand"))  # Keep only the feature whose country name is Thailand
region = thailand.geometry()  # Thailand's geometry, used only for its bounding box (no clipping)


# --- Tile grid over Thailand's bounding box (no boundary filtering) --------
def make_tiles(geom, step):  # Build a grid of square tiles (step degrees) covering geom
    bounds = geom.bounds().coordinates().get(0).getInfo()  # Get the corner points of Thailand's bounding box
    xs = [p[0] for p in bounds]  # Collect all longitudes of the corners
    ys = [p[1] for p in bounds]  # Collect all latitudes of the corners
    xmin, xmax, ymin, ymax = min(xs), max(xs), min(ys), max(ys)  # Bounding box limits
    cells = []  # List that will hold one Earth Engine feature per tile
    y = ymin  # Start at the bottom row
    while y < ymax:  # Loop over rows until the top of the bounding box
        x = xmin  # Start each row at the left edge
        while x < xmax:  # Loop over columns until the right edge
            cells.append(ee.Feature(ee.Geometry.Rectangle([x, y, x + step, y + step]),  # Square tile geometry
                                    {"tid": f"{y:+06.2f}_{x:07.2f}"}))  # Tile ID from its lower-left lat/lon
            x += step  # Move one tile to the right
        y += step  # Move one row up
    return ee.FeatureCollection(cells).getInfo()["features"]  # Keep ALL tiles in the bounding box (full rectangle coverage)


tiles = make_tiles(region, TILE_DEG)  # Build the tile grid over Thailand
print(f"{len(tiles)} tiles cover Thailand")  # Show how many tiles will be downloaded per layer

# Full rectangular extent of the tile grid -> final mosaic covers whole tiles, NOT clipped to the border
_xy = [c for t in tiles for c in t["geometry"]["coordinates"][0]]  # All tile corner coordinates
coverage = ee.Geometry.Rectangle([min(p[0] for p in _xy), min(p[1] for p in _xy),
                                  max(p[0] for p in _xy), max(p[1] for p in _xy)])  # Bounding box of all tiles

# --- Layers ---------------------------------------------------------------
gem = (ee.ImageCollection("projects/climate-and-sustainability/assets/gem-15_v1")  # Load the GEM-15 elevation collection
       .filterBounds(coverage).mosaic())  # Keep images touching the tile grid and mosaic them (no clip)
dsm, dtm = gem.select("dsm"), gem.select("dtm")  # Pick the surface model (DSM) and terrain model (DTM) bands

layers = {  # Dictionary of every layer to download
    # name: (image, scale_m)
    "TH_GEM15_DTM_15m":     (dtm, 15),  # Bare-earth terrain elevation at 15 m
    "TH_GEM15_DSM_15m":     (dsm, 15),  # Surface elevation (incl. buildings/trees) at 15 m
    "TH_GEM15_nDSM_15m":    (dsm.subtract(dtm).rename("ndsm"), 15),  # Object height = DSM - DTM, at 15 m
    "TH_GEM15_DSM_P50_15m": (gem.select("dsm_percentile_50"), 15),  # Median (50th percentile) DSM at 15 m
    "TH_GEM15_DSM_P05_15m": (gem.select("dsm_percentile_5"), 15),  # 5th percentile DSM at 15 m
    "TH_GEM15_DSM_P95_15m": (gem.select("dsm_percentile_95"), 15),  # 95th percentile DSM at 15 m
    "TH_GEM15_DSM_STD_15m": (gem.select("dsm_std"), 15),  # Standard deviation of DSM at 15 m
    "TH_CopernicusGLO30_30m": (ee.ImageCollection("COPERNICUS/DEM/GLO30_2024_1")  # Copernicus GLO-30 DEM collection
                               .filterBounds(coverage).mosaic().select("DEM"), 30),  # Mosaic, take DEM band; 30 m
    "TH_ALOS_AW3D30_30m": (ee.ImageCollection("JAXA/ALOS/AW3D30/V4_1")  # JAXA ALOS World 3D 30 m collection
                           .filterBounds(coverage).mosaic().select("DSM"), 30),  # Mosaic, take DSM band; 30 m
    "TH_NASADEM_30m": (ee.Image("NASA/NASADEM_HGT/001").select("elevation"), 30),  # NASADEM elevation; 30 m
}

# Comment out layers you don't need, e.g. keep only DTM/DSM:
# layers = {k: layers[k] for k in ["TH_GEM15_DTM_15m", "TH_GEM15_DSM_15m"]}


def build_pyramids(path, name, min_size=256):
    """Build internal (inner) overviews inside the GeoTIFF using Nearest Neighbour."""
    ds = gdal.Open(path, gdal.GA_Update)  # Open in update mode so overviews are written INSIDE the .tif (no .ovr file)
    if ds.GetRasterBand(1).GetOverviewCount() > 0:  # If pyramids were already built in an earlier run...
        print(f"[{name}] pyramids already exist")  # ...tell the user
        ds = None  # ...close the file
        return  # ...and skip
    levels, f = [], 2  # Overview factors (2, 4, 8, ...) and the first factor
    while min(ds.RasterXSize, ds.RasterYSize) / f >= min_size:  # Keep halving until the smallest level is < min_size px
        levels.append(f)  # Add this overview level
        f *= 2  # Next level is half the resolution again
    if not levels:  # Raster is already small, no pyramid needed
        ds = None
        return
    print(f"[{name}] building internal pyramids (NEAREST) levels {levels}")  # Progress message
    gdal.SetConfigOption("COMPRESS_OVERVIEW", "DEFLATE")  # Compress overviews like the main raster
    gdal.SetConfigOption("PREDICTOR_OVERVIEW", "3")  # Float predictor for better compression of float32 data
    gdal.SetConfigOption("BIGTIFF_OVERVIEW", "YES")  # Allow overviews to push the file beyond 4 GB
    gdal.SetConfigOption("GDAL_NUM_THREADS", "ALL_CPUS")  # Use all CPU cores
    ds.BuildOverviews("NEAREST", levels)  # Nearest Neighbour keeps original elevation values (no smoothing)
    ds = None  # Close the dataset to flush overviews to disk


def merge_layer(name, layer_dir, n_expected):
    """Mosaic all tiles of one layer into OUT_DIR/<name>.tif."""
    merged = os.path.join(OUT_DIR, f"{name}.tif")  # Path of the final single merged raster
    if os.path.exists(merged):  # If this layer was already merged in an earlier run...
        ds = gdal.Open(merged)  # Inspect the existing raster's coordinate system
        source_srs = osr.SpatialReference()
        if ds and ds.GetProjection():
            source_srs.ImportFromWkt(ds.GetProjection())
        target_srs = osr.SpatialReference()
        target_srs.SetFromUserInput(CRS)
        needs_reproject = not ds or not source_srs.IsSame(target_srs)
        ds = None
        if needs_reproject:  # Convert older outputs to EPSG:4326
            print(f"[{name}] reprojecting existing raster to {CRS}")
            tmp = merged + ".part"
            gdal.Warp(tmp, merged, options=gdal.WarpOptions(
                format="GTiff", dstSRS=CRS,
                creationOptions=["TILED=YES", "COMPRESS=DEFLATE", "PREDICTOR=3",
                                 "BIGTIFF=YES", "NUM_THREADS=ALL_CPUS"]))
            build_pyramids(tmp, name)
            os.replace(tmp, merged)
        print(f"[{name}] merged raster already exists -> {merged}")  # ...tell the user
        build_pyramids(merged, name)  # ...make sure it has internal pyramids
        return  # ...and skip merging again
    tifs = sorted(glob.glob(os.path.join(layer_dir, "*.tif")))  # List all downloaded tile files for this layer
    if not tifs:  # If no tiles were downloaded at all...
        print(f"[{name}] no tiles to merge")  # ...report it
        return  # ...and skip
    if len(tifs) < n_expected:  # If some tiles failed to download...
        print(f"[{name}] only {len(tifs)}/{n_expected} tiles downloaded; "  # ...warn how many are missing
              f"skipping merge (re-run the script to finish the download)")  # ...and how to fix it
        return  # Don't create an incomplete mosaic

    print(f"[{name}] merging {len(tifs)} tiles -> {merged}")  # Progress message
    tmp = merged + ".part"  # Write to a temporary name first so a crash never leaves a "finished-looking" file
    vrt = gdal.BuildVRT("", tifs, options=gdal.BuildVRTOptions(resampleAlg="nearest"))  # In-memory virtual mosaic of all tiles
    gdal.Warp(tmp, vrt, options=gdal.WarpOptions(  # Write a rectangular GeoTIFF in the requested output CRS
        format="GTiff",  # Output format: GeoTIFF
        dstSRS=CRS,  # Ensure the final raster is EPSG:4326, even if source tiles use another CRS
        creationOptions=["TILED=YES", "COMPRESS=DEFLATE", "PREDICTOR=3",  # Internal tiling, lossless compression, float predictor
                         "BIGTIFF=YES", "NUM_THREADS=ALL_CPUS"]))  # Allow files > 4 GB, use all CPU cores to compress
    vrt = None  # Close the VRT dataset and free its resources
    build_pyramids(tmp, name)  # Build internal pyramids before the rename, so a finished .tif always has them
    os.replace(tmp, merged)  # Rename .part -> .tif only after the merge and pyramids fully succeeded

    if DELETE_TILES:  # If the user chose to remove tiles after merging...
        shutil.rmtree(layer_dir)  # ...delete the whole tile folder of this layer
        print(f"[{name}] tiles removed")  # ...and confirm


for name, (img, scale) in layers.items():  # Loop over every layer (name, image, pixel size)
    layer_dir = os.path.join(OUT_DIR, name)  # Folder that holds this layer's tiles
    os.makedirs(layer_dir, exist_ok=True)  # Create the folder if it doesn't exist yet
    for i, t in enumerate(tiles, 1):  # Loop over tiles, counting from 1 for progress messages
        out = os.path.join(layer_dir, f"{name}_{t['properties']['tid']}.tif")  # Output file name for this tile
        if os.path.exists(out):  # If the tile was downloaded in a previous run...
            continue  # ...skip it (allows resuming)
        tile_geom = ee.Geometry(t["geometry"])  # Whole tile rectangle (no cut at Thailand's border)
        print(f"[{name}] tile {i}/{len(tiles)} -> {out}")  # Progress message
        try:  # Try to download; errors on one tile should not stop the whole script
            geemap.download_ee_image(  # Download the Earth Engine image to a local GeoTIFF
                img.toFloat(), out, region=tile_geom,  # Image as float, output path, area of this tile
                crs=CRS, scale=scale, dtype="float32")  # Projection, pixel size in metres, output data type
        except Exception as e:  # keep going; re-run the script to retry
            print(f"  failed: {e}")  # Show why the tile failed
            if os.path.exists(out):  # If a partial file was written...
                os.remove(out)  # ...delete it so the next run downloads it again

    # --- Merge this layer's tiles into a single GeoTIFF -------------------
    merge_layer(name, layer_dir, len(tiles))  # Combine all tiles of this layer into one raster

print("Done.")  # All layers processed
