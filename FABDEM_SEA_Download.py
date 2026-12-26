#!/usr/bin/env python3
"""
Download the DTM (FABDEM V1-2, bare-earth 1 arc-second ~30 m) for Thailand, Myanmar and Laos
and merge it into ONE GeoTIFF mosaic.

Install:
    pip install requests numpy rasterio geopandas shapely tqdm

Run:
    python download_fabdem_dtm_sea.py

Output:
    ./dem_data/FABDEM_DTM_Thailand_Myanmar_Laos.tif

Licence: FABDEM = CC BY-NC-SA 4.0 (non-commercial).
"""

import math  # math functions (floor / ceil) used for tile index calculation
import shutil  # used to stream-copy files out of ZIP archives without loading them in RAM
import sys  # used to exit the script with an error message
import zipfile  # used to open the FABDEM ZIP archives
from pathlib import Path  # object-oriented file paths that work on Windows / Linux / macOS

import numpy as np  # array maths on the elevation rasters
import rasterio  # read / write GeoTIFF files
import requests  # HTTP downloads
from rasterio.features import rasterize  # converts vector polygons to a raster mask
from rasterio.transform import from_origin  # builds the affine georeference of the mosaic
from rasterio.windows import Window  # defines the pixel block where a tile is written

try:  # tqdm is optional (progress bars)
    from tqdm import tqdm  # import the progress bar class if it is installed
except ImportError:  # if tqdm is not installed...
    tqdm = None  # ...we simply run without progress bars

# ----------------------------------------------------------------------------
# Settings (edit these)
# ----------------------------------------------------------------------------
OUT_DIR = Path("fabdem_data")  # main output folder
ZIP_DIR = OUT_DIR / "fabdem_zips"  # folder where the downloaded 10x10 degree ZIPs are stored
TILE_DIR = OUT_DIR / "fabdem_tiles"  # folder where the extracted 1x1 degree tiles are stored
OUT_TIF = OUT_DIR / "FABDEM_DTM_Thailand_Myanmar_Laos.tif"  # final single-mosaic output file

COUNTRY_CODES = ["THA", "MMR", "LAO"]  # Natural Earth ISO codes: Thailand, Myanmar, Laos
MASK_TO_COUNTRIES = True  # True = pixels outside the 3 countries become nodata
DELETE_ZIPS_AFTER_EXTRACT = False  # True = delete the ZIPs after extracting (saves disk space)

# FABDEM V1-2 is hosted by University of Bristol as 10x10 degree ZIP files
BASE_URL = "https://data.bris.ac.uk/datasets/s5hqmjcdj8yo2ibzi9b4ew3sn"  # dataset address
VERSION = "FABDEM_V1-2"  # version string used in file names

# Natural Earth country polygons (used to find the needed tiles and to mask the result)
NE_URL = "https://naciscdn.org/naturalearth/10m/cultural/ne_10m_admin_0_countries.zip"

NODATA = -9999.0  # nodata value written into the output mosaic


# ----------------------------------------------------------------------------
# Naming helpers
# ----------------------------------------------------------------------------
def lat_str(v: int) -> str:  # converts a latitude integer into e.g. "N10" / "S05"
    return f"{'N' if v >= 0 else 'S'}{abs(v):02d}"  # hemisphere letter + 2-digit degrees


def lon_str(v: int) -> str:  # converts a longitude integer into e.g. "E098" / "W075"
    return f"{'E' if v >= 0 else 'W'}{abs(v):03d}"  # hemisphere letter + 3-digit degrees


def tile_name(lat: int, lon: int) -> str:  # file name of one 1x1 degree FABDEM tile
    return f"{lat_str(lat)}{lon_str(lon)}_{VERSION}.tif"  # e.g. N10E098_FABDEM_V1-2.tif


def zip_name(lat0: int, lon0: int) -> str:  # file name of one 10x10 degree FABDEM ZIP
    # ZIP is named from its south-west corner to its north-east corner
    return (f"{lat_str(lat0)}{lon_str(lon0)}-{lat_str(lat0 + 10)}{lon_str(lon0 + 10)}"
            f"_{VERSION}.zip")  # e.g. N10E090-N20E100_FABDEM_V1-2.zip


# ----------------------------------------------------------------------------
# Generic helpers
# ----------------------------------------------------------------------------
def download(url: str, dest: Path) -> bool:  # streams a URL to disk, resumable, False if 404
    dest.parent.mkdir(parents=True, exist_ok=True)  # make sure the destination folder exists
    tmp = dest.with_suffix(dest.suffix + ".part")  # temporary file used while downloading
    pos = tmp.stat().st_size if tmp.exists() else 0  # bytes already downloaded (for resume)
    headers = {"Range": f"bytes={pos}-"} if pos else {}  # ask server to continue from 'pos'

    with requests.get(url, stream=True, headers=headers, timeout=60) as r:  # open the connection
        if r.status_code == 404:  # file does not exist on the server
            return False  # tell the caller it is missing
        if r.status_code == 416:  # server says the range is beyond the file = already complete
            tmp.rename(dest)  # promote the partial file to the final name
            return True  # success
        r.raise_for_status()  # raise an error for any other bad HTTP status
        if r.status_code != 206:  # 206 = partial content; anything else means Range was ignored
            pos = 0  # so we have to restart from the beginning
        total = int(r.headers.get("content-length", 0)) + pos  # total expected size in bytes
        mode = "ab" if pos else "wb"  # append when resuming, otherwise overwrite
        # create a progress bar if tqdm is available, otherwise None
        bar = (tqdm(total=total, initial=pos, unit="B", unit_scale=True, desc=dest.name)
               if tqdm else None)
        with open(tmp, mode) as f:  # open the temporary file for writing
            for chunk in r.iter_content(chunk_size=1 << 20):  # read the response in 1 MB chunks
                f.write(chunk)  # write the chunk to disk
                if bar:  # if there is a progress bar...
                    bar.update(len(chunk))  # ...advance it by the chunk size
        if bar:  # after the loop, if there is a progress bar...
            bar.close()  # ...close it
    tmp.rename(dest)  # download finished: rename .part file to the final name
    return True  # success


def load_country_geometries():  # loads polygons of Thailand, Myanmar, Laos
    import geopandas as gpd  # imported here so the rest of the file loads without it
    print("Loading country boundaries (Natural Earth 10m)...")  # tell the user what is happening
    gdf = gpd.read_file(NE_URL)  # read the zipped shapefile directly from the web
    col = "ADM0_A3" if "ADM0_A3" in gdf.columns else "ADM0_A3_US"  # pick the ISO-code column
    gdf = gdf[gdf[col].isin(COUNTRY_CODES)].to_crs(4326)  # keep our 3 countries, in WGS84
    if len(gdf) != len(COUNTRY_CODES):  # safety check: we should have exactly 3 rows
        sys.exit(f"Expected {len(COUNTRY_CODES)} countries, found {len(gdf)}")  # stop with message
    return gdf  # return the GeoDataFrame


def needed_tiles(gdf):  # finds all 1x1 degree tiles that touch the countries
    from shapely.geometry import box  # rectangle geometry used to represent a tile footprint
    # merge the 3 countries into one geometry (method name differs between shapely versions)
    union = (gdf.geometry.union_all() if hasattr(gdf.geometry, "union_all")
             else gdf.geometry.unary_union)
    minx, miny, maxx, maxy = union.bounds  # bounding box of the combined area
    tiles = []  # list that will hold (lat, lon) of each tile's south-west corner
    for lat in range(math.floor(miny), math.ceil(maxy)):  # loop over every 1-degree latitude row
        for lon in range(math.floor(minx), math.ceil(maxx)):  # loop over every 1-degree column
            if union.intersects(box(lon, lat, lon + 1, lat + 1)):  # does the tile touch a country?
                tiles.append((lat, lon))  # yes -> we need this tile
    return tiles, union  # return tile list and the merged country geometry


# ----------------------------------------------------------------------------
# Step 1: download ZIPs and extract the needed tiles
# ----------------------------------------------------------------------------
def fetch_tiles(tiles):  # downloads + extracts FABDEM tiles
    TILE_DIR.mkdir(parents=True, exist_ok=True)  # create the tile folder if needed
    wanted = {tile_name(la, lo): (la, lo) for la, lo in tiles}  # file name -> (lat, lon)
    missing = [n for n in wanted if not (TILE_DIR / n).exists()]  # tiles not extracted yet
    if not missing:  # nothing to do
        print("All FABDEM tiles already extracted.")  # inform the user
        return  # leave the function
    # set of 10x10 degree blocks (south-west corners) that contain the missing tiles
    blocks = sorted({(math.floor(wanted[n][0] / 10) * 10, math.floor(wanted[n][1] / 10) * 10)
                     for n in missing})
    print(f"Need {len(missing)} tiles from {len(blocks)} ZIP files.")  # summary message

    for lat0, lon0 in blocks:  # process one ZIP at a time
        zname = zip_name(lat0, lon0)  # ZIP file name for this block
        zpath = ZIP_DIR / zname  # local path of the ZIP
        if not zpath.exists():  # download only if we do not have it yet
            url = f"{BASE_URL}/{zname}"  # full download URL
            print(f"Downloading {url}")  # tell the user which file
            if not download(url, zpath):  # try to download; False means HTTP 404
                print(f"  ! {zname} not found on server (404) - skipping")  # warn and go on
                continue  # skip to the next ZIP
        with zipfile.ZipFile(zpath) as zf:  # open the ZIP archive
            members = {Path(m).name: m for m in zf.namelist()}  # base file name -> path inside ZIP
            for n in missing:  # check each tile we still need
                la, lo = wanted[n]  # tile coordinates
                # skip tiles that belong to a different 10x10 block
                if (math.floor(la / 10) * 10, math.floor(lo / 10) * 10) != (lat0, lon0):
                    continue  # not in this ZIP
                if n in members:  # tile exists inside the ZIP (missing tiles = ocean)
                    # stream the tile out of the ZIP to disk without loading it all in memory
                    with zf.open(members[n]) as src, open(TILE_DIR / n, "wb") as dst:
                        shutil.copyfileobj(src, dst)  # copy bytes from archive to file
        if DELETE_ZIPS_AFTER_EXTRACT:  # optional clean-up
            zpath.unlink()  # delete the ZIP file


# ----------------------------------------------------------------------------
# Step 2: merge all tiles into a single GeoTIFF
# ----------------------------------------------------------------------------
def build_mosaic(union):  # writes the single mosaic file
    files = sorted(TILE_DIR.glob(f"*_{VERSION}.tif"))  # all extracted tile files
    if not files:  # nothing was downloaded
        sys.exit("No tiles found to mosaic.")  # stop with an error message

    bounds = []  # list to hold the geographic bounds of each tile
    for f in files:  # loop over every tile
        with rasterio.open(f) as src:  # open the tile (only reads the header)
            bounds.append(src.bounds)  # remember its bounding box
    west = min(b.left for b in bounds)  # western edge of the whole mosaic
    east = max(b.right for b in bounds)  # eastern edge of the whole mosaic
    south = min(b.bottom for b in bounds)  # southern edge of the whole mosaic
    north = max(b.top for b in bounds)  # northern edge of the whole mosaic

    with rasterio.open(files[0]) as src:  # use the first tile as a template
        xres, yres = src.res  # pixel size in degrees (about 1/3600)
        crs = src.crs  # coordinate reference system (EPSG:4326)

    width = int(round((east - west) / xres))  # mosaic width in pixels
    height = int(round((north - south) / yres))  # mosaic height in pixels
    transform = from_origin(west, north, xres, yres)  # georeference: top-left corner + pixel size
    print(f"Mosaic size: {width} x {height} px from {len(files)} tiles")  # report size

    profile = dict(  # settings of the output GeoTIFF
        driver="GTiff",  # GeoTIFF format
        width=width,  # number of columns
        height=height,  # number of rows
        count=1,  # one band (elevation)
        dtype="float32",  # 32-bit float elevation values
        crs=crs,  # same CRS as the tiles
        transform=transform,  # georeference computed above
        nodata=NODATA,  # nodata value
        tiled=True,  # internal tiling = fast random access
        blockxsize=512,  # internal tile width
        blockysize=512,  # internal tile height
        compress="DEFLATE",  # lossless compression
        predictor=3,  # floating-point predictor improves compression of DEMs
        zlevel=6,  # compression level (1 fast ... 9 small)
        BIGTIFF="YES",  # allow files larger than 4 GB
        SPARSE_OK="TRUE",  # do not store blocks that are never written (ocean / gaps)
    )

    it = tqdm(files, desc="Mosaicking") if tqdm else files  # progress bar if possible
    with rasterio.open(OUT_TIF, "w", **profile) as dst:  # create the output file
        for f in it:  # write tiles one by one (keeps RAM usage low)
            with rasterio.open(f) as src:  # open the current tile
                data = src.read(1).astype("float32")  # read elevation band as float32
                nd = src.nodata  # nodata value declared in the tile (may be None)
                if nd is not None:  # if the tile declares a nodata value...
                    data = np.where(data == nd, NODATA, data)  # ...convert it to our NODATA
                data = data.astype("float32")  # make sure the dtype is still float32

                if MASK_TO_COUNTRIES:  # optionally blank everything outside the 3 countries
                    inside = rasterize(  # burn country polygons into a raster mask
                        [(union, 1)],  # geometry + value to burn
                        out_shape=data.shape,  # same shape as this tile
                        transform=src.transform,  # same georeference as this tile
                        fill=0,  # pixels outside polygons get 0
                        dtype="uint8",  # small integer mask
                    ).astype(bool)  # convert to True/False
                    data = np.where(inside, data, NODATA).astype("float32")  # outside -> nodata

                col = int(round((src.bounds.left - west) / xres))  # column where the tile starts
                row = int(round((north - src.bounds.top) / yres))  # row where the tile starts
                win = Window(col, row, src.width, src.height)  # pixel block this tile occupies
                dst.write(data, 1, window=win)  # write the tile into the mosaic

    print(f"Done -> {OUT_TIF.resolve()}")  # print the absolute path of the result


# ----------------------------------------------------------------------------
# Main program
# ----------------------------------------------------------------------------
def main():  # entry point
    OUT_DIR.mkdir(exist_ok=True)  # create the main output folder
    gdf = load_country_geometries()  # load the 3 country polygons
    tiles, union = needed_tiles(gdf)  # find the 1x1 degree tiles to download
    print(f"{len(tiles)} one-degree tiles intersect Thailand/Myanmar/Laos.")  # report tile count
    fetch_tiles(tiles)  # download ZIPs and extract the needed tiles
    build_mosaic(union)  # merge all tiles into one GeoTIFF


if __name__ == "__main__":  # run main() only when executed as a script (not when imported)
    main()  # start the program