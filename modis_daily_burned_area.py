"""
Daily MODIS MCD64A1 burned-area polygons -> local machine (Shapefile)

- One Shapefile per burn day that has burned pixels inside the AOI
- Files named by date: yyyy-mm-dd (UTC+7 / Asia/Bangkok date)
- Downloaded directly with getDownloadURL (no Google Drive export tasks)

Requires:  pip install earthengine-api pyshp
First run: earthengine authenticate   (or ee.Authenticate())
"""

import datetime as dt
import json
import time
import urllib.error
import urllib.request
from pathlib import Path

import ee
import shapefile                            # pyshp

# =========================
# Settings
# =========================
EE_PROJECT = "ee-siripoomsu"          # <-- change to your Cloud project
START_DATE = dt.date(2026, 1, 1)            # inclusive, UTC+7 date
END_DATE   = dt.date(2026, 5, 31)           # inclusive, UTC+7 date
OUTPUT_DIR = Path(__file__).resolve().parent / "MODIS_Burned_Area"   # local output folder
OVERWRITE = False                           # True = re-download dates that already exist
MAX_RETRIES = 3
SCALE = 500
TZ_UTC7 = dt.timezone(dt.timedelta(hours=7))

ee.Initialize(project=EE_PROJECT)

# =========================
# AOI
# =========================
aoi = ee.Geometry.Polygon([[
    [92.0, 28.5],
    [109.5, 28.5],
    [109.5, 5.5],
    [92.0, 5.5],
    [92.0, 28.5],
]])


# =========================
# Helpers
# =========================
def month_starts(start: dt.date, end: dt.date):
    """Yield the first day of every month touching [start, end]."""
    d = dt.date(start.year, start.month, 1)
    while d <= end:
        yield d
        d = dt.date(d.year + (d.month == 12), d.month % 12 + 1, 1)


def doy_to_utc7_date(year: int, doy: int) -> dt.date:
    """
    MCD64A1 'BurnDate' is the day-of-year of the burn (a calendar day, no time).
    The MODIS daytime overpasses used for burn detection over this AOI occur
    around 03:00-07:00 UTC, i.e. the same calendar day in UTC and UTC+7.
    The date is anchored at the overpass time and expressed in UTC+7 explicitly.
    """
    utc_day = dt.datetime(year, 1, 1, tzinfo=dt.timezone.utc) + dt.timedelta(days=doy - 1)
    overpass_utc = utc_day + dt.timedelta(hours=4)          # ~10:30-13:30 local solar
    return overpass_utc.astimezone(TZ_UTC7).date()


def add_area(feature):
    return feature.set(
        "area_km2", feature.geometry().area(maxError=1).divide(1e6)
    )


WGS84_PRJ = ('GEOGCS["GCS_WGS_1984",DATUM["D_WGS_1984",SPHEROID["WGS_1984",6378137.0,'
             '298.257223563]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]]')


def write_shp(geojson: dict, base: Path) -> int:
    """Write an EE GeoJSON FeatureCollection (always EPSG:4326) to base.shp.
    Uses pyshp so no PROJ database is needed. Returns the number of features."""
    feats = geojson.get("features", [])
    with shapefile.Writer(str(base), shapeType=shapefile.POLYGON, encoding="utf-8") as w:
        w.field("burned", "N", 4, 0)        # Shapefile field names max 10 chars
        w.field("count", "N", 10, 0)
        w.field("area_km2", "N", 18, 6)
        w.field("date", "C", 10)
        w.field("doy", "N", 4, 0)
        for f in feats:
            p = f.get("properties") or {}
            w.shape(f["geometry"])          # pyshp fixes ring orientation for SHP
            w.record(p.get("burned_area"), p.get("count"), p.get("area_km2"),
                     p.get("date"), p.get("doy"))
    base.with_suffix(".prj").write_text(WGS84_PRJ)
    base.with_suffix(".cpg").write_text("UTF-8")
    return len(feats)


def download_shp(fc: ee.FeatureCollection, name: str, out_dir: Path) -> int:
    """Download a FeatureCollection as GeoJSON and write it locally as a Shapefile.
    (EE's server-side SHP writer intermittently fails with HTTP 500
    'NoSuchFileException ... geotools_rio_root', so the conversion is done here.)
    Returns the number of features written."""
    last_err = None
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            url = fc.getDownloadURL(filetype="GeoJSON", filename=name)
            with urllib.request.urlopen(url, timeout=600) as resp:
                data = resp.read()
            return write_shp(json.loads(data), out_dir / name)
        except Exception as e:             # EE compute errors, HTTP errors, bad JSON
            if isinstance(e, urllib.error.HTTPError):
                try:
                    e = f"{e} - {e.read().decode(errors='replace')[:300]}"
                except Exception:
                    pass
            last_err = e
            print(f"    attempt {attempt}/{MAX_RETRIES} failed: {e}")
            time.sleep(5 * attempt)
    raise RuntimeError(f"Download failed for {name}: {last_err}")


# =========================
# Main loop
# =========================
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
downloaded, skipped, failed = [], [], []

for m_start in month_starts(START_DATE, END_DATE):
    m_end = dt.date(m_start.year + (m_start.month == 12), m_start.month % 12 + 1, 1)
    print(f"Checking month: {m_start:%Y-%m}")

    col = (ee.ImageCollection("MODIS/061/MCD64A1")
           .filterDate(m_start.isoformat(), m_end.isoformat())
           .filterBounds(aoi)
           .select("BurnDate"))

    if col.size().getInfo() == 0:
        print("  No MCD64A1 image for this month (not yet released?) - skipped")
        continue

    burn_doy = col.mosaic().clip(aoi)

    # Which burn days actually occur inside the AOI?
    hist = burn_doy.reduceRegion(
        reducer=ee.Reducer.frequencyHistogram(),
        geometry=aoi,
        scale=SCALE,
        maxPixels=1e10,
        tileScale=4,
    ).get("BurnDate").getInfo()

    if not hist:
        print("  No burned pixels this month")
        continue

    for doy_key in sorted(hist, key=lambda k: float(k)):
        doy = int(float(doy_key))
        if doy <= 0:                       # 0 = unburned, -1/-2 = no data / water
            continue

        local_date = doy_to_utc7_date(m_start.year, doy)
        if not (START_DATE <= local_date <= END_DATE):
            continue

        date_str = local_date.strftime("%Y-%m-%d")
        n_px = int(hist[doy_key])
        if not OVERWRITE and (OUTPUT_DIR / f"{date_str}.shp").exists():
            print(f"  {date_str}: already downloaded - skipped")
            skipped.append(date_str)
            continue
        print(f"  {date_str}: {n_px} burned pixels -> download")

        burned_day = burn_doy.eq(doy).selfMask()

        vectors = (burned_day.reduceToVectors(
                        geometry=aoi,
                        reducer=ee.Reducer.countEvery(),
                        scale=SCALE,
                        maxPixels=1e10,
                        geometryType="polygon",
                        eightConnected=False,
                        labelProperty="burned_area",
                        tileScale=4)
                   .map(add_area)
                   .map(lambda f, d=date_str, j=doy: f.set({"date": d, "doy": j})))

        try:
            n_feat = download_shp(vectors, date_str, OUTPUT_DIR)   # -> 2026-01-15.shp etc.
            print(f"    saved {date_str}.shp ({n_feat} polygons)")
            downloaded.append(date_str)
        except Exception as e:
            print(f"    ERROR: {e}")
            failed.append(date_str)

print(f"\nDone. Downloaded: {len(downloaded)}, skipped (existing): {len(skipped)}, "
      f"failed: {len(failed)}")
print(f"Output folder: {OUTPUT_DIR}")
if failed:
    print("Failed dates: " + ", ".join(failed))
