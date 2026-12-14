import re
import shutil
import logging
from datetime import datetime, timedelta
from pathlib import Path

# ======== USER SETTINGS ========

# Root folder to search in (contains multiple subfolders)
root_folder = r"THEOS-2_Raw"

# Destination folder to copy renamed files to
destination_folder = r"THEOS-2"

# Hours to add to the UTC time in the filename (Bangkok = UTC+7)
UTC_OFFSET_HOURS = 7

# =================================

# Matches: IMG_T2V_ + yyyymmddhhmmss + rest of name
TIMESTAMP_PATTERN = re.compile(r"^(IMG_T2V_)(\d{14})(.*)$")

# --- Logging Setup ---
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] - %(message)s",
    handlers=[logging.StreamHandler()]
)
logger = logging.getLogger(__name__)


def utc_to_bangkok_stem(stem: str) -> str:
    """
    Converts the UTC timestamp (yyyymmddhhmmss) in a name like
    'IMG_T2V_20261009031915_ORTHO_PMS_32' to Bangkok time (UTC+7),
    e.g. 'IMG_T2V_20261009101915_ORTHO_PMS_32'. Date rollover is handled.
    Returns the stem unchanged if no timestamp is found.
    """
    match = TIMESTAMP_PATTERN.match(stem)
    if not match:
        logger.warning(f"No timestamp found in '{stem}', time not converted.")
        return stem

    utc_time = datetime.strptime(match.group(2), "%Y%m%d%H%M%S")
    bkk_time = utc_time + timedelta(hours=UTC_OFFSET_HOURS)
    return f"{match.group(1)}{bkk_time.strftime('%Y%m%d%H%M%S')}{match.group(3)}"


def rename_and_copy_tifs(root_dir: str, dest_dir: str):
    """
    Recursively finds TIFF files starting with 'IMG_T2V' in a root directory,
    converts the UTC timestamp in the name to Bangkok time (+7 hours),
    and copies them to a destination directory. Only duplicate output filenames
    receive a counter (_1, _2, ...).

    Args:
        root_dir (str): The root folder to search for TIFF files.
        dest_dir (str): The destination folder to save renamed files.
    """
    root_path = Path(root_dir)
    dest_path = Path(dest_dir)

    if not root_path.exists() or not root_path.is_dir():
        logger.error(f"Root directory not found: {root_path}")
        return

    # Ensure destination folder exists
    dest_path.mkdir(parents=True, exist_ok=True)
    logger.info(f"Output will be saved to: {dest_path}")

    # Use rglob to efficiently find all .tif files recursively. This is a generator.
    tif_files = sorted(
        (p for p in root_path.rglob('*.tif') if p.name.startswith("IMG_T2V")),
        key=lambda p: str(p.relative_to(root_path)).casefold(),
    )

    if not tif_files:
        logger.warning(f"No TIFF files starting with 'IMG_T2V' found in {root_path}.")
        return

    logger.info(f"Found {len(tif_files)} files to process.")

    # Count matching output names first so unique files keep their original stem.
    converted_files = [
        (old_path, utc_to_bangkok_stem(old_path.stem))
        for old_path in tif_files
    ]
    name_totals = {}
    for old_path, stem in converted_files:
        name_key = f"{stem}{old_path.suffix}".casefold()
        name_totals[name_key] = name_totals.get(name_key, 0) + 1

    name_counts = {}
    for old_path, stem in converted_files:
        name_key = f"{stem}{old_path.suffix}".casefold()
        if name_totals[name_key] > 1:
            name_counts[name_key] = name_counts.get(name_key, 0) + 1
            new_name = f"{stem}_{name_counts[name_key]}{old_path.suffix}"
        else:
            new_name = f"{stem}{old_path.suffix}"
        new_path = dest_path / new_name

        # Copy and rename file
        shutil.copy2(old_path, new_path)
        logger.info(f"Copied: {old_path} -> {new_path}")

    logger.info(f"\n✅ Completed! Total {len(tif_files)} files processed.")

if __name__ == "__main__":
    rename_and_copy_tifs(root_folder, destination_folder)
