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
    folder contains only the Strahler order raster and its five Shapefile
    components (``.shp``, ``.shx``, ``.dbf``, ``.prj``, and ``.cpg``). Each run
    also writes a timestamped log under ``OUTPUT_ROOT/logs``.
"""

from pathlib import Path  # Provides cross-platform path handling and recursive file search.
from contextlib import redirect_stderr, redirect_stdout  # Capture tool output while keeping console and file logs.
from datetime import datetime  # Creates unique timestamped log filenames.
import logging  # Writes run messages to the terminal and a log file.
import shutil  # Removes stale intermediate files and moves completed outputs into place.
import sys  # Provides access to the real terminal stream while stdout is redirected.
import tempfile  # Keeps in-progress results outside the final output folders.
import time  # Measures total elapsed processing time.

import rasterio  # Reads raster metadata and pixel values, and writes reprojected DEMs.
from rasterio.warp import calculate_default_transform, reproject, Resampling  # Supplies raster reprojection tools.
from pyproj import CRS, Transformer  # Inspects CRS definitions and computes the UTM zone.
from whitebox.whitebox_tools import WhiteboxTools  # Exposes WhiteboxTools hydrology algorithms.


# Set the folder to search recursively for source DEM GeoTIFF files.
INPUT_ROOT = Path(r"FABDEM_DIV").resolve()  # Normalize the input root so the script and WhiteboxTools use absolute paths.
# Set the folder where outputs for each DEM will be placed.
OUTPUT_ROOT = Path(r"Strahler_Stream_Orders").resolve()  # Normalize the output root for reliable tool output paths.
# Save timestamped run logs in this dedicated folder under the output root.
LOG_DIR = Path(r"Strahler_Stream_Orders_Log").resolve()
# Set the minimum upstream contributing-cell count used to define a stream cell.
# Increase this value for a sparser stream network; decrease it for a denser network.
STREAM_THRESHOLD_CELLS = 1000
# Set WhiteboxTools to show progress and diagnostic messages in the terminal.
VERBOSE = True

LOGGER = logging.getLogger("strahler_stream_order")  # Shared logger for application and WhiteboxTools messages.


class LoggingStream:  # Routes printed tool output through the configured log handlers.
    """File-like stream that logs complete lines written by external tools."""

    def __init__(self, logger, level):  # Store the target logger and severity for this stream.
        self.logger = logger
        self.level = level
        self.buffer = ""

    def write(self, text):  # Buffer partial writes until a complete line is available.
        if not text:
            return 0
        self.buffer += text.replace("\r", "\n")
        lines = self.buffer.split("\n")
        self.buffer = lines.pop()
        for line in lines:
            if line.strip():
                self.logger.log(self.level, line.rstrip())
        return len(text)

    def flush(self):  # Log any remaining text when redirected output is closed.
        if self.buffer.strip():
            self.logger.log(self.level, self.buffer.rstrip())
        self.buffer = ""


def configure_logging():  # Creates one terminal and one timestamped file log for this run.
    """Configure detailed UTF-8 logging and return the new log path."""
    LOG_DIR.mkdir(parents=True, exist_ok=True)  # Create the configured log directory.
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")  # Avoid overwriting logs from runs started in the same second.
    log_path = LOG_DIR / f"strahler_run_{timestamp}.log"  # Choose the dynamic log filename.
    formatter = logging.Formatter("%(asctime)s | %(levelname)s | %(message)s")  # Keep terminal and file lines consistent.
    console_handler = logging.StreamHandler(sys.__stdout__)  # Write logs directly to the real terminal stream.
    console_handler.setFormatter(formatter)  # Apply timestamps and levels to terminal messages.
    file_handler = logging.FileHandler(log_path, mode="w", encoding="utf-8")  # Create this run's UTF-8 log file.
    file_handler.setFormatter(formatter)  # Apply the same format to file messages.
    LOGGER.handlers.clear()  # Avoid duplicate messages when main is called more than once in a session.
    LOGGER.setLevel(logging.INFO)  # Record normal progress, warnings, and errors.
    LOGGER.propagate = False  # Keep records from being duplicated by the root logger.
    LOGGER.addHandler(console_handler)  # Show progress in the terminal.
    LOGGER.addHandler(file_handler)  # Save progress to the timestamped log.
    return log_path


def format_elapsed_time(seconds):  # Formats elapsed duration as hours, minutes, and seconds.
    """Return elapsed time as ``HH:MM:SS``."""
    total_seconds = max(0, int(seconds))  # Round down to whole elapsed seconds and prevent negative values.
    hours, remainder = divmod(total_seconds, 3600)  # Separate full hours from the remaining time.
    minutes, seconds = divmod(remainder, 60)  # Separate minutes and seconds.
    return f"{hours:02d}:{minutes:02d}:{seconds:02d}"  # Keep the requested fixed-width time format.


def log_dem_metadata(source_path):  # Reads and logs the metadata of one input DEM.
    """Log raster dimensions, coordinate system, grid, NoData, and tags."""
    with rasterio.open(source_path) as src:  # Open one DEM to inspect its raster metadata.
        LOGGER.info("DEM metadata: %s", source_path)
        LOGGER.info("  Driver: %s | Size: %s columns x %s rows | Bands: %s", src.driver, src.width, src.height, src.count)
        LOGGER.info("  CRS: %s", src.crs if src.crs is not None else "missing")
        LOGGER.info("  Bounds: %s", src.bounds)
        LOGGER.info("  Resolution: %s | Data types: %s", src.res, src.dtypes)
        LOGGER.info("  NoData values: %s | Transform: %s", src.nodatavals, src.transform)
        LOGGER.info("  Dataset tags: %s", src.tags())
        for band_index in range(1, src.count + 1):  # Record per-band descriptions and tags as well.
            LOGGER.info("  Band %s: description=%s, unit=%s, tags=%s", band_index, src.descriptions[band_index - 1], src.units[band_index - 1], src.tags(band_index))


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

    Stages all processing in a temporary folder, then publishes only the
    Strahler order raster and complete Shapefile components. Failed DEMs leave
    no generated outputs in their per-DEM output folder.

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
    output_dir = OUTPUT_ROOT / relative_path.parent / source_path.stem  # Choose the per-DEM destination folder.
    output_stem = f"{source_path.stem}_strahler"  # Use one stem for the final raster and Shapefile.
    sidecar_extensions = (".shp", ".shx", ".dbf", ".prj", ".cpg")  # List required Shapefile components.

    if output_dir.exists():  # Clear results from earlier runs so a failed rerun leaves no stale result.
        for extension in (".tif", *sidecar_extensions):  # Remove only this DEM's known generated result files.
            stale_path = output_dir / f"{output_stem}{extension}"  # Build the old result component path.
            if stale_path.exists():  # Check before removing a prior generated component.
                stale_path.unlink()  # Delete the stale output component.
        stale_work_dir = output_dir / "working"  # Locate intermediates left by older script versions.
        if stale_work_dir.exists():  # Remove old intermediate rasters and folders.
            shutil.rmtree(stale_work_dir)  # Keep intermediate files out of the final output folder.

    with tempfile.TemporaryDirectory(prefix="strahler_") as temporary_directory:  # Stage work outside the output tree.
        stage_dir = Path(temporary_directory)  # Convert the temporary directory string to a Path.
        work_dir = stage_dir / "working"  # Keep intermediate rasters in the temporary stage.
        work_dir.mkdir()  # Create the temporary working folder.
        LOGGER.info("[%s] Preparing DEM and selecting target UTM CRS.", source_path.name)
        dem_utm, target_crs = prepare_dem(source_path, work_dir)  # Use source or create its UTM-reprojected copy.
        filled_dem = work_dir / "dem_filled_wang_liu.tif"  # Name the depression-filled DEM intermediate.
        d8_pointer = work_dir / "d8_pointer.tif"  # Name the D8 flow-direction pointer intermediate.
        flow_accumulation = work_dir / "d8_flow_accumulation_cells.tif"  # Name the flow accumulation intermediate.
        streams = work_dir / "streams_thresholded.tif"  # Name the thresholded stream-cell raster.
        strahler_raster = stage_dir / f"{output_stem}.tif"  # Name the staged final ordered raster.
        stream_shapefile = stage_dir / f"{output_stem}.shp"  # Name the staged stream-line Shapefile.

        wbt.fill_depressions_wang_and_liu(  # Fill DEM depressions using the requested Wang & Liu method.
            dem=str(dem_utm.resolve()), output=str(filled_dem.resolve()), fix_flats=True
        )  # Finish the depression-filling operation.
        LOGGER.info("[%s] Calculating D8 flow direction.", source_path.name)
        wbt.d8_pointer(  # Calculate the D8 flow-direction pointer from the filled DEM.
            dem=str(filled_dem.resolve()), output=str(d8_pointer.resolve())
        )  # Finish D8 flow direction calculation.
        LOGGER.info("[%s] Calculating D8 flow accumulation.", source_path.name)
        wbt.d8_flow_accumulation(  # Count the number of upstream cells draining through each cell.
            i=str(filled_dem.resolve()), output=str(flow_accumulation.resolve()), out_type="cells"
        )  # Finish flow accumulation calculation.
        LOGGER.info("[%s] Extracting streams at threshold %s cells.", source_path.name, STREAM_THRESHOLD_CELLS)
        wbt.extract_streams(  # Convert accumulation counts to a binary stream network.
            flow_accum=str(flow_accumulation.resolve()), output=str(streams.resolve()), threshold=STREAM_THRESHOLD_CELLS
        )  # Finish stream network extraction.
        LOGGER.info("[%s] Assigning Strahler stream order.", source_path.name)
        wbt.strahler_stream_order(  # Assign Horton-Strahler order values to stream cells.
            d8_pntr=str(d8_pointer.resolve()), streams=str(streams.resolve()), output=str(strahler_raster.resolve())
        )  # Finish Strahler stream ordering.
        LOGGER.info("[%s] Exporting ordered streams to Shapefile.", source_path.name)
        wbt.raster_streams_to_vector(  # Convert ordered stream raster cells into polyline features.
            streams=str(strahler_raster.resolve()), d8_pntr=str(d8_pointer.resolve()), output=str(stream_shapefile.resolve())
        )  # Finish Shapefile line export.
        stream_shapefile.with_suffix(".prj").write_text(  # Add CRS metadata because WhiteboxTools may omit it.
            target_crs.to_wkt(version="WKT1_ESRI") + "\n", encoding="utf-8"
        )  # Finish writing the projection sidecar.
        stream_shapefile.with_suffix(".cpg").write_text("UTF-8\n", encoding="ascii")  # Declare UTF-8 attribute encoding.

        missing_components = [  # Ensure vector export produced every required Shapefile file.
            extension for extension in sidecar_extensions if not stream_shapefile.with_suffix(extension).is_file()
        ]  # Finish checking required Shapefile components.
        if missing_components:  # Treat incomplete vector output as a failed DEM.
            raise RuntimeError(f"Shapefile export is missing components: {', '.join(missing_components)}")
        if not strahler_raster.is_file():  # Require the final ordered raster before publishing any result.
            raise RuntimeError("Strahler order raster was not created.")

        LOGGER.info("[%s] Publishing the raster and five Shapefile components.", source_path.name)
        output_dir.mkdir(parents=True, exist_ok=True)  # Create the destination only after all outputs are ready.
        try:  # Remove any partially published files if a filesystem operation fails.
            shutil.move(str(strahler_raster), str(output_dir / strahler_raster.name))  # Publish the Strahler order raster.
            for extension in sidecar_extensions:  # Publish the five required Shapefile components.
                component = stream_shapefile.with_suffix(extension)  # Locate one staged Shapefile component.
                shutil.move(str(component), str(output_dir / component.name))  # Move the component into the final folder.
        except Exception:  # Keep the destination clear if publishing the complete result fails.
            for extension in (".tif", *sidecar_extensions):  # Remove every component that may have been published.
                published_path = output_dir / f"{output_stem}{extension}"  # Build the destination component path.
                if published_path.exists():  # Check before cleanup.
                    published_path.unlink()  # Delete the incomplete output set.
            raise  # Let the caller report this DEM failure and continue with the next one.

    LOGGER.info("Completed DEM: %s", source_path)  # Report successful processing of the source DEM.
    LOGGER.info("  UTM CRS: %s", target_crs.to_string())  # Report the UTM CRS selected for this DEM.
    LOGGER.info("  Strahler raster: %s", output_dir / strahler_raster.name)  # Report the ordered raster output path.
    LOGGER.info("  Stream Shapefile: %s", output_dir / stream_shapefile.name)  # Report the vector line output path.


def run_batch(log_path):  # Coordinates recursive discovery and per-DEM processing.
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
    LOGGER.info("Input folder: %s", INPUT_ROOT)
    LOGGER.info("Output folder: %s", OUTPUT_ROOT)
    LOGGER.info("Stream threshold: %s cells | Whitebox verbose: %s", STREAM_THRESHOLD_CELLS, VERBOSE)
    if not INPUT_ROOT.exists():  # Check that the configured input folder exists.
        LOGGER.error("Input folder does not exist: %s", INPUT_ROOT)
        return
    dem_paths = sorted(  # Sort paths so runs use a predictable processing order.
        path for path in INPUT_ROOT.rglob("*")  # Search files in the input root and all nested folders.
        if path.is_file() and path.suffix.lower() in {".tif", ".tiff", ".img", ".dem"}  # Keep common raster DEM formats.
    )  # Finish collecting candidate DEM files.
    if not dem_paths:  # Detect an empty search result before starting WhiteboxTools.
        LOGGER.error("No supported DEM rasters found under: %s", INPUT_ROOT)
        return
    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)  # Create the configured output root if it is missing.
    LOGGER.info("Found %s DEM file(s).", len(dem_paths))
    wbt = WhiteboxTools()  # Create the WhiteboxTools interface used for all hydrology operations.
    wbt.set_verbose_mode(VERBOSE)  # Apply the configured verbosity setting to WhiteboxTools.
    LOGGER.info("WhiteboxTools initialized.")
    errors = []  # Store failures so one bad raster does not stop the remaining DEMs.
    stdout_logger = LoggingStream(LOGGER, logging.INFO)  # Capture WhiteboxTools standard output as INFO records.
    stderr_logger = LoggingStream(LOGGER, logging.ERROR)  # Capture WhiteboxTools error output as ERROR records.
    try:  # Keep captured tool output in the same terminal and file log.
        with redirect_stdout(stdout_logger), redirect_stderr(stderr_logger):  # Capture output from WhiteboxTools.
            for index, source_path in enumerate(dem_paths, start=1):  # Process every discovered DEM in order.
                LOGGER.info("Starting DEM %s/%s: %s", index, len(dem_paths), source_path)
                try:  # Allow the workflow to continue after an individual DEM error.
                    log_dem_metadata(source_path)  # Read and log this DEM's metadata before processing.
                    process_dem(source_path, wbt)  # Run the full workflow for this DEM.
                except Exception:  # Catch and report this DEM's processing failure with traceback.
                    errors.append(source_path)  # Record the source for the final summary.
                    LOGGER.exception("FAILED DEM: %s; continuing to the next input.", source_path)
    finally:  # Flush any final partial line from WhiteboxTools.
        stdout_logger.flush()
        stderr_logger.flush()
    if errors:  # Check whether any DEM failed after all candidates were attempted.
        LOGGER.warning("Finished with %s failed DEM(s) out of %s.", len(errors), len(dem_paths))
        for source_path in errors:  # List each failed input in the final summary.
            LOGGER.warning("Failed input: %s", source_path)
    else:  # Handle the all-success case.
        LOGGER.info("Finished successfully: %s DEM(s) processed.", len(dem_paths))
    LOGGER.info("Run finished. Log saved to: %s", log_path)


def main():  # Starts logging, times the complete run, and guarantees a duration entry.
    """Run the batch job and log total elapsed time, including early exits."""
    start_time = time.perf_counter()  # Start timing before log setup and input discovery.
    log_path = configure_logging()  # Start terminal and file logging before other work.
    LOGGER.info("Run started. Log file: %s", log_path)
    try:  # Ensure the elapsed time is logged even when setup or processing fails.
        run_batch(log_path)
    except Exception:  # Record unexpected run-level errors with their traceback.
        LOGGER.exception("Run stopped because of an unexpected error.")
        raise
    finally:  # Always record the complete elapsed duration in the log and terminal.
        elapsed = format_elapsed_time(time.perf_counter() - start_time)
        LOGGER.info("Total elapsed time (HH:MM:SS): %s", elapsed)


if __name__ == "__main__":  # Run main only when this file is executed directly.
    main()  # Start the batch DEM workflow.
