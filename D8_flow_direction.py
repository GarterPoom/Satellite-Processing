#!/usr/bin/env python3
"""Compute D8 flow directions from one or more DEM rasters on available GPUs.

The DEM is processed in tiles with a one-cell halo, and results are streamed to
a compressed GeoTIFF and a LineString shapefile. Direction angles are float32
radians counter-clockwise from East; flats, pits, and NoData cells are -1.
"""

from __future__ import annotations  # allow modern type-hint syntax on older Python

import argparse  # command-line argument parsing
import logging  # progress and diagnostic messages
import math  # ceil / sqrt helpers
import queue  # thread-safe bounded queues for the pipeline
import threading  # one worker thread per GPU plus a writer thread
import time  # wall-clock timing for progress reports
import uuid  # unique run suffixes prevent output files from being overwritten
from datetime import datetime  # readable timestamp for generated output names
from dataclasses import dataclass  # small typed containers for jobs / results
from pathlib import Path  # portable path handling
from typing import Iterator, List, Optional, Sequence, Tuple  # type hints

import numpy as np  # host-side (CPU) array handling
import fiona  # stream direction features into ESRI Shapefiles
import rasterio  # windowed GeoTIFF reading / writing
from rasterio.enums import Resampling  # choose nearest-neighbour resampling for internal overviews
from rasterio.windows import Window  # describes a rectangular raster window

import cupy as cp  # GPU arrays and RawKernel (CUDA C compiled at run time)

LOG = logging.getLogger("d8")  # module-level logger

OUT_NODATA = -1.0  # value written for flats, pits and NoData cells
BLOCK = 512  # internal GeoTIFF tile size; tile sizes are multiples of it
MIN_DEM_SIZE = 3  # DEMs with fewer rows or columns are skipped; D8 needs a full 3x3 neighbourhood

# Edit these paths for your data. Command-line paths override these defaults.
DEM_DIRECTORY = Path(r"FABDEM_200_DIV")
DEM_FILENAME = None  # list filenames, or set to "None" to use every raster in DEM_DIRECTORY
OUTPUT_DIRECTORY = Path(r"Flow_Direction_Result")
FLOW_FILENAME = "{dem_stem}_d8_angle.tif"  # template uses the input DEM name for a relevant default output

# --------------------------------------------------------------------------
# CUDA kernel. One GPU thread computes one output cell.
# --------------------------------------------------------------------------
CUDA_SOURCE = r"""
extern "C" __global__                          // C linkage so CuPy can find it by name
void d8_kernel(
    const float* __restrict__ dem,             // padded DEM tile, (h+2)*(w+2) values, row-major
    float* __restrict__ d8_angle,              // output: D8 direction angle, h*w values
    const int h,                               // number of interior rows
    const int w,                               // number of interior columns
    const int wp,                              // padded row stride (= w + 2)
    const float dx,                            // cell size along x (columns)
    const float dy,                            // cell size along y (rows)
    const float nodata,                        // DEM NoData value
    const int has_nodata,                      // 1 if 'nodata' is a real value, else 0
    const float out_nodata,                    // value to write for flats / NoData
    const int drain_edges,                     // 1: NoData/outside neighbours act as slightly lower cells
    const float edge_drop)                     // elevation drop used for such neighbours
{
    const int j = blockIdx.x * blockDim.x + threadIdx.x;   // column of this thread in the tile
    const int i = blockIdx.y * blockDim.y + threadIdx.y;   // row of this thread in the tile
    if (i >= h || j >= w) { return; }          // threads outside the tile do nothing

    const long long out_idx = (long long)i * w + j;            // index into the output arrays (64-bit: safe for huge tiles)
    const long long c_idx = (long long)(i + 1) * wp + (j + 1); // same cell inside the padded input (skip 1-cell halo)

    const float z0 = dem[c_idx];               // elevation of the centre cell
    if (isnan(z0) || (has_nodata && z0 == nodata)) {   // centre is NoData (NaN also marks the outside of the raster)
        d8_angle[out_idx] = out_nodata;        // D8 direction undefined
        return;                                // nothing more to compute
    }

    // Neighbour numbering, counter-clockwise from East:
    //   0=E 1=NE 2=N 3=NW 4=W 5=SW 6=S 7=SE   (row index grows downward = south)
    const int DR[8] = {0, -1, -1, -1, 0, 1, 1, 1};     // row offset of each neighbour
    const int DC[8] = {1, 1, 0, -1, -1, -1, 0, 1};     // column offset of each neighbour

    float nz[8];                               // neighbour elevations
    bool nok[8];                               // true if the neighbour value is usable
    for (int k = 0; k < 8; ++k) {              // load the 8 neighbours
        const float v = dem[c_idx + (long long)DR[k] * wp + DC[k]];   // neighbour elevation from the padded tile
        const bool bad = isnan(v) || (has_nodata && v == nodata);     // NoData or outside the raster
        if (bad && drain_edges) {              // let flow leave through NoData / raster edge
            nz[k] = z0 - edge_drop;            // pretend it is slightly lower than the centre
            nok[k] = true;                     // so it can take part in the facet test
        } else {                               // otherwise keep the value as it is
            nz[k] = v;                         // store elevation (maybe NaN)
            nok[k] = !bad;                     // facets using a bad cell will be skipped
        }
    }

    const float PI = 3.14159265358979323846f;  // pi in single precision
    float best_d8_s = 0.0f;                    // steepest direct-neighbour slope for D8
    float best_d8_a = 0.0f;                    // D8 angle associated with the steepest neighbour
    bool found_d8 = false;                     // tracks whether a lower D8 neighbour exists
    for (int k = 0; k < 8; ++k) {              // test each direct neighbour for D8
        if (!nok[k]) { continue; }             // ignore NoData neighbours when edge draining is disabled
        const bool cardinal = (k % 2) == 0;    // even neighbour indices are cardinal directions
        const float distance = cardinal ? ((k == 0 || k == 4) ? dx : dy) : sqrtf(dx * dx + dy * dy); // cardinal or diagonal distance
        const float neighbour_slope = (z0 - nz[k]) / distance; // direct drop divided by distance
        if (neighbour_slope > best_d8_s) {     // keep the steepest positive downslope neighbour
            best_d8_s = neighbour_slope;       // save the winning D8 slope
            best_d8_a = k * (PI / 4.0f);       // save its direction angle, increasing counter-clockwise from East
            found_d8 = true;                   // mark a valid D8 direction
        }
    }

    d8_angle[out_idx] = found_d8 ? best_d8_a : out_nodata; // write the D8 direction or undefined marker
}
"""


# --------------------------------------------------------------------------
# Small data containers passed between threads
# --------------------------------------------------------------------------
@dataclass
class TileJob:
    """A tile waiting to be processed on a GPU.

    Attributes:
        row_off: First row of the tile in the full raster.
        col_off: First column of the tile in the full raster.
        rows: Number of rows in the tile (without halo).
        cols: Number of columns in the tile (without halo).
        padded: float32 array of shape (rows + 2, cols + 2) holding the DEM
            values plus a 1-cell halo (NaN outside the raster).
    """

    row_off: int  # first row in the full raster
    col_off: int  # first column in the full raster
    rows: int  # tile height without halo
    cols: int  # tile width without halo
    padded: np.ndarray  # DEM values including the 1-cell halo


@dataclass
class TileResult:
    """The computed output of one tile, ready to be written to disk.

    Attributes:
        row_off: First row of the tile in the full raster.
        col_off: First column of the tile in the full raster.
        d8_angle: float32 (rows, cols) D8 flow-direction angles.
    """

    row_off: int  # first row in the full raster
    col_off: int  # first column in the full raster
    d8_angle: np.ndarray  # D8 flow-direction tile


# --------------------------------------------------------------------------
# Queue helpers that never block forever when another thread has failed
# --------------------------------------------------------------------------
def _put(q: "queue.Queue", item, abort: threading.Event) -> bool:
    """Put ``item`` on ``q`` but give up if ``abort`` is set.

    Args:
        q: Destination queue (bounded).
        item: Object to enqueue.
        abort: Event set by any thread that hit an error.

    Returns:
        True if the item was enqueued, False if the pipeline was aborted.
    """
    while not abort.is_set():  # keep trying until success or abort
        try:
            q.put(item, timeout=0.5)  # wait at most 0.5 s for free space
            return True  # item queued
        except queue.Full:  # queue still full -> loop and re-check abort
            continue
    return False  # aborted before the item could be queued


def _get(q: "queue.Queue", abort: threading.Event):
    """Get an item from ``q`` but give up if ``abort`` is set.

    Args:
        q: Source queue.
        abort: Event set by any thread that hit an error.

    Returns:
        The dequeued item, or None if the pipeline was aborted.  Producers
        also send ``None`` as an explicit end-of-stream marker.
    """
    while not abort.is_set():  # keep trying until an item arrives or abort
        try:
            return q.get(timeout=0.5)  # wait at most 0.5 s for an item
        except queue.Empty:  # nothing yet -> loop and re-check abort
            continue
    return None  # aborted


# --------------------------------------------------------------------------
# Tiling and reading
# --------------------------------------------------------------------------
def iter_tiles(height: int, width: int, tile: int) -> Iterator[Tuple[int, int, int, int]]:
    """Yield the tile grid that covers a raster.

    Args:
        height: Raster height in rows.
        width: Raster width in columns.
        tile: Maximum tile side length in cells.

    Yields:
        Tuples ``(row_off, col_off, rows, cols)``; edge tiles may be smaller.
    """
    for row_off in range(0, height, tile):  # step down the raster tile by tile
        rows = min(tile, height - row_off)  # last tile row may be shorter
        for col_off in range(0, width, tile):  # step across the raster
            cols = min(tile, width - col_off)  # last tile column may be narrower
            yield row_off, col_off, rows, cols  # hand one tile description to the caller


def read_padded_tile(src: rasterio.io.DatasetReader, row_off: int, col_off: int,
                     rows: int, cols: int) -> np.ndarray:
    """Read a tile plus a 1-cell halo from the DEM.

    Parts of the halo that fall outside the raster are filled with NaN, which
    the kernel treats as "no data / outside".

    Args:
        src: Open rasterio dataset for the DEM.
        row_off: First row of the tile.
        col_off: First column of the tile.
        rows: Tile height.
        cols: Tile width.

    Returns:
        float32 array of shape (rows + 2, cols + 2).
    """
    padded = np.full((rows + 2, cols + 2), np.nan, dtype=np.float32)  # start with an all-NaN halo
    r0 = max(row_off - 1, 0)  # first raster row that really exists in the padded window
    r1 = min(row_off + rows + 1, src.height)  # one past the last existing row
    c0 = max(col_off - 1, 0)  # first existing column
    c1 = min(col_off + cols + 1, src.width)  # one past the last existing column
    block = src.read(1, window=Window(c0, r0, c1 - c0, r1 - r0), out_dtype="float32")  # read only this window
    dr = r0 - (row_off - 1)  # where the block starts inside 'padded' (rows)
    dc = c0 - (col_off - 1)  # where the block starts inside 'padded' (columns)
    padded[dr:dr + block.shape[0], dc:dc + block.shape[1]] = block  # copy real data into place
    return padded  # NaN halo stays where the raster ends


def choose_tile_size(gpu_ids: Sequence[int], mem_fraction: float, max_tile: int) -> int:
    """Pick a tile side length that fits comfortably on every GPU.

    GPU memory per cell is about 12 bytes (1 float input + 2 float outputs);
    16 bytes are budgeted to leave room for allocator rounding.

    Args:
        gpu_ids: CUDA device indices that will be used.
        mem_fraction: Fraction of the currently free GPU memory to budget.
        max_tile: Upper bound on the tile side (limits host RAM).

    Returns:
        Tile side in cells, a multiple of ``BLOCK`` and at least ``BLOCK``.
    """
    free_min = min(cp.cuda.Device(g).mem_info[0] for g in gpu_ids)  # free bytes on the most-loaded GPU
    budget = free_min * mem_fraction  # bytes we allow ourselves to use
    side = int(math.sqrt(budget / 16.0))  # largest square tile that fits the budget
    side = (side // BLOCK) * BLOCK  # round down to a multiple of the GeoTIFF block size
    return int(max(BLOCK, min(max_tile, side)))  # clamp between BLOCK and max_tile


# --------------------------------------------------------------------------
# GPU worker
# --------------------------------------------------------------------------
class GpuWorker(threading.Thread):
    """Thread that owns one GPU and processes tiles pulled from a queue."""

    def __init__(self, device_id: int, job_q: "queue.Queue", result_q: "queue.Queue",
                 abort: threading.Event, errors: List[BaseException], dx: float, dy: float,
                 nodata: Optional[float], drain_edges: bool, edge_drop: float,
                 mem_fraction: float, min_rows: int = 64) -> None:
        """Store configuration; the GPU itself is touched only inside ``run``.

        Args:
            device_id: CUDA device index this worker uses.
            job_q: Queue of ``TileJob`` objects (``None`` ends the stream).
            result_q: Queue receiving ``TileResult`` objects.
            abort: Shared event; set when any thread fails.
            errors: Shared list collecting exceptions from threads.
            dx: Cell size along x.
            dy: Cell size along y.
            nodata: DEM NoData value or None.
            drain_edges: Treat NoData / raster edge as slightly lower cells.
            edge_drop: Elevation drop used when ``drain_edges`` is True.
            mem_fraction: Fraction of total GPU memory the CuPy pool may use.
            min_rows: Smallest tile height to which an OOM tile may be split.
        """
        super().__init__(name=f"gpu{device_id}", daemon=True)  # named daemon thread
        self.device_id = device_id  # which GPU to use
        self.job_q = job_q  # input queue
        self.result_q = result_q  # output queue
        self.abort = abort  # shared abort flag
        self.errors = errors  # shared error list
        self.dx = np.float32(dx)  # kernel expects float32 scalars
        self.dy = np.float32(dy)  # cell size along y
        self.has_nodata = np.int32(0 if nodata is None or np.isnan(nodata) else 1)  # NaN is handled separately
        self.nodata = np.float32(0.0 if nodata is None or np.isnan(nodata) else nodata)  # NoData as float32
        self.drain_edges = np.int32(1 if drain_edges else 0)  # kernel flag
        self.edge_drop = np.float32(edge_drop)  # elevation drop for drained edges
        self.mem_fraction = mem_fraction  # CuPy pool limit as fraction of GPU memory
        self.min_rows = min_rows  # lower limit for OOM splitting
        self.kernel = None  # compiled lazily inside the thread
        self.tiles_done = 0  # statistics: tiles processed by this GPU

    def run(self) -> None:
        """Main loop: pull a tile, compute it on the GPU, push the result."""
        try:
            with cp.cuda.Device(self.device_id):  # make this GPU current for this thread
                pool = cp.get_default_memory_pool()  # CuPy device memory pool of this GPU
                pool.set_limit(fraction=self.mem_fraction)  # hard cap -> predictable OOM instead of driver failure
                self.kernel = cp.RawKernel(CUDA_SOURCE, "d8_kernel")  # compile the CUDA code for this GPU
                while True:  # process tiles until the stream ends
                    job = _get(self.job_q, self.abort)  # next tile (None = end or abort)
                    if job is None:  # nothing more to do
                        break
                    d8_angle = self._compute(job.padded)  # compute D8 flow directions for this tile
                    res = TileResult(job.row_off, job.col_off, d8_angle)  # package the tile output
                    if not _put(self.result_q, res, self.abort):  # hand over to the writer
                        break  # aborted while waiting
                    self.tiles_done += 1  # update statistics
                pool.free_all_blocks()  # give cached GPU memory back to the driver
        except BaseException as exc:  # any failure must stop the whole pipeline
            self.errors.append(exc)  # remember the error for the main thread
            self.abort.set()  # tell all other threads to stop

    def _compute(self, padded: np.ndarray) -> np.ndarray:
        """Compute D8 directions for a tile, splitting it on OOM.

        Args:
            padded: float32 array (rows + 2, cols + 2) including the halo.

        Returns:
            Float32 D8 direction array shaped (rows, cols).

        Raises:
            cupy.cuda.memory.OutOfMemoryError: if even a tile of
                ``min_rows`` rows does not fit on the GPU.
        """
        rows = padded.shape[0] - 2  # interior rows
        cols = padded.shape[1] - 2  # interior columns
        d_dem = d_d8_angle = None  # GPU buffers (defined up front for cleanup)
        oom = False  # set to True if the GPU runs out of memory
        try:
            d_dem = cp.asarray(np.ascontiguousarray(padded))  # copy DEM tile host -> GPU
            d_d8_angle = cp.empty((rows, cols), dtype=cp.float32)  # output buffer for D8 directions
            block = (32, 8, 1)  # 256 threads per block: 32 along x gives coalesced memory access
            grid = (math.ceil(cols / block[0]), math.ceil(rows / block[1]), 1)  # enough blocks to cover the tile
            self.kernel(grid, block, (  # launch the kernel; argument order matches the CUDA signature
                d_dem, d_d8_angle,  # input and output device arrays
                np.int32(rows), np.int32(cols), np.int32(cols + 2),  # h, w, padded stride
                self.dx, self.dy,  # cell sizes
                self.nodata, self.has_nodata,  # NoData handling
                np.float32(OUT_NODATA),  # value for undefined output
                self.drain_edges, self.edge_drop))  # edge-draining behaviour
            d8_angle = cp.asnumpy(d_d8_angle)  # copy D8 directions GPU -> host
        except cp.cuda.memory.OutOfMemoryError:  # GPU memory exhausted
            oom = True  # handle below, outside the except block
        finally:
            d_dem = d_d8_angle = None  # drop references to GPU buffers
            cp.get_default_memory_pool().free_all_blocks()  # return pooled blocks (avoids fragmentation)

        if not oom:  # normal path
            return d8_angle

        if rows <= self.min_rows:  # cannot split any further
            raise cp.cuda.memory.OutOfMemoryError(0, 0)  # give up with a clear error type
        mid = rows // 2  # split the interior rows in two halves
        LOG.warning("GPU %d out of memory on %dx%d tile -> splitting", self.device_id, rows, cols)
        top = self._compute(padded[:mid + 2, :])  # upper half: mid rows + halo (its own bottom halo is real data)
        bottom = self._compute(padded[mid:, :])  # lower half: remaining rows + halo (top halo is real data)
        return np.vstack([top, bottom])  # stitch the two output arrays back together


# --------------------------------------------------------------------------
# Writer
# --------------------------------------------------------------------------
def writer_loop(result_q: "queue.Queue", abort: threading.Event, errors: List[BaseException],
                d8_path: str, profile: dict, total_tiles: int) -> None:
    """Write completed D8 tiles to the output raster on one thread."""
    try:
        with rasterio.open(d8_path, "w", **profile) as dst_d8:  # single writer avoids Rasterio thread-safety issues
            done = 0  # number of tiles written
            t0 = time.time()  # start time for the rate estimate
            while True:  # write until the stream ends
                res = _get(result_q, abort)  # next finished tile
                if res is None:  # end of stream or abort
                    break
                rows, cols = res.d8_angle.shape  # tile size
                win = Window(res.col_off, res.row_off, cols, rows)  # destination window in the output raster
                dst_d8.write(res.d8_angle, 1, window=win)  # write D8 directions
                done += 1  # one more tile finished
                if done % 10 == 0 or done == total_tiles:  # log every 10 tiles and at the end
                    LOG.info("written %d / %d tiles (%.1f tiles/min)", done, total_tiles,
                             60.0 * done / max(time.time() - t0, 1e-9))
            max_dimension = max(profile["width"], profile["height"])  # largest raster side bounds useful overview factors
            factors = []  # collect power-of-two internal pyramid levels
            factor = 2  # the first overview represents half the source resolution
            while factor <= max_dimension:  # continue until overview resolution reaches one pixel or less
                factors.append(factor)  # add this overview factor to the pyramid
                factor *= 2  # halve the next overview resolution again
            if factors and not abort.is_set():  # build overviews only after every tile was written successfully
                dst_d8.build_overviews(factors, Resampling.nearest)  # build D8 internal pyramids using nearest neighbour
                dst_d8.update_tags(ns="rio_overview", resampling="nearest")  # record the D8 overview resampling method
                LOG.info("Internal nearest-neighbour pyramids saved: %s (factors %s)", d8_path, factors)  # log D8 pyramid completion
    except BaseException as exc:  # report failure to the main thread
        errors.append(exc)
        abort.set()


def write_direction_shapefile(raster_path: str, shapefile_path: str) -> int:
    """Write each valid direction cell as a LineString to an ESRI Shapefile.

    The shapefile is created only when the first feature is ready, so a raster
    without any valid direction leaves no shapefile (or sidecar files) behind.

    Args:
        raster_path: Flow-angle raster in radians counter-clockwise from East.
        shapefile_path: Destination path ending in ``.shp``.

    Returns:
        Number of direction features written; 0 means no shapefile was created.
    """
    schema = {"geometry": "LineString", "properties": {"row": "int", "col": "int", "ang_rad": "float", "az_deg": "float"}}  # define compact Shapefile-safe fields
    feature_count = 0  # count written direction lines
    batch = []  # buffer features to reduce vector write overhead
    with rasterio.open(raster_path) as src:  # read the completed direction raster by native blocks
        transform = src.transform  # affine mapping from pixel coordinates to map coordinates
        dx = math.hypot(transform.a, transform.d)  # map distance represented by one column step
        dy = math.hypot(transform.b, transform.e)  # map distance represented by one row step
        vector_options = {"driver": "ESRI Shapefile", "schema": schema, "encoding": "UTF-8"}  # configure a LineString shapefile
        if src.crs is not None:  # preserve the raster coordinate reference system when available
            vector_options["crs_wkt"] = src.crs.to_wkt()  # store the coordinate system in the shapefile projection sidecar
        sink = None  # opened on the first write so an empty shapefile is never created
        try:
            for _, window in src.block_windows(1):  # iterate blocks to keep raster memory use bounded
                angles = src.read(1, window=window)  # read one block of radians
                valid_cells = np.argwhere(np.isfinite(angles) & (angles >= 0.0))  # select cells with valid flow directions
                for local_row, local_col in valid_cells:  # make one ordered line for each valid flow cell
                    row = int(window.row_off + local_row)  # convert the local row to full-raster coordinates
                    col = int(window.col_off + local_col)  # convert the local column to full-raster coordinates
                    angle = float(angles[local_row, local_col])  # read this cell's counter-clockwise flow angle
                    east = math.cos(angle)  # eastward component of the flow vector
                    north = math.sin(angle)  # northward component of the flow vector
                    step = 1.0 / max(abs(east) / dx, abs(north) / dy)  # advance one cell along the continuous direction
                    start_x, start_y = transform * (col + 0.5, row + 0.5)  # place line start at the cell center
                    end_x = start_x + step * east  # calculate downstream endpoint easting
                    end_y = start_y + step * north  # calculate downstream endpoint northing
                    feature = {"geometry": {"type": "LineString", "coordinates": [(start_x, start_y), (end_x, end_y)]}, "properties": {"row": row, "col": col, "ang_rad": angle, "az_deg": (90.0 - math.degrees(angle)) % 360.0}}  # store ordered geometry and direction attributes
                    batch.append(feature)  # add this direction line to the write buffer
                    feature_count += 1  # keep the feature count for logging
                    if len(batch) >= 10000:  # flush bounded batches for large rasters
                        if sink is None:  # first features found
                            sink = fiona.open(shapefile_path, "w", **vector_options)  # create the directional vector output
                        sink.writerecords(batch)  # write the buffered LineString features
                        batch.clear()  # release the completed feature batch
            if batch:  # write any features left in the final partial batch
                if sink is None:  # small result that never filled a complete batch
                    sink = fiona.open(shapefile_path, "w", **vector_options)  # create the directional vector output
                sink.writerecords(batch)  # persist the last LineString features
        finally:
            if sink is not None:  # close the shapefile even when writing fails
                sink.close()
    if feature_count == 0:  # nothing was written, so no shapefile exists
        return 0
    LOG.info("Direction LineString shapefile saved: %s (%d features)", shapefile_path, feature_count)  # log the shapefile path and feature count
    return feature_count  # return the number of generated flow lines


# --------------------------------------------------------------------------
# Orchestration
# --------------------------------------------------------------------------
def compute_d8(dem_path: str, d8_path: str,
               gpu_ids: Optional[Sequence[int]] = None, tile: Optional[int] = None,
               max_tile: int = 4096, gpu_mem_fraction: float = 0.8, queue_depth: int = 2,
               drain_edges: bool = True, edge_drop: float = 0.01) -> bool:
    """Compute D8 flow directions for a DEM on the selected GPUs.

    Returns:
        True if results were saved, False if the DEM was skipped because it is
        too small or has no valid flow direction (no result files are kept).
    """
    t0 = time.perf_counter()  # start total runtime before GPU and raster setup
    n_dev = cp.cuda.runtime.getDeviceCount()  # number of visible GPUs
    gpu_ids = list(range(n_dev)) if gpu_ids is None else list(gpu_ids)  # automatically use every visible GPU by default
    if not gpu_ids:  # fail clearly if no CUDA device is available
        raise RuntimeError("No CUDA GPUs were detected; check the CUDA installation and CuPy build")
    if any(g < 0 or g >= n_dev for g in gpu_ids):  # validate the requested device indices
        raise RuntimeError(f"Requested GPUs {gpu_ids}, but only {n_dev} CUDA device(s) are visible")
    LOG.info("Using %d detected CUDA GPU(s): %s", len(gpu_ids), gpu_ids)  # record the selected GPU set

    with rasterio.open(dem_path) as src:  # open the DEM for reading (metadata + tile reads)
        height, width = src.height, src.width  # raster size
        if height < MIN_DEM_SIZE or width < MIN_DEM_SIZE:  # too small for a D8 neighbourhood
            LOG.warning("Skipped: DEM is too small (%dx%d cells, minimum %dx%d): %s",
                        width, height, MIN_DEM_SIZE, MIN_DEM_SIZE, dem_path)
            return False
        dx, dy = abs(src.transform.a), abs(src.transform.e)  # cell sizes in CRS units
        nodata = src.nodata  # DEM NoData value (may be None)
        if src.crs is not None and src.crs.is_geographic:
            LOG.warning("DEM is in a geographic CRS; cell distances are in degrees")
        side = tile if tile else choose_tile_size(gpu_ids, gpu_mem_fraction, max_tile)  # tile side in cells
        side = max(BLOCK, (side // BLOCK) * BLOCK)  # keep it a multiple of the output block size
        tiles = list(iter_tiles(height, width, side))  # the complete tile plan (small list of tuples)
        LOG.info("DEM %dx%d, cell %.3gx%.3g, tile %d, %d tiles, GPUs %s",
                 width, height, dx, dy, side, len(tiles), gpu_ids)

        profile = dict(  # output creation options
            driver="GTiff", height=height, width=width, count=1, dtype="float32",  # one float32 band
            crs=src.crs, transform=src.transform, nodata=OUT_NODATA,  # same georeferencing as the DEM
            tiled=True, blockxsize=BLOCK, blockysize=BLOCK,  # tiled layout enables fast partial writes
            compress="deflate", predictor=3, BIGTIFF="IF_SAFER")  # lossless compression, float predictor, >4 GB safe

        abort = threading.Event()  # set when anything fails
        errors: List[BaseException] = []  # exceptions collected from threads
        job_q: "queue.Queue" = queue.Queue(maxsize=queue_depth * len(gpu_ids))  # bounded -> bounded host RAM
        result_q: "queue.Queue" = queue.Queue(maxsize=queue_depth * len(gpu_ids))  # bounded as well

        workers = [GpuWorker(g, job_q, result_q, abort, errors, dx, dy, nodata,  # one worker thread per GPU
                             drain_edges, edge_drop, gpu_mem_fraction) for g in gpu_ids]
        writer = threading.Thread(target=writer_loop, name="writer", daemon=True,  # single writer thread
                                  args=(result_q, abort, errors, d8_path, profile, len(tiles)))
        for w in workers:  # start GPU workers
            w.start()
        writer.start()  # start the writer

        try:
            for row_off, col_off, rows, cols in tiles:  # reader loop (this thread)
                if abort.is_set():  # stop early if something failed
                    break
                padded = read_padded_tile(src, row_off, col_off, rows, cols)  # read tile + halo from disk
                if not _put(job_q, TileJob(row_off, col_off, rows, cols, padded), abort):  # blocks when GPUs are busy
                    break
        finally:
            for _ in workers:  # one end-of-stream marker per worker
                _put(job_q, None, abort)

        for w in workers:  # wait for all GPU work to finish
            w.join()
        _put(result_q, None, abort)  # tell the writer nothing more will come
        writer.join()  # wait until everything is on disk

    if errors:  # surface the first failure
        elapsed = time.perf_counter() - t0  # capture runtime even when a worker or writer fails
        hours, remainder = divmod(int(elapsed), 3600)  # split failed-run duration into hours
        minutes, seconds = divmod(remainder, 60)  # split remaining failed-run duration
        LOG.error("Processing failed after %02d hours %02d minutes %02d seconds", hours, minutes, seconds)  # save failure duration in the run log
        raise errors[0]
    d8_shapefile = str(Path(d8_path).with_suffix(".shp"))  # place D8 direction lines beside its raster
    if write_direction_shapefile(d8_path, d8_shapefile) == 0:  # export flow lines; 0 means no valid D8 cell
        Path(d8_path).unlink()  # remove the D8 raster because it contains only NoData
        LOG.warning("Skipped: DEM has no valid flow direction, no results kept: %s", dem_path)
        return False
    elapsed = time.perf_counter() - t0  # calculate elapsed processing seconds
    hours, remainder = divmod(int(elapsed), 3600)  # separate whole hours from the remainder
    minutes, seconds = divmod(remainder, 60)  # separate minutes and seconds
    LOG.info("D8 output saved: %s", d8_path)  # log the saved D8 raster path
    LOG.info("D8 line shapefile saved: %s", d8_shapefile)  # log the saved D8 vector path
    LOG.info("Elapsed time: %02d hours %02d minutes %02d seconds (tiles per GPU: %s)", hours, minutes, seconds,
             {w.device_id: w.tiles_done for w in workers})  # report runtime and GPU workload
    return True  # results were saved


def main() -> None:
    """Command-line entry point."""
    p = argparse.ArgumentParser(description="Compute D8 flow directions on multiple GPUs")  # CLI definition
    p.add_argument("dem", nargs="?", default=None, help="one input DEM raster")  # preserve concise single-DEM positional usage
    p.add_argument("--dems", nargs="+", default=None, help="one or more input DEM paths; overrides the configured DEM_FILENAME list")  # accept multiple explicit input rasters
    p.add_argument("output", nargs="?", default=None, help="optional D8 output name or prefix; defaults to the input DEM name")
    p.add_argument("--gpus", type=int, nargs="+", default=None, help="CUDA device ids (default: automatically use every detected GPU)")
    p.add_argument("--tile", type=int, default=None, help="fixed tile side in cells (default: automatic)")
    p.add_argument("--max-tile", type=int, default=4096, help="upper bound for automatic tile side")
    p.add_argument("--gpu-mem-fraction", type=float, default=0.8, help="fraction of GPU memory to use")
    p.add_argument("--queue-depth", type=int, default=2, help="tiles buffered per GPU")
    p.add_argument("--no-drain-edges", action="store_true", help="do not let flow leave via NoData / edges")
    p.add_argument("--edge-drop", type=float, default=0.01, help="drop (DEM units) for drained edges")
    p.add_argument("-v", "--verbose", action="store_true", help="debug logging")
    a = p.parse_args()  # parse the command line
    if a.dem and a.dems:  # avoid ambiguity between the positional input and the multi-file option
        p.error("Use either the positional DEM or --dems, not both")  # explain the mutually exclusive input forms
    if a.dems:  # use explicit multiple paths when requested
        dem_paths = list(a.dems)  # preserve the requested input order
    elif a.dem:  # use the single positional path when supplied
        dem_paths = [a.dem]  # normalize the single input into a list
    else:  # fall back to the configured filename list
        if DEM_FILENAME is None or (isinstance(DEM_FILENAME, str) and DEM_FILENAME.strip().lower() == "none"):
            if not DEM_DIRECTORY.is_dir():  # make a missing or invalid input folder clear
                raise FileNotFoundError(f"DEM_DIRECTORY does not exist or is not a directory: {DEM_DIRECTORY}")
            dem_paths = []  # collect raster datasets directly inside the configured directory
            for candidate in sorted(DEM_DIRECTORY.iterdir()):  # keep batch order stable across runs
                if not candidate.is_file():  # skip subdirectories
                    continue
                try:
                    with rasterio.open(candidate) as dataset:  # use GDAL's drivers to identify valid raster files
                        if dataset.count > 0:
                            dem_paths.append(str(candidate))
                except (rasterio.errors.RasterioError, OSError):  # ignore non-raster files and unreadable candidates
                    continue
            if not dem_paths:  # avoid silently finishing without processing any input
                raise FileNotFoundError(f"No readable raster files found in DEM_DIRECTORY: {DEM_DIRECTORY}")
        else:  # resolve the configured filename(s) against DEM_DIRECTORY
            configured_names = [DEM_FILENAME] if isinstance(DEM_FILENAME, str) else DEM_FILENAME
            dem_paths = [str(Path(name) if Path(name).is_absolute() else DEM_DIRECTORY / name) for name in configured_names]
    skipped = []  # DEMs that are too small or have no valid flow direction
    failures = []  # retain failed input details while processing the remaining files
    for index, dem_path in enumerate(dem_paths, start=1):  # run each DEM as a separate output set
        dem_stem = Path(dem_path).stem  # derive names from the current source file
        run_id = datetime.now().strftime("%Y%m%d_%H%M%S_%f") + "_" + uuid.uuid4().hex[:8]  # create a unique suffix for this input
        if a.output:  # honor a supplied output prefix
            base = Path(a.output)  # parse the custom prefix and output directory
            if len(dem_paths) > 1:  # distinguish prefixes shared by several input DEMs
                base = base.with_name(f"{base.stem}_{dem_stem}{base.suffix}")  # add the source stem to the shared prefix
        else:  # use a dynamic filename for this input DEM
            default_flow_filename = FLOW_FILENAME.format(dem_stem=dem_stem)  # render the configured output filename template
            base = OUTPUT_DIRECTORY / default_flow_filename  # place default outputs under the output root
        output_root = base.parent  # use the output prefix parent as this DEM's result root
        unique_name = f"{base.stem}_{run_id}{base.suffix or '.tif'}"  # make each DEM's outputs unique
        d8_path = str(output_root / "D8" / unique_name)  # store the D8 raster in its method folder
        log_directory = output_root / "Logs"  # keep this DEM's run log in a dedicated subdirectory
        log_path = str(log_directory / f"{Path(unique_name).stem}.log")  # create a unique log path for this DEM run
        Path(d8_path).parent.mkdir(parents=True, exist_ok=True)  # create the D8 output folder when missing
        log_directory.mkdir(parents=True, exist_ok=True)  # create the log folder before opening its file handler
        handlers = [logging.StreamHandler(), logging.FileHandler(log_path, encoding="utf-8")]  # log the current DEM to console and file
        logging.basicConfig(level=logging.DEBUG if a.verbose else logging.INFO, format="%(asctime)s %(levelname)s %(message)s", handlers=handlers, force=True)  # configure logging for this input
        LOG.info("Processing DEM %d of %d: %s", index, len(dem_paths), dem_path)  # record the current input path
        LOG.info("Run log saved: %s", log_path)  # record this DEM's log file
        try:  # continue processing later files when one DEM fails
            saved = compute_d8(dem_path, d8_path, a.gpus, a.tile, a.max_tile, a.gpu_mem_fraction,
                               a.queue_depth, not a.no_drain_edges, a.edge_drop)  # run D8 for this DEM
            if not saved:  # a skipped DEM is not a failure
                skipped.append(dem_path)
        except Exception as exc:  # record this failure and continue with remaining input DEMs
            LOG.exception("Failed to process DEM %s", dem_path)  # save error details and traceback to this DEM's log
            failures.append((dem_path, exc))  # retain the failure for the final status
    LOG.info("Finished %d DEM(s): %d saved, %d skipped, %d failed", len(dem_paths),
             len(dem_paths) - len(skipped) - len(failures), len(skipped), len(failures))  # summarize the batch
    if skipped:  # name the DEMs that produced no results
        LOG.info("Skipped DEMs: %s", ", ".join(skipped))
    if failures:  # report incomplete batches after attempting every input
        failed_paths = ", ".join(path for path, _ in failures)  # format failed input paths for the final message
        raise RuntimeError(f"Failed to process {len(failures)} of {len(dem_paths)} DEMs: {failed_paths}")  # return an error status when any DEM failed


if __name__ == "__main__":  # only run when executed as a script
    main()
