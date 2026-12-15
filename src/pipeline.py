"""Run a whole simulation, from input files to output files.

The track is cut into pieces that run on separate CPU cores. The result does not depend on how many.
"""

import logging
import multiprocessing
import os
import signal
import threading
import time
from collections.abc import Callable, Iterator
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager, nullcontext
from functools import partial
from pathlib import Path

import numpy as np

from . import __version__, navigation
from .config import BODIES, Body, Config
from .output import FacetWriter, ProductWriter
from .positions import Floats
from .products import EchoMapGrid, Products
from .progress import Progress
from .result import Result
from .simulator import Echoes, Simulator, Track
from .terrain import TerrainFile, TerrainWindow

log = logging.getLogger(__name__)

PIECE = 64  # positions that one process simulates at a time


def _heights(points: Floats, body: Body) -> Floats:
    """Measure about how high Cartesian points are above the ellipsoid of a body.

    Good enough for the progress display. The tables use the exact conversion of result.to_lonlat().
    """
    radius = np.linalg.norm(points, axis=0)
    sine = points[2] / radius
    heights: Floats = radius - body.a * body.b / np.sqrt(body.b**2 * (1 - sine**2) + body.a**2 * sine**2)
    return heights


@contextmanager
def _interrupts_ignored() -> Iterator[None]:
    """Ignore Ctrl-C for a moment.

    Processes that start meanwhile inherit this. Only the main process then reacts to Ctrl-C, and stops them.
    """
    if threading.current_thread() is not threading.main_thread():
        yield
        return
    before = signal.signal(signal.SIGINT, signal.SIG_IGN)
    try:
        yield
    finally:
        signal.signal(signal.SIGINT, before)


def read_track(config: Config, path: str | Path) -> Track:
    """Read a track file in the format that the settings name."""
    return Track.build(navigation.read(config.track.reader, path, config.track.coordinate_system))


def simulate_piece(
    config: Config,
    raster: TerrainFile,
    track: Track,
    ground: EchoMapGrid | None = None,
    export: Callable[[Echoes], None] | None = None,
) -> tuple[Products, int]:
    """Simulate a piece of a track in this process.

    Reads only the terrain around it. Returns the products, and the number of echoes after the recorded
    time. If export is given, it gets the echoes of each position.
    """
    window = raster.window(track.footprint(config.grid))
    terrain = TerrainWindow.read(raster, window, clamp=config.radar.extend_edges)
    simulator = Simulator(track, terrain, config.radar, config.grid)
    products = Products.empty(config, len(track), ground)
    below, valid = simulator.nadir()
    products.nadir[:, valid] = below[:, valid]
    late = 0
    for i in range(len(track)):
        echoes = simulator.echoes(i)
        late += products.add(i, echoes, float(track.datum[i]), config, ground)
        if export:
            export(echoes)
    return products, late


def simulate(
    config: Config,
    track: Track,
    raster: TerrainFile,
    *,
    jobs: int | None = None,
    bar: Progress | None = None,
    export: Callable[[Echoes], None] | None = None,
) -> Result:
    """Simulate a track over some terrain, and return the result without writing any files.

    Uses one process for each CPU core unless jobs says otherwise. If export is given, it gets the echoes of
    each position in order, and everything runs in this process.
    """
    ground = None
    if config.outputs.echo_map_georeferenced:
        ground = EchoMapGrid.over(raster, raster.window(track.footprint(config.grid)))
    pieces = [track.piece(slice(i, i + PIECE)) for i in range(0, len(track), PIECE)]
    body = BODIES[config.radar.body]
    jobs = min(jobs or os.process_cpu_count() or 1, len(pieces))

    products = Products.empty(config, len(track), ground)
    late = start = 0
    serial = export is not None or jobs == 1
    simulate_one = partial(simulate_piece, config, raster, ground=ground, export=export)
    with nullcontext() if serial else ProcessPoolExecutor(jobs, multiprocessing.get_context("spawn")) as pool:
        try:
            if pool:
                with _interrupts_ignored():
                    parts = pool.map(simulate_one, pieces)
            else:
                parts = map(simulate_one, pieces)
            for part, count in parts:
                products.insert(start, part)
                late += count
                start += part.left.shape[1]
                if bar:
                    bar.update(part.left.shape[1], _heights(part.nadir, body))
        except BaseException:
            # Drop the waiting pieces, but let the running ones finish. Killing them can hang the pool.
            # One Ctrl-C can arrive twice, from the terminal and from uv, and must not break this off.
            if pool:
                with _interrupts_ignored():
                    pool.shutdown(cancel_futures=True)
            raise
    return Result(config, track, products, ground, late)


def run(
    config: Config,
    track_path: str | Path,
    terrain_path: str | Path,
    output_folder: str | Path,
    *,
    prefix: str | None = None,
    jobs: int | None = None,
    progress: bool | None = False,
    measured: Floats | None = None,
) -> Result:
    """Simulate a track file over a terrain file, and write the results.

    File names start with the prefix, or with the name of the track file. Also writes a log with the settings,
    and warns if the surface is not in the image. Give the measured radar image, as power, to lay the
    simulation over it.
    """
    begin = time.perf_counter()
    name = Path(track_path).name.split(".")[0]
    folder = Path(output_folder)
    folder.mkdir(parents=True, exist_ok=True)
    start_of_path = f"{folder}/{f'{name}_' if prefix is None else prefix}"

    # Checked before any old results are replaced.
    track, raster = read_track(config, track_path), TerrainFile.open(terrain_path)
    raster.window(track.footprint(config.grid))
    with (
        Progress(name, len(track), "columns", enabled=progress) as bar,
        FacetWriter(config, track, start_of_path) as facets,
    ):
        export = facets.write if config.outputs.facets else None
        result = simulate(config, track, raster, jobs=jobs, bar=bar, export=export)
    ProductWriter(result, start_of_path).save(measured)

    nadir = result.products.nadir
    lines = [
        f"simc {__version__}",
        f"track: {track_path}",
        f"terrain: {terrain_path}",
        *(f"{section}: {getattr(config, section)}" for section in ("track", "radar", "grid", "outputs")),
        f"columns: {len(track.column)}, distinct positions: {len(track)}",
        f"columns without terrain data below: {int(np.isnan(nadir[0]).sum())}",
        f"echoes outside of the recorded time: {result.late}",
        f"seconds: {time.perf_counter() - begin:.2f}",
    ]
    Path(start_of_path + "simLog.txt").write_text("\n".join(lines) + "\n")
    surface = result.samples(result.first)
    missed = int(((surface < 0) | (surface >= config.radar.samples)).sum())
    if missed:
        log.warning("The surface lies outside of the recorded time in %d of %d columns", missed, len(surface))
    return result
