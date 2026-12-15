"""Run a whole simulation, from input files to output files.

The track is cut into pieces that run on separate CPU cores. The result does not depend on how many.
"""

import logging
import multiprocessing
import os
import time
from collections.abc import Callable
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
from functools import partial
from pathlib import Path

import numpy as np

from . import __version__, navigation
from .config import BODIES, Body, Config
from .output import FacetWriter, ProductWriter
from .products import EchoMapGrid, Products
from .progress import Progress
from .simulator import Echoes, Floats, Simulator, Track
from .terrain import TerrainFile, TerrainWindow

log = logging.getLogger(__name__)

PIECE = 64  # positions that one process simulates at a time


def _heights(points: Floats, body: Body) -> Floats:
    """Measure about how high Cartesian points are above the ellipsoid of a body.

    Good enough for the progress display. The tables use the exact conversion of output.to_lonlat().
    """
    radius = np.linalg.norm(points, axis=0)
    sine = points[2] / radius
    heights: Floats = radius - body.a * body.b / np.sqrt(body.b**2 * (1 - sine**2) + body.a**2 * sine**2)
    return heights


def simulate(
    config: Config,
    raster: TerrainFile,
    track: Track,
    ground: EchoMapGrid | None = None,
    export: Callable[[Echoes], None] | None = None,
) -> tuple[Products, int]:
    """Simulate a track, or a piece of one, in this process.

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


def run(
    config: Config,
    track_path: str | Path,
    terrain_path: str | Path,
    output_folder: str | Path,
    *,
    jobs: int | None = None,
    progress: bool | None = False,
    measured: Floats | None = None,
) -> Products:
    """Simulate a track file over a terrain file, and write the results.

    Uses one process for each CPU core unless jobs says otherwise. Also writes a log with the settings, and
    warns about echoes after the recorded time. Give the measured radar image, as power, to lay the simulation
    over it. Returns the products for further use.
    """
    start = time.perf_counter()
    folder = Path(output_folder)
    folder.mkdir(parents=True, exist_ok=True)
    prefix = str(folder / Path(track_path).name.split(".")[0]) + "_"

    track = Track.build(navigation.read(config.track.reader, track_path, config.track.coordinate_system))
    raster = TerrainFile.open(terrain_path)
    ground = None
    if config.outputs.echo_map_georeferenced:
        ground = EchoMapGrid.over(raster, raster.window(track.footprint(config.grid)))
    pieces = [track.piece(slice(i, i + PIECE)) for i in range(0, len(track), PIECE)]
    body = BODIES[config.radar.body]
    jobs = min(jobs or os.process_cpu_count() or 1, len(pieces))

    products = Products.empty(config, len(track), ground)
    late = start_position = 0
    serial = config.outputs.facets or jobs == 1
    with (
        Progress(Path(track_path).stem, len(track), "columns", enabled=progress) as bar,
        FacetWriter(config, track, prefix) as facets,
        nullcontext() if serial else ProcessPoolExecutor(jobs, multiprocessing.get_context("spawn")) as pool,
    ):
        export = facets.write if config.outputs.facets else None
        simulate_piece = partial(simulate, config, raster, ground=ground, export=export)
        for part, count in (pool.map if pool else map)(simulate_piece, pieces):
            products.insert(start_position, part)
            late += count
            start_position += part.left.shape[1]
            bar.update(part.left.shape[1], _heights(part.nadir, body))
    ProductWriter(config, track, prefix).save(products, ground, measured)

    seconds = time.perf_counter() - start
    lines = [
        f"simc {__version__}",
        f"track: {track_path}",
        f"terrain: {terrain_path}",
        *(f"{section}: {getattr(config, section)}" for section in ("track", "radar", "grid", "outputs")),
        f"columns: {len(track.column)}, distinct positions: {len(track)}",
        f"columns without terrain data below: {int((products.nadir != products.nadir)[0].sum())}",
        f"echoes outside of the recorded time: {late}",
        f"seconds: {seconds:.2f}",
    ]
    Path(prefix + "simLog.txt").write_text("\n".join(lines) + "\n")
    if late:
        log.warning("%d echoes fell outside of the recorded time and wrap around the image", late)
    return products
