"""Run a whole simulation."""

import logging
import multiprocessing
import os
import time
from collections.abc import Callable
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
from functools import partial
from pathlib import Path

from tqdm import tqdm

from simc import __version__, navigation
from simc.config import Config
from simc.output import FacetWriter, Writer
from simc.products import GroundGrid, Products
from simc.sim import Echoes, Simulator, Track
from simc.terrain import Raster, Terrain

log = logging.getLogger(__name__)

PIECE = 64  # positions that one process simulates at a time


def simulate(
    config: Config,
    raster: Raster,
    track: Track,
    ground: GroundGrid | None = None,
    export: Callable[[Echoes], None] | None = None,
) -> tuple[Products, int]:
    """Simulate a track in this process. Returns the products and the number of late echoes."""
    window = raster.window(track.footprint(config.grid))
    terrain = Terrain.read(raster, window, clamp=config.radar.dembump)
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
    navigation_path: str | Path,
    terrain_path: str | Path,
    output_folder: str | Path,
    *,
    jobs: int | None = None,
    progress: bool = False,
) -> Products:
    """Simulate a track file over a terrain file and write the outputs that the config asks for."""
    start = time.perf_counter()
    folder = Path(output_folder)
    folder.mkdir(parents=True, exist_ok=True)
    prefix = str(folder / Path(navigation_path).name.split(".")[0]) + "_"

    track = Track.build(navigation.read(config.navigation.navfunc, navigation_path, config.navigation.navsys))
    raster = Raster.open(terrain_path)
    ground = None
    if config.outputs.echomapgeoref:
        ground = GroundGrid.over(raster, raster.window(track.footprint(config.grid)))
    pieces = [track.piece(slice(i, i + PIECE)) for i in range(0, len(track), PIECE)]
    jobs = min(jobs or os.process_cpu_count() or 1, len(pieces))

    products = Products.empty(config, len(track), ground)
    late = start_position = 0
    serial = config.outputs.facets or jobs == 1
    with (
        tqdm(total=len(track), unit="column", disable=not progress) as bar,
        FacetWriter(config, track, prefix) as facets,
        nullcontext() if serial else ProcessPoolExecutor(jobs, multiprocessing.get_context("spawn")) as pool,
    ):
        export = facets.write if config.outputs.facets else None
        simulate_piece = partial(simulate, config, raster, ground=ground, export=export)
        for part, count in (pool.map if pool else map)(simulate_piece, pieces):
            products.insert(start_position, part)
            late += count
            start_position += part.left.shape[1]
            bar.update(part.left.shape[1])
    Writer(config, track, prefix).save(products, ground)

    seconds = time.perf_counter() - start
    lines = [
        f"simc {__version__}",
        f"track: {navigation_path}",
        f"terrain: {terrain_path}",
        *(f"{section}: {getattr(config, section)}" for section in ("navigation", "radar", "grid", "outputs")),
        f"columns: {len(track.column)}, distinct positions: {len(track)}",
        f"columns without terrain data below: {int((products.nadir != products.nadir)[0].sum())}",
        f"echoes outside of the recorded time: {late}",
        f"seconds: {seconds:.2f}",
    ]
    Path(prefix + "simLog.txt").write_text("\n".join(lines) + "\n")
    if late:
        log.warning("%d echoes fell outside of the recorded time and wrap around the image", late)
    return products
