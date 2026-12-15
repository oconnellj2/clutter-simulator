"""Collect echoes into radar images and maps."""

from dataclasses import dataclass, fields
from typing import Self

import numpy as np
from affine import Affine
from numpy.typing import NDArray
from rasterio.windows import Window

from simc.config import Config
from simc.sim import Echoes
from simc.terrain import Raster

type Floats = NDArray[np.float64]
type Bools = NDArray[np.bool_]


@dataclass(frozen=True)
class GroundGrid:
    """The grid of the georeferenced echo power map, a coarser version of the terrain grid."""

    raster: Raster
    transform: Affine
    shape: tuple[int, int]

    @classmethod
    def over(cls, raster: Raster, window: Window) -> Self:
        scale = 8 if min(window.height, window.width) // 8 >= 300 else 2
        corner = raster.transform @ Affine.translation(window.col_off, window.row_off)
        shape = int(window.height) // scale + 1, int(window.width) // scale + 1
        return cls(raster, corner @ Affine.scale(scale), shape)


@dataclass(frozen=True)
class Products:
    """Simulated images and maps, with one column for each distinct platform position.

    Images are (samples, positions) and maps are (cross-track facets + 1, positions).
    """

    left: Floats
    right: Floats
    center: Floats  # only the echoes inside the swath angle
    echo_map: Floats  # power at each cross-track distance, without the loss over distance
    angle_map: Floats  # sum of look angles at each cross-track distance
    first_map: Bools  # cross-track distances of the first sample with an echo
    first: Floats  # (3, positions), facet center of the first echo, NaN if there is none
    nadir: Floats  # (3, positions), ground straight below, NaN without terrain data
    ground_power: Floats  # (rows, columns) of the GroundGrid, summed over all positions
    ground_count: Floats

    @classmethod
    def empty(cls, config: Config, positions: int, ground: GroundGrid | None) -> Self:
        outputs = config.outputs
        image = config.radar.tracesamples, positions
        across = 2 * config.grid.across + 1, positions
        none = 0, positions
        on_ground = ground.shape if ground else (0, 0)
        mapped = outputs.echomap or outputs.echomapadj
        return cls(
            left=np.zeros(image),
            right=np.zeros(image),
            center=np.zeros(image if outputs.combinedcolored else none),
            echo_map=np.zeros(across if mapped else none),
            angle_map=np.zeros(across if mapped and outputs.echomapcolored else none),
            first_map=np.zeros(across if mapped else none, bool),
            first=np.full((3, positions), np.nan),
            nadir=np.full((3, positions), np.nan),
            ground_power=np.zeros(on_ground),
            ground_count=np.zeros(on_ground),
        )

    def insert(self, start: int, part: Self) -> None:
        """Put in the products of a piece of the track that begins at position start."""
        for f in fields(self):
            whole, piece = getattr(self, f.name), getattr(part, f.name)
            if f.name.startswith("ground"):
                whole += piece
            else:
                whole[:, start : start + piece.shape[1]] = piece

    @property
    def combined(self) -> Floats:
        return self.left + self.right

    def add(self, i: int, echoes: Echoes, datum: float, config: Config, ground: GroundGrid | None) -> int:
        """Add the echoes of position i. Returns how many fell outside of the recorded time."""
        if not echoes.power.size:
            return 0
        radar, outputs = config.radar, config.outputs
        samples = radar.tracesamples
        travel_time = 2 * echoes.range / radar.speedlight
        unwrapped = ((travel_time - datum) / radar.dt).astype(np.int64)
        # Like the original, echoes after the recorded time come back at the top of the image.
        sample = np.mod(unwrapped, samples)
        sides = np.bincount(sample + samples * echoes.is_right, echoes.power, 2 * samples)
        self.left[:, i], self.right[:, i] = sides[:samples], sides[samples:]
        self.first[:, i] = echoes.center[:, np.argmin(echoes.range)]

        if outputs.combinedcolored:
            central = echoes.look_angle <= radar.swathangle / 2
            self.center[:, i] = np.bincount(sample, echoes.power * central, samples)
        if outputs.echomap or outputs.echomapadj:
            across = len(self.echo_map)
            self.echo_map[:, i] = np.bincount(echoes.across, echoes.power * travel_time**4, across)
            self.first_map[echoes.across[sample == sample.min()], i] = True
            if outputs.echomapcolored:
                self.angle_map[:, i] = np.bincount(echoes.across, echoes.look_angle, across)
        if ground:
            self._add_to_ground(echoes, ground)
        return int(np.count_nonzero(sample != unwrapped))

    def _add_to_ground(self, echoes: Echoes, ground: GroundGrid) -> None:
        x, y = ~ground.transform @ tuple(ground.raster.project(echoes.center)[:2])
        column, row = np.floor(x).astype(np.int64), np.floor(y).astype(np.int64)
        rows, columns = ground.shape
        inside = (row >= 0) & (row < rows) & (column >= 0) & (column < columns)
        pixel = (row * columns + column)[inside]
        power = np.bincount(pixel, echoes.power[inside], rows * columns)
        np.add(self.ground_power, power.reshape(ground.shape), out=self.ground_power)
        count = np.bincount(pixel, minlength=rows * columns)
        np.add(self.ground_count, count.reshape(ground.shape), out=self.ground_count)
