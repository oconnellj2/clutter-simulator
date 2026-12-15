"""Add up echoes into radar images and maps.

Other processes each fill Products for a piece of the track, and the main process joins them.
"""

from dataclasses import dataclass, fields
from typing import Self

import numpy as np
from affine import Affine
from numpy.typing import NDArray
from rasterio.windows import Window

from .config import Config
from .simulator import Echoes
from .terrain import TerrainFile

type Floats = NDArray[np.float64]
type Bools = NDArray[np.bool_]


@dataclass(frozen=True)
class EchoMapGrid:
    """The pixels of the georeferenced echo map.

    They line up with the terrain file but are 2 or 8 times as large, depending on its size.
    """

    raster: TerrainFile
    transform: Affine
    shape: tuple[int, int]

    @classmethod
    def over(cls, raster: TerrainFile, window: Window) -> Self:
        """Make a grid that covers a window of a terrain file.

        Pixels are 8 times as large as those of the terrain for large windows, and 2 times for small ones.
        """
        scale = 8 if min(window.height, window.width) // 8 >= 300 else 2
        corner = raster.transform @ Affine.translation(window.col_off, window.row_off)
        shape = int(window.height) // scale + 1, int(window.width) // scale + 1
        return cls(raster, corner @ Affine.scale(scale), shape)


@dataclass(frozen=True)
class Products:
    """The images and maps of a simulation, before they are written.

    Images are (samples, positions) and maps are (cross-track facets + 1, positions). Parts that no output
    needs are empty.
    """

    left: Floats
    right: Floats
    center: Floats  # only the echoes inside the swath angle
    echo_map: Floats  # power at each cross-track distance, without the loss over distance
    angle_map: Floats  # sum of look angles at each cross-track distance
    first_map: Bools  # cross-track distances of the first sample with an echo
    first: Floats  # (3, positions), facet center of the first echo, NaN if there is none
    nadir: Floats  # (3, positions), ground straight below, NaN without terrain data
    ground_power: Floats  # (rows, columns) of the EchoMapGrid, summed over all positions
    ground_count: Floats

    @classmethod
    def empty(cls, config: Config, positions: int, ground: EchoMapGrid | None) -> Self:
        """Make products without any echoes.

        Reserves memory only for what the chosen outputs need.
        """
        outputs = config.outputs
        image = config.radar.samples, positions
        across = 2 * config.grid.across_count + 1, positions
        none = 0, positions
        on_ground = ground.shape if ground else (0, 0)
        mapped = outputs.echo_map or outputs.echo_map_adjusted
        return cls(
            left=np.zeros(image),
            right=np.zeros(image),
            center=np.zeros(image if outputs.combined_colored else none),
            echo_map=np.zeros(across if mapped else none),
            angle_map=np.zeros(across if mapped and outputs.echo_map_colored else none),
            first_map=np.zeros(across if mapped else none, bool),
            first=np.full((3, positions), np.nan),
            nadir=np.full((3, positions), np.nan),
            ground_power=np.zeros(on_ground),
            ground_count=np.zeros(on_ground),
        )

    def insert(self, start: int, part: Self) -> None:
        """Copy in the products of a piece of the track.

        Start is the first position of the piece. The georeferenced map is added up, because pieces overlap
        there.
        """
        for f in fields(self):
            whole, piece = getattr(self, f.name), getattr(part, f.name)
            if f.name.startswith("ground"):
                whole += piece
            else:
                whole[:, start : start + piece.shape[1]] = piece

    @property
    def combined(self) -> Floats:
        """The radar image of both sides together.

        Holds relative power, not decibels.
        """
        return self.left + self.right

    def add(self, i: int, echoes: Echoes, datum: float, config: Config, ground: EchoMapGrid | None) -> int:
        """Add the echoes of position i.

        Echoes outside of the recorded time are left out of the images, but not of the maps of the ground.
        Returns how many there are. In simc 1 they appeared again at the other end of the image.
        """
        if not echoes.power.size:
            return 0
        radar, outputs = config.radar, config.outputs
        samples = radar.samples
        travel_time = 2 * echoes.range / radar.speed_of_light
        sample = np.floor((travel_time - datum) / radar.sample_time).astype(np.int64)
        recorded = (sample >= 0) & (sample < samples)
        row, power = sample[recorded], echoes.power[recorded]
        sides = np.bincount(row + samples * echoes.is_right[recorded], power, 2 * samples)
        self.left[:, i], self.right[:, i] = sides[:samples], sides[samples:]
        self.first[:, i] = echoes.center[:, np.argmin(echoes.range)]

        if outputs.combined_colored:
            central = echoes.look_angle[recorded] <= radar.swath_angle / 2
            self.center[:, i] = np.bincount(row, power * central, samples)
        if outputs.echo_map or outputs.echo_map_adjusted:
            across = len(self.echo_map)
            self.echo_map[:, i] = np.bincount(echoes.across, echoes.power * travel_time**4, across)
            self.first_map[echoes.across[sample == sample.min()], i] = True
            if outputs.echo_map_colored:
                self.angle_map[:, i] = np.bincount(echoes.across, echoes.look_angle, across)
        if ground:
            self._add_to_ground(echoes, ground)
        return int(np.count_nonzero(~recorded))

    def _add_to_ground(self, echoes: Echoes, ground: EchoMapGrid) -> None:
        """Add echoes to the georeferenced map.

        Keeps the sum and the number of echoes in each pixel, so that the writer can take the mean.
        """
        x, y = ~ground.transform @ tuple(ground.raster.project(echoes.center)[:2])
        column, row = np.floor(x).astype(np.int64), np.floor(y).astype(np.int64)
        rows, columns = ground.shape
        inside = (row >= 0) & (row < rows) & (column >= 0) & (column < columns)
        pixel = (row * columns + column)[inside]
        power = np.bincount(pixel, echoes.power[inside], rows * columns)
        np.add(self.ground_power, power.reshape(ground.shape), out=self.ground_power)
        count = np.bincount(pixel, minlength=rows * columns)
        np.add(self.ground_count, count.reshape(ground.shape), out=self.ground_count)
