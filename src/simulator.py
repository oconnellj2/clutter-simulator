"""Simulate the echoes of each radar column.

The ground around the platform is cut into triangular facets. Each facet sends back one echo. Its time is
that of the way to the facet and back, and its power is

    (area * cos(incidence))^2 / range^4

as in Choudhary, Holt and Kempf (2016), doi:10.1109/LGRS.2016.2581799. Only the times are physical. The
power leaves out the roughness and material of the ground.
"""

import math
from dataclasses import dataclass
from functools import cached_property
from typing import Self

import numpy as np
import scipy.interpolate
from numpy.typing import NDArray

from .config import GridConfig, RadarConfig
from .navigation import Positions
from .terrain import TerrainWindow

type Floats = NDArray[np.float64]
type Ints = NDArray[np.int64]
type Bools = NDArray[np.bool_]


@dataclass(frozen=True)
class Track:
    """The path of the platform, with its directions at each position.

    Columns of the radar image that repeat a position share one entry here, so it is only simulated once.
    """

    position: Floats  # (n, 3)
    datum: Floats  # (n,)
    forward: Floats  # (n, 3) unit vectors
    right: Floats  # (n, 3) unit vectors
    column: Ints  # which position each column of the radar image uses

    @classmethod
    def build(cls, positions: Positions) -> Self:
        """Work out directions from the positions of a track file.

        Forward is the direction of travel, and right is level with the ground.
        """
        moved = np.any(np.diff(positions.xyz, axis=0) != 0, axis=1)
        last_of_run = np.append(moved, True)
        position = positions.xyz[last_of_run]
        forward = np.gradient(position, axis=0)
        forward /= np.linalg.norm(forward, axis=1, keepdims=True)
        right = np.cross(-position, forward)
        right /= np.linalg.norm(right, axis=1, keepdims=True)
        column = np.concatenate(([0], np.cumsum(moved)))
        return cls(position, positions.datum[last_of_run], forward, right, column)

    def __len__(self) -> int:
        return len(self.position)

    def piece(self, part: slice) -> Self:
        """Cut out some consecutive positions, for another process.

        Directions stay those of the whole track, so cutting does not change the result.
        """
        distinct = self.position[part]
        return type(self)(
            distinct, self.datum[part], self.forward[part], self.right[part], np.arange(len(distinct))
        )

    def grid_around(self, i: int, along: Floats, across: Floats) -> Floats:
        """Lay out points around position i, level with the platform.

        Offsets are in meters, forward and to the right. The result is (3, along, across).
        """
        rows = self.position[i, :, None] + self.forward[i, :, None] * along
        columns = self.right[i, :, None] * across
        return rows[:, :, None] + columns[:, None, :]

    def footprint(self, grid: GridConfig) -> Floats:
        """Outline the ground that the whole track needs.

        Returns the corners and edge centers of the grid at every position, as (3, points).
        """
        along = np.array([grid.along_distance, 0, -grid.along_distance])
        across = np.array([-grid.across_distance, 0, grid.across_distance])
        points = [self.grid_around(i, along, across).reshape(3, -1) for i in range(len(self))]
        return np.concatenate(points, axis=1)


@dataclass(frozen=True)
class Echoes:
    """The echoes of all facets around one position.

    Facets without terrain data are left out, so the arrays can be shorter than the grid.
    """

    power: Floats
    range: Floats  # meters
    center: Floats  # (3, facets), body-fixed
    facet: Ints  # index among all facets of the grid
    across: Ints  # cross-track index, from left to right
    is_right: Bools
    platform: Floats
    forward: Floats
    below: Floats  # center of the grid on the ground

    @cached_property
    def look_angle(self) -> Floats:
        """Angle between the facet and straight down, seen from the platform.

        In degrees. Only worked out when an output needs it.
        """
        ray = self.platform[:, None] - self.center
        cosine = self.platform @ ray / (np.linalg.norm(self.platform) * self.range)
        return np.degrees(np.arccos(np.clip(cosine, -1, 1)))

    @cached_property
    def azimuth(self) -> Floats:
        """Direction of the facet on the ground, clockwise from the direction of travel.

        In degrees from 0 to 360, as seen from above. Only worked out when an output needs it.
        """
        offset = self.center - self.below[:, None]
        cosine = self.forward @ offset / np.linalg.norm(offset, axis=0)
        angle = np.degrees(np.arccos(np.clip(cosine, -1, 1)))
        return np.where(self.is_right, angle, 360 - angle)


class Simulator:
    """Simulates the echoes at any position of a track.

    Everything that stays the same between positions is prepared once, when this is made.
    """

    def __init__(self, track: Track, terrain: TerrainWindow, radar: RadarConfig, grid: GridConfig) -> None:
        self.track, self.terrain, self.radar = track, terrain, radar
        along = np.arange(grid.along_count, -grid.along_count - 1, -1)
        across = np.arange(-grid.across_count, grid.across_count + 1)
        self.along: Floats = along.astype(np.float64) * grid.along_step
        self.across: Floats = across.astype(np.float64) * grid.across_step
        cells = np.broadcast_to(
            np.arange(2 * grid.across_count), (2 * grid.along_count, 2 * grid.across_count)
        )
        self.cell_across = np.tile(cells.ravel(), 2)
        self.cell_is_right = self.cell_across >= grid.across_count
        self.middle = (grid.along_count, grid.across_count)
        # A coarser grid, so that interpolation starts from about one sample for each terrain pixel.
        step = math.sqrt(2) * terrain.raster.pixel_meters
        rows, columns = int(np.ceil(grid.along_distance / step)), int(np.ceil(grid.across_distance / step))
        self.coarse_along: Floats = np.arange(rows, -rows - 1, -1, dtype=np.float64) * step
        self.coarse_across: Floats = np.arange(-columns, columns + 1, dtype=np.float64) * step

    def surface(self, i: int) -> tuple[Floats, Bools]:
        """Find the ground under the facet grid at position i.

        Returns the corners of the facets as (3, along, across), and which of them have terrain data.
        """
        raster = self.terrain.raster
        points = self.track.grid_around(i, self.along, self.across)
        mapped = raster.project(points)
        if self.radar.interpolation == "cubic":
            heights, valid = self._cubic(i, mapped)
        else:
            heights, valid = self.terrain.sample(mapped)
            if self.radar.interpolation == "cells":
                heights = self._between_cells(mapped, heights, valid)
        return raster.place(points, mapped, heights), valid

    def _cubic(self, i: int, mapped: Floats) -> tuple[Floats, Bools]:
        """Interpolate heights with a smooth surface through a coarser grid.

        The coarse grid has about one point for each terrain pixel, so pixels do not show up as steps.
        """
        coarse = self.terrain.raster.project(self.track.grid_around(i, self.coarse_along, self.coarse_across))
        samples, usable = self.terrain.sample(coarse)
        if usable.sum() < 4:
            return np.zeros(mapped.shape[1:]), np.zeros(mapped.shape[1:], bool)
        heights = scipy.interpolate.griddata(
            coarse[:2, usable].T, samples[usable], (mapped[0], mapped[1]), method="cubic"
        )
        valid = np.isfinite(heights)
        return np.where(valid, heights, 0), valid

    def _between_cells(self, mapped: Floats, heights: Floats, valid: Bools) -> Floats:
        """Interpolate heights with straight lines between terrain pixels.

        Keeps one height for each pixel that a cross-track row passes, like the simulations in NASA's
        archive. Without this, facets much smaller than a pixel turn slopes into stairs.
        """
        x, y = self.terrain.raster.pixels(mapped)
        pixel = np.floor(y) * self.terrain.raster.width + np.floor(x)
        every = np.arange(heights.shape[1])
        smooth = np.empty_like(heights)
        for row in range(len(heights)):
            first = np.concatenate(([0], np.flatnonzero(np.diff(pixel[row])) + 1))
            last = np.append(first[1:], len(every)) - 1
            has_data = valid[row, first]
            if not has_data.any():
                smooth[row] = heights[row]
                continue
            middle = (first + last)[has_data] / 2
            smooth[row] = np.interp(every, middle, heights[row, first[has_data]])
        return smooth

    def echoes(self, i: int) -> Echoes:
        """Simulate the echoes at position i.

        Each cell of the grid is cut into an upper left and a lower right triangle. The echo comes from the
        center of the triangle.
        """
        ground, valid = self.surface(i)
        platform = self.track.position[i]
        # Each grid cell has an upper left and a lower right triangle.
        corners = ground[:, :-1, :-1], ground[:, :-1, 1:], ground[:, 1:, :-1], ground[:, 1:, 1:]
        upper_left, upper_right, lower_left, lower_right = corners
        diagonal = upper_right + lower_left
        center = np.stack((upper_left + diagonal, lower_right + diagonal), axis=1) / 3
        normal = np.stack(
            (
                np.cross(upper_left - upper_right, lower_left - upper_left, axis=0),
                np.cross(lower_right - lower_left, upper_right - lower_right, axis=0),
            ),
            axis=1,
        )
        on_diagonal = valid[:-1, 1:] & valid[1:, :-1]
        usable = np.stack((valid[:-1, :-1] & on_diagonal, valid[1:, 1:] & on_diagonal)).ravel()

        center, normal = center.reshape(3, -1), normal.reshape(3, -1)
        facet = np.arange(usable.size)
        across, is_right = self.cell_across, self.cell_is_right
        if not usable.all():
            center, normal, facet = center[:, usable], normal[:, usable], facet[usable]
            across, is_right = across[usable], is_right[usable]
        ray = platform[:, None] - center
        squared = np.einsum("ij,ij->j", ray, ray)
        # The normal is twice the facet area long.
        power = (np.einsum("ij,ij->j", ray, normal) / 2) ** 2 / squared**3
        distance = np.sqrt(squared)
        if self.radar.antenna_pattern == "half_wave_dipole" and power.size:
            power = self._dipole(power, ray / distance, self.track.forward[i])
        below = ground[:, *self.middle]
        return Echoes(
            power, distance, center, facet, across, is_right, platform, self.track.forward[i], below
        )

    @staticmethod
    def _dipole(power: Floats, ray: Floats, axis: Floats) -> Floats:
        """Weaken echoes like a half-wave dipole along the direction of travel.

        A drone flies so low that the facets right below outshine all others. The most extreme 0.25% at both
        ends are clipped first, as in Aguilar et al. (2025).
        """
        power = np.clip(power, *np.percentile(power, [0.25, 99.75]))
        cosine = axis @ ray
        sine = np.sqrt(np.maximum(0, 1 - cosine**2))
        along_axis = sine < 1e-4
        gain = np.cos(np.pi / 2 * cosine) / np.where(along_axis, 1, sine)
        return np.where(along_axis, 0, power * gain**2)

    def nadir(self) -> tuple[Floats, Bools]:
        """Find the ground straight below every position.

        Returns the points as (3, positions), and which of them have terrain data.
        """
        points = self.track.position.T
        mapped = self.terrain.raster.project(points)
        heights, valid = self.terrain.sample(mapped)
        return self.terrain.raster.place(points, mapped, heights), valid
