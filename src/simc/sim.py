"""Simulate the echoes of one radar column.

The terrain around the platform is split into triangular facets. Each facet returns
an echo with the two-way travel time to its center and the relative power of
Choudhary, Holt and Kempf (2016), doi:10.1109/LGRS.2016.2581799:

    power = (area * cos(incidence))^2 / range^4

Only the travel times are physical. The power does not model the real surface.
"""

import math
from dataclasses import dataclass
from functools import cached_property
from typing import Self

import numpy as np
import scipy.interpolate
from numpy.typing import NDArray

from simc.config import FacetGrid, Radar
from simc.navigation import Navigation
from simc.terrain import Terrain

type Floats = NDArray[np.float64]
type Ints = NDArray[np.int64]
type Bools = NDArray[np.bool_]


@dataclass(frozen=True)
class Track:
    """The distinct positions of a flight, with the direction of travel at each of them."""

    position: Floats  # (n, 3)
    datum: Floats  # (n,)
    forward: Floats  # (n, 3) unit vectors
    right: Floats  # (n, 3) unit vectors
    column: Ints  # which position each column of the radar image uses

    @classmethod
    def build(cls, navigation: Navigation) -> Self:
        moved = np.any(np.diff(navigation.position, axis=0) != 0, axis=1)
        last_of_run = np.append(moved, True)
        position = navigation.position[last_of_run]
        forward = np.gradient(position, axis=0)
        forward /= np.linalg.norm(forward, axis=1, keepdims=True)
        right = np.cross(-position, forward)
        right /= np.linalg.norm(right, axis=1, keepdims=True)
        column = np.concatenate(([0], np.cumsum(moved)))
        return cls(position, navigation.datum[last_of_run], forward, right, column)

    def __len__(self) -> int:
        return len(self.position)

    def piece(self, part: slice) -> Self:
        """Some consecutive positions, with the directions of travel of the whole track."""
        distinct = self.position[part]
        return type(self)(
            distinct, self.datum[part], self.forward[part], self.right[part], np.arange(len(distinct))
        )

    def grid(self, i: int, along: Floats, across: Floats) -> Floats:
        """Body-fixed points around position i, (3, along, across), at offsets in meters."""
        rows = self.position[i, :, None] + self.forward[i, :, None] * along
        columns = self.right[i, :, None] * across
        return rows[:, :, None] + columns[:, None, :]

    def footprint(self, grid: FacetGrid) -> Floats:
        """Corners and edge centers of every position's grid, (3, points)."""
        along = np.array([grid.atdist, 0, -grid.atdist])
        across = np.array([-grid.ctdist, 0, grid.ctdist])
        points = [self.grid(i, along, across).reshape(3, -1) for i in range(len(self))]
        return np.concatenate(points, axis=1)


@dataclass(frozen=True)
class Echoes:
    """The echoes of every usable facet around one platform position."""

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
        """Degrees between the directions to the facet and to the center of the body."""
        ray = self.platform[:, None] - self.center
        cosine = self.platform @ ray / (np.linalg.norm(self.platform) * self.range)
        return np.degrees(np.arccos(np.clip(cosine, -1, 1)))

    @cached_property
    def azimuth(self) -> Floats:
        """Degrees clockwise from the direction of travel, seen from above."""
        offset = self.center - self.below[:, None]
        cosine = self.forward @ offset / np.linalg.norm(offset, axis=0)
        angle = np.degrees(np.arccos(np.clip(cosine, -1, 1)))
        return np.where(self.is_right, angle, 360 - angle)


class Simulator:
    def __init__(self, track: Track, terrain: Terrain, radar: Radar, grid: FacetGrid) -> None:
        self.track, self.terrain, self.radar = track, terrain, radar
        along = np.arange(grid.along, -grid.along - 1, -1)
        across = np.arange(-grid.across, grid.across + 1)
        self.along: Floats = along.astype(np.float64) * grid.atstep
        self.across: Floats = across.astype(np.float64) * grid.ctstep
        cells = np.broadcast_to(np.arange(2 * grid.across), (2 * grid.along, 2 * grid.across))
        self.cell_across = np.tile(cells.ravel(), 2)
        self.cell_is_right = self.cell_across >= grid.across
        self.middle = (grid.along, grid.across)
        # A coarser grid, so that interpolation starts from about one sample for each terrain pixel.
        step = math.sqrt(2) * terrain.raster.pixel_meters
        rows, columns = int(np.ceil(grid.atdist / step)), int(np.ceil(grid.ctdist / step))
        self.coarse_along: Floats = np.arange(rows, -rows - 1, -1, dtype=np.float64) * step
        self.coarse_across: Floats = np.arange(-columns, columns + 1, dtype=np.float64) * step

    def surface(self, i: int) -> tuple[Floats, Bools]:
        """The ground under the grid around position i, and where it has data."""
        raster = self.terrain.raster
        points = self.track.grid(i, self.along, self.across)
        mapped = raster.project(points)
        if self.radar.deminterp == "cubic":
            heights, valid = self._cubic(i, mapped)
        else:
            heights, valid = self.terrain.sample(mapped)
            if self.radar.deminterp == "cells":
                heights = self._between_cells(mapped, heights, valid)
        return raster.place(points, mapped, heights), valid

    def _cubic(self, i: int, mapped: Floats) -> tuple[Floats, Bools]:
        coarse = self.terrain.raster.project(self.track.grid(i, self.coarse_along, self.coarse_across))
        samples, usable = self.terrain.sample(coarse)
        if usable.sum() < 4:
            return np.zeros(mapped.shape[1:]), np.zeros(mapped.shape[1:], bool)
        heights = scipy.interpolate.griddata(
            coarse[:2, usable].T, samples[usable], (mapped[0], mapped[1]), method="cubic"
        )
        valid = np.isfinite(heights)
        return np.where(valid, heights, 0), valid

    def _between_cells(self, mapped: Floats, heights: Floats, valid: Bools) -> Floats:
        """Keep one height for each terrain pixel that a cross-track row passes, and draw lines between them.

        This is how the user guide of the PDS archive describes it. Without it, facets much smaller
        than the terrain pixels turn slopes into stairs.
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
        """Half-wave dipole gain with the dipole along the direction of travel.

        A drone flies so low that the facets right below would outshine all others, so the
        extreme 0.25% at both ends are clipped first, as in Aguilar et al. (2025).
        """
        power = np.clip(power, *np.percentile(power, [0.25, 99.75]))
        cosine = axis @ ray
        sine = np.sqrt(np.maximum(0, 1 - cosine**2))
        along_axis = sine < 1e-4
        gain = np.cos(np.pi / 2 * cosine) / np.where(along_axis, 1, sine)
        return np.where(along_axis, 0, power * gain**2)

    def nadir(self) -> tuple[Floats, Bools]:
        """The ground straight below each position, (3, n), and where it has data."""
        points = self.track.position.T
        mapped = self.terrain.raster.project(points)
        heights, valid = self.terrain.sample(mapped)
        return self.terrain.raster.place(points, mapped, heights), valid
