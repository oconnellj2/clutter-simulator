"""Sample terrain heights from a raster file."""

from dataclasses import dataclass
from functools import cached_property
from pathlib import Path
from typing import Self

import numpy as np
import pyproj
import rasterio
import rasterio.windows
from affine import Affine
from numpy.typing import NDArray
from rasterio.windows import Window

from simc.navigation import geocentric

type Floats = NDArray[np.float64]
type Bools = NDArray[np.bool_]

# Extra terrain around the corners of the track, because straight edges on the ground are curved on a map.
MARGIN_PIXELS = 4
MARGIN_SHARE = 0.02


@dataclass(frozen=True)
class Raster:
    """Where a terrain file sits on its body. Heights are in meters above the ellipsoid of its CRS."""

    path: Path
    crs: pyproj.CRS
    transform: Affine
    width: int
    height: int

    @classmethod
    def open(cls, path: str | Path) -> Self:
        with rasterio.open(path) as file:
            if file.crs is None:
                raise ValueError(f"{path} has no coordinate reference system")
            crs = pyproj.CRS.from_user_input(file.crs)
            return cls(Path(path), crs, file.transform, file.width, file.height)

    @cached_property
    def to_map(self) -> pyproj.Transformer:
        """From body-fixed x, y, z to map x, y and height."""
        return pyproj.Transformer.from_crs(geocentric(self.crs), self.crs, always_xy=True)

    @cached_property
    def axes(self) -> tuple[float, float]:
        """Semi-major and semi-minor axis of the reference ellipsoid, in meters."""
        ellipsoid = self.crs.ellipsoid
        if ellipsoid is None:
            raise ValueError(f"The coordinate reference system of {self.path} has no ellipsoid")
        return ellipsoid.semi_major_metre, ellipsoid.semi_minor_metre

    @cached_property
    def sphere(self) -> float | None:
        """Radius of the reference sphere, or None if the reference is an ellipsoid."""
        a, b = self.axes
        return a if a == b else None

    @property
    def pixel_meters(self) -> float:
        size = max(abs(self.transform.a), abs(self.transform.e))
        if self.crs.is_geographic:
            return float(np.radians(size) * self.axes[0])
        return float(size * self.crs.axis_info[0].unit_conversion_factor)

    def project(self, points: Floats) -> Floats:
        """Map x, y and height of body-fixed points. Both arrays are (3, ...)."""
        return np.stack(self.to_map.transform(*points))

    def pixels(self, mapped: Floats) -> tuple[Floats, Floats]:
        """Column and row, with fractions, of mapped points."""
        column, row = ~self.transform @ (mapped[0], mapped[1])
        return column, row

    def place(self, points: Floats, mapped: Floats, heights: Floats) -> Floats:
        """Move body-fixed points up or down to the given heights."""
        if self.sphere is not None:
            lowered: Floats = points * (
                (self.sphere + heights) / np.sqrt(np.einsum("i...,i...", points, points))
            )
            return lowered
        return np.stack(self.to_map.transform(mapped[0], mapped[1], heights, direction="INVERSE"))

    def window(self, points: Floats) -> Window:
        """The part of the raster around some body-fixed points, with a margin."""
        x, y = self.pixels(self.project(points))
        margin = MARGIN_PIXELS + MARGIN_SHARE * max(np.ptp(x), np.ptp(y))
        column, row = (max(0, int(np.min(v) - margin)) for v in (x, y))
        right = min(self.width, int(np.max(x) + margin) + 1)
        bottom = min(self.height, int(np.max(y) + margin) + 1)
        if right <= column or bottom <= row:
            raise ValueError(f"The track is outside of {self.path}")
        return Window(column, row, right - column, bottom - row)


@dataclass(frozen=True)
class Terrain:
    """Heights of one window of a raster, held in memory."""

    raster: Raster
    heights: Floats
    valid: Bools
    column: int
    row: int
    clamp: bool  # use the nearest edge pixel for points beyond the raster

    @classmethod
    def read(cls, raster: Raster, window: Window, *, clamp: bool) -> Self:
        with rasterio.open(raster.path) as file:
            raw = file.read(1, window=window)
            valid = np.isfinite(raw)
            if file.nodata is not None:
                valid &= raw != file.nodata
            heights = raw.astype(np.float64) * file.scales[0] + file.offsets[0]
        return cls(raster, heights, valid, window.col_off, window.row_off, clamp)

    def sample(self, mapped: Floats) -> tuple[Floats, Bools]:
        """Height of the pixel under each mapped point, and whether that pixel has data."""
        x, y = self.raster.pixels(mapped)
        rows, columns = self.heights.shape
        column = np.floor(x).astype(np.int64) - self.column
        row = np.floor(y).astype(np.int64) - self.row
        inside = (column >= 0) & (column < columns) & (row >= 0) & (row < rows)
        np.clip(column, 0, columns - 1, out=column)
        np.clip(row, 0, rows - 1, out=row)
        valid = self.valid[row, column]
        return self.heights[row, column], valid if self.clamp else valid & inside
