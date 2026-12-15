"""Read terrain heights and place points on the ground.

Points are Cartesian, in meters from the center of the body. Each terrain file says which ellipsoid its
heights refer to, and that ellipsoid is always used for it.
"""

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

from .navigation import geocentric

type Floats = NDArray[np.float64]
type Bools = NDArray[np.bool_]

# Extra terrain around the corners of the track, because straight edges on the ground are curved on a map.
MARGIN_PIXELS = 4
MARGIN_SHARE = 0.02


@dataclass(frozen=True)
class TerrainFile:
    """A terrain file and where it lies on the body.

    This only holds the header, so it is quick to send to other processes. TerrainWindow holds heights.
    """

    path: Path
    crs: pyproj.CRS
    transform: Affine
    width: int
    height: int

    @classmethod
    def open(cls, path: str | Path) -> Self:
        """Read the header of any raster that GDAL supports.

        Raises ValueError if the file has no coordinate system.
        """
        with rasterio.open(path) as file:
            if file.crs is None:
                raise ValueError(f"{path} has no coordinate reference system")
            crs = pyproj.CRS.from_user_input(file.crs)
            return cls(Path(path), crs, file.transform, file.width, file.height)

    @cached_property
    def to_map(self) -> pyproj.Transformer:
        """Conversion from Cartesian coordinates to those of the map.

        Gives the map x, the map y and the height above the ellipsoid.
        """
        return pyproj.Transformer.from_crs(geocentric(self.crs), self.crs, always_xy=True)

    @cached_property
    def axes(self) -> tuple[float, float]:
        """Semi-major and semi-minor axis of the ellipsoid, in meters.

        Heights in the file are measured from this ellipsoid.
        """
        ellipsoid = self.crs.ellipsoid
        if ellipsoid is None:
            raise ValueError(f"The coordinate reference system of {self.path} has no ellipsoid")
        return ellipsoid.semi_major_metre, ellipsoid.semi_minor_metre

    @cached_property
    def sphere(self) -> float | None:
        """Radius of the ellipsoid if it is a sphere, or else None.

        Points above a sphere can be moved up and down without a map conversion, which is much faster.
        """
        a, b = self.axes
        return a if a == b else None

    @property
    def pixel_meters(self) -> float:
        """Approximate size of a pixel on the ground, in meters.

        Maps in degrees are measured at the equator.
        """
        size = max(abs(self.transform.a), abs(self.transform.e))
        if self.crs.is_geographic:
            return float(np.radians(size) * self.axes[0])
        return float(size * self.crs.axis_info[0].unit_conversion_factor)

    def project(self, points: Floats) -> Floats:
        """Convert Cartesian points to map x, map y and height.

        Both arrays have the coordinate as their first axis, and any shape after it.
        """
        return np.stack(self.to_map.transform(*points))

    def pixels(self, mapped: Floats) -> tuple[Floats, Floats]:
        """Find the column and row of points from project().

        The results have fractions, and whole numbers are the edges of pixels.
        """
        column, row = ~self.transform @ (mapped[0], mapped[1])
        return column, row

    def place(self, points: Floats, mapped: Floats, heights: Floats) -> Floats:
        """Move Cartesian points straight up or down to the given heights.

        Needs the same points from project() as well, to avoid converting them twice.
        """
        if self.sphere is not None:
            lowered: Floats = points * (
                (self.sphere + heights) / np.sqrt(np.einsum("i...,i...", points, points))
            )
            return lowered
        return np.stack(self.to_map.transform(mapped[0], mapped[1], heights, direction="INVERSE"))

    def window(self, points: Floats) -> Window:
        """Find the part of the file that surrounds some Cartesian points.

        Adds a margin, because straight edges on the ground are curved on a map. Raises ValueError if the
        points are all outside of the file.
        """
        x, y = self.pixels(self.project(points))
        margin = MARGIN_PIXELS + MARGIN_SHARE * max(np.ptp(x), np.ptp(y))
        column, row = (max(0, int(np.min(v) - margin)) for v in (x, y))
        right = min(self.width, int(np.max(x) + margin) + 1)
        bottom = min(self.height, int(np.max(y) + margin) + 1)
        if right <= column or bottom <= row:
            raise ValueError(f"The track is outside of {self.path}")
        return Window(column, row, right - column, bottom - row)


@dataclass(frozen=True)
class TerrainWindow:
    """The heights of one part of a terrain file, in memory.

    Column and row say where the part starts in the file. If clamp is set, points beyond it get the height
    of the nearest edge pixel.
    """

    raster: TerrainFile
    heights: Floats
    valid: Bools
    column: int
    row: int
    clamp: bool  # use the nearest edge pixel for points beyond the raster

    @classmethod
    def read(cls, raster: TerrainFile, window: Window, *, clamp: bool) -> Self:
        """Load the heights of a window.

        Applies the scale and offset of the file, and marks pixels without data.
        """
        with rasterio.open(raster.path) as file:
            raw = file.read(1, window=window)
            valid = np.isfinite(raw)
            if file.nodata is not None:
                valid &= raw != file.nodata
            heights = raw.astype(np.float64) * file.scales[0] + file.offsets[0]
        return cls(raster, heights, valid, window.col_off, window.row_off, clamp)

    def sample(self, mapped: Floats) -> tuple[Floats, Bools]:
        """Look up the heights under points from project().

        Takes the pixel that each point falls in, without interpolation. Also returns which heights are real
        data.
        """
        x, y = self.raster.pixels(mapped)
        rows, columns = self.heights.shape
        column = np.floor(x).astype(np.int64) - self.column
        row = np.floor(y).astype(np.int64) - self.row
        inside = (column >= 0) & (column < columns) & (row >= 0) & (row < rows)
        np.clip(column, 0, columns - 1, out=column)
        np.clip(row, 0, rows - 1, out=row)
        valid = self.valid[row, column]
        return self.heights[row, column], valid if self.clamp else valid & inside
