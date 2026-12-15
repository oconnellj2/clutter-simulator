"""Where a radar was for each column of its image, and how to work that out."""

from dataclasses import dataclass

import numpy as np
import pyproj
from numpy.typing import NDArray
from pyproj.crs import GeocentricCRS

C = 299792458

type Floats = NDArray[np.float64]


@dataclass(frozen=True)
class Positions:
    """Where the platform was for each column of the radar image.

    Positions are measured from the center of the body and turn with it. The datum is the time to take off
    each echo, so that a fixed height stays on the same row of the image.
    """

    xyz: Floats  # (columns, 3), meters
    datum: Floats  # (columns,), seconds


def geocentric(crs: pyproj.CRS) -> pyproj.CRS:
    """Return the Cartesian coordinate system that belongs to another one.

    Both use the same ellipsoid, so no datum shift happens between them.
    """
    return GeocentricCRS(datum=crs.geodetic_crs.datum)  # type: ignore[union-attr]


def to_xyz(navsys: str, lon: Floats, lat: Floats, height: Floats) -> Floats:
    """Convert longitude, latitude and height to Cartesian coordinates.

    Angles are in degrees and heights in meters above the ellipsoid of the coordinate system.
    """
    crs = pyproj.CRS(navsys)
    transformer = pyproj.Transformer.from_crs(crs, geocentric(crs), always_xy=True)
    return np.column_stack(transformer.transform(lon, lat, height))
