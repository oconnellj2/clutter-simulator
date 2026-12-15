"""Read flight tracks.

Each reader returns the platform position in meters from the center of the body, and
the time in seconds to take off each echo so that the radar image has a fixed datum.
"""

from collections.abc import Callable
from dataclasses import dataclass
from functools import partial
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pyproj
from numpy.typing import NDArray
from pyproj.crs import GeocentricCRS

C = 299792458
SHARAD_DT = 37.5e-9
SHARAD_DATUM = 1800 * SHARAD_DT  # the datum sits at sample 1800 of a SHARAD radargram

type Floats = NDArray[np.float64]


@dataclass(frozen=True)
class Navigation:
    position: Floats  # (columns, 3)
    datum: Floats  # (columns,)


def geocentric(crs: pyproj.CRS) -> pyproj.CRS:
    """Cartesian coordinates on the same ellipsoid as another coordinate system."""
    return GeocentricCRS(datum=crs.geodetic_crs.datum)  # type: ignore[union-attr]


def _to_xyz(navsys: str, lon: Floats, lat: Floats, height: Floats) -> Floats:
    crs = pyproj.CRS(navsys)
    transformer = pyproj.Transformer.from_crs(crs, geocentric(crs), always_xy=True)
    return np.column_stack(transformer.transform(lon, lat, height))


def _xyz(table: pd.DataFrame) -> Floats:
    return table[["x", "y", "z"]].to_numpy(np.float64)


def _no_datum(position: Floats) -> Navigation:
    return Navigation(position, np.zeros(len(position)))


def _sharad(path: Path, _navsys: str, areoid: float | None = None) -> Navigation:
    """SHARAD geometry table from the PDS. The areoid, in meters, defaults to the one in the table."""
    names = ["trace", "time", "lat", "lon", "areoid", "radius", "vradial", "vtangential", "sza", "phase"]
    table = pd.read_csv(path, names=names)
    lat, lon = np.radians(table["lat"].to_numpy()), np.radians(table["lon"].to_numpy())
    radius = 1000 * table["radius"].to_numpy()
    direction = np.column_stack((np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)))
    datum_radius = 1000 * table["areoid"].to_numpy() if areoid is None else areoid
    return Navigation(radius[:, None] * direction, 2 * (radius - datum_radius) / C - SHARAD_DATUM)


def _sharad_qda(path: Path, navsys: str) -> Navigation:
    names = ["trace", "epoch", "alt", "sza", "lat", "lon", "nadir", "vrad", "vtan", "dist"]
    table = pd.read_csv(path, names=[*names, "tshift", "radius", "utc0", "utc1"], sep=r"\s+")
    lon, lat, altitude = (table[key].to_numpy(np.float64) for key in ("lon", "lat", "alt"))
    position = _to_xyz(navsys, lon, lat, 1000 * altitude)
    # The original also uses kilometers in this datum. No public file is available to check it.
    return Navigation(position, 2 * altitude / C - SHARAD_DATUM)


def _marsis(path: Path, _navsys: str) -> Navigation:
    record = np.dtype({"names": ["position"], "formats": [(">f8", 3)], "offsets": [63], "itemsize": 215})
    position = np.fromfile(path, record)["position"].astype(np.float64) * 1e3
    radius = np.linalg.norm(position, axis=1)
    sine = position[:, 2] / radius
    a, b = 3396190, 3376200
    ellipsoid = a * b / np.sqrt(a**2 * sine**2 + b**2 * (1 - sine**2))
    return Navigation(position, 2 * (radius - ellipsoid) / C - 256 / 1.4e6)


def _fixed_height(path: Path, _navsys: str, *, height: float, samples: int) -> Navigation:
    """Body-fixed x, y, z with a datum at a fixed distance below the platform."""
    position = _xyz(pd.read_csv(path))
    return Navigation(position, np.full(len(position), 2 * height / C - samples * SHARAD_DT))


def _cartesian(path: Path, _navsys: str) -> Navigation:
    return _no_datum(_xyz(pd.read_csv(path)))


def _cartesian_no_header(path: Path, _navsys: str) -> Navigation:
    return _no_datum(_xyz(pd.read_csv(path, names=["x", "y", "z"])))


def _dji(path: Path, navsys: str) -> Navigation:
    table = pd.read_csv(path)
    return _no_datum(_to_xyz(navsys, *(table[key].to_numpy(np.float64) for key in ("lon", "lat", "hgt"))))


def _oib(path: Path, navsys: str) -> Navigation:
    """Airborne HDF5 files of the Alaska surveys."""
    with h5py.File(path) as file:
        if "ext/nav0" in file:
            fixes = file["ext/nav0"][:]
            lon, lat, height = fixes["lon"], fixes["lat"], fixes["hgt"]
        elif "raw/loc0" in file:
            fixes = file["raw/loc0"][:]
            # The receiver repeats each fix until the next one, so interpolate between the changes.
            place = fixes["lat"] + fixes["lon"] * 1e4
            first = np.sort(np.unique(place, return_index=True)[1])
            first[-1] = len(place) - 1
            every = np.arange(len(place))
            lon, lat, height = (np.interp(every, first, fixes[key][first]) for key in ("lon", "lat", "hgt"))
        else:
            raise ValueError(f"{path} has no ext/nav0 or raw/loc0 navigation")
    return _no_datum(_to_xyz(navsys, lon, lat, height))


def _ghog(path: Path, navsys: str) -> Navigation:
    with h5py.File(path) as file:
        group = next((name for name in ("proc", "restack") if name in file), "raw")
        fixes = file[group]["gps0"][:]
    return _no_datum(_to_xyz(navsys, fixes["lon"], fixes["lat"], fixes["hgt"]))


type Reader = Callable[[Path, str], Navigation]

# The names that config files use in navfunc.
READERS: dict[str, Reader] = {
    "GetNav_FPBgeom": _sharad,
    "GetNav_FPBgeom_PDS": partial(_sharad, areoid=3396000),
    "GetNav_QDAetm": _sharad_qda,
    "GetNav_MARSIS": _marsis,
    "GetNav_LRS": partial(_fixed_height, height=30000, samples=2400),
    "GetNav_ARISE": partial(_fixed_height, height=500000, samples=1800),
    "GetNav_MatisseEuropa": partial(_fixed_height, height=50000, samples=2400),
    "GetNav_MatisseCeres": partial(_fixed_height, height=50000, samples=2400),
    "GetNav_akHypo": _cartesian,
    "GetNav_simpleTest": _cartesian_no_header,
    "GetNav_DJI": _dji,
    "GetNav_akHDF": _oib,
    "GetNav_ghogHDF": _ghog,
}


def read(name: str, path: str | Path, navsys: str) -> Navigation:
    navigation = READERS[name](Path(path), navsys)
    if len(np.unique(navigation.position, axis=0)) < 2:
        raise ValueError(f"{path} needs at least two different positions")
    if not np.isfinite(navigation.position).all():
        raise ValueError(f"{path} has positions that are not numbers")
    return navigation
