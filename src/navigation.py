"""Read track files.

Every radar has its own format. Each reader here turns one of them into Positions. To support a new format,
write a reader and add it to READERS.
"""

import re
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

MOON = "+proj=longlat +R=1737400 +no_defs"
KAGUYA_RECORD = np.dtype(
    {
        "names": ["delay", "latitude", "longitude", "altitude"],
        "formats": ["<f4"] * 4,
        "offsets": [23, 29, 33, 37],
        "itemsize": 41,
    }
)
KAGUYA_DT = 6.25e6 / 2048 / 1e10  # seconds in a row: 2048 points at 6.25 MHz, of a sweep of 10 kHz per us

type Floats = NDArray[np.float64]


@dataclass(frozen=True)
class Positions:
    """Where the platform was for each column of the radar image.

    Positions are measured from the center of the body and turn with it. The datum is the time to take off
    each echo, so that a fixed height stays on the same row of the image.
    """

    xyz: Floats  # (columns, 3), meters
    datum: Floats  # (columns,), seconds


def kaguya_columns(path: Path) -> int:
    """Look up the number of columns of a Kaguya radar image.

    It is only in the label, the .lbl file next to the image.
    """
    found = re.search(r"LINE_SAMPLES\s*=\s*(\d+)", path.with_suffix(".lbl").read_text(encoding="ascii"))
    if not found:
        raise ValueError(f"The label of {path} does not give LINE_SAMPLES")
    return int(found[1])


def geocentric(crs: pyproj.CRS) -> pyproj.CRS:
    """Return the Cartesian coordinate system that belongs to another one.

    Both use the same ellipsoid, so no datum shift happens between them.
    """
    return GeocentricCRS(datum=crs.geodetic_crs.datum)  # type: ignore[union-attr]


def _to_xyz(navsys: str, lon: Floats, lat: Floats, height: Floats) -> Floats:
    """Convert longitude, latitude and height to Cartesian coordinates.

    Angles are in degrees and heights in meters above the ellipsoid of the coordinate system.
    """
    crs = pyproj.CRS(navsys)
    transformer = pyproj.Transformer.from_crs(crs, geocentric(crs), always_xy=True)
    return np.column_stack(transformer.transform(lon, lat, height))


def _xyz(table: pd.DataFrame) -> Floats:
    """Take Cartesian coordinates from a table.

    The columns have to be called x, y and z, and hold meters.
    """
    return table[["x", "y", "z"]].to_numpy(np.float64)


def _no_datum(position: Floats) -> Positions:
    """Keep echo times as measured from the platform.

    Airborne radar images usually start when the pulse leaves the antenna.
    """
    return Positions(position, np.zeros(len(position)))


def _sharad(path: Path, _navsys: str, areoid: float | None = None) -> Positions:
    """Read a SHARAD geometry table from NASA's archive.

    The datum is the areoid, the sea level of Mars, at row 1800. Its radius comes from the table unless one
    is given in meters.
    """
    names = ["trace", "time", "lat", "lon", "areoid", "radius", "vradial", "vtangential", "sza", "phase"]
    table = pd.read_csv(path, names=names)
    lat, lon = np.radians(table["lat"].to_numpy()), np.radians(table["lon"].to_numpy())
    radius = 1000 * table["radius"].to_numpy()
    direction = np.column_stack((np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)))
    datum_radius = 1000 * table["areoid"].to_numpy() if areoid is None else areoid
    return Positions(radius[:, None] * direction, 2 * (radius - datum_radius) / C - SHARAD_DATUM)


def _sharad_qda(path: Path, navsys: str) -> Positions:
    """Read a SHARAD track in the QDA format.

    This keeps the datum of simc 1, which looks wrong: it uses kilometers where the others use meters. There
    is no public file to check it with.
    """
    names = ["trace", "epoch", "alt", "sza", "lat", "lon", "nadir", "vrad", "vtan", "dist"]
    table = pd.read_csv(path, names=[*names, "tshift", "radius", "utc0", "utc1"], sep=r"\s+")
    lon, lat, altitude = (table[key].to_numpy(np.float64) for key in ("lon", "lat", "alt"))
    position = _to_xyz(navsys, lon, lat, 1000 * altitude)
    # The original also uses kilometers in this datum. No public file is available to check it.
    return Positions(position, 2 * altitude / C - SHARAD_DATUM)


def _marsis(path: Path, _navsys: str) -> Positions:
    """Read a MARSIS track from NASA's archive.

    Each record has 215 bytes, with the position in kilometers at byte 63. The datum is the ellipsoid of
    Mars, at row 256.
    """
    record = np.dtype({"names": ["position"], "formats": [(">f8", 3)], "offsets": [63], "itemsize": 215})
    position = np.fromfile(path, record)["position"].astype(np.float64) * 1e3
    radius = np.linalg.norm(position, axis=1)
    sine = position[:, 2] / radius
    a, b = 3396190, 3376200
    ellipsoid = a * b / np.sqrt(a**2 * sine**2 + b**2 * (1 - sine**2))
    return Positions(position, 2 * (radius - ellipsoid) / C - 256 / 1.4e6)


def _kaguya(path: Path, _navsys: str) -> Positions:
    """Read a track from a radar image of Kaguya, the Japanese lunar orbiter.

    The label does not say at which height the image starts. It is the highest altitude minus the shortest
    delay, which fits the surface echoes of the files tested. The number of rows follows from the same rule,
    so it is checked here. Broken records have no altitude, and get positions in between their neighbors.

    The strongest echoes come about 5 rows (200 m) later than the ground in the simulation. The cause is unknown.
    """
    records = np.fromfile(path, KAGUYA_RECORD, count=kaguya_columns(path))
    longitude = records["longitude"].astype(np.float64)
    altitude, delay = records["altitude"] * 1000.0, records["delay"] * 1e-6 * C / 2
    good = (altitude > 0) & (delay > 1)
    if not good.any():
        raise ValueError(f"{path} has no altitudes")
    start = altitude[good].max() - delay[good].min()
    rows = path.stat().st_size / len(records) - KAGUYA_RECORD.itemsize
    expected = 1024 + (start - (altitude - delay)[good].min()) / (KAGUYA_DT * C / 2)
    if abs(rows - expected) > 2:
        raise ValueError(f"{path} has {rows:.0f} rows instead of {expected:.0f}, so its heights are unknown")
    column = np.arange(len(records))
    altitude = np.interp(column, column[good], altitude[good])
    position = _to_xyz(
        MOON,
        np.interp(column, column[good], np.unwrap(longitude[good], period=360)),
        np.interp(column, column[good], records["latitude"][good]),
        altitude,
    )
    return Positions(position, 2 * (altitude - start) / C)


def _fixed_height(path: Path, _navsys: str, *, height: float, samples: int) -> Positions:
    """Read Cartesian positions of an orbit at constant height.

    The datum lies at that height below the platform, in the given row of the image.
    """
    position = _xyz(pd.read_csv(path))
    return Positions(position, np.full(len(position), 2 * height / C - samples * SHARAD_DT))


def _cartesian(path: Path, _navsys: str) -> Positions:
    """Read Cartesian positions from a table with a header.

    The columns are x, y and z, in meters.
    """
    return _no_datum(_xyz(pd.read_csv(path)))


def _cartesian_no_header(path: Path, _navsys: str) -> Positions:
    """Read Cartesian positions from a table without a header.

    The first three columns are x, y and z, in meters.
    """
    return _no_datum(_xyz(pd.read_csv(path, names=["x", "y", "z"])))


def _dji(path: Path, navsys: str) -> Positions:
    """Read the track of a drone.

    The columns are lon, lat and hgt, in degrees and in meters above the ellipsoid.
    """
    table = pd.read_csv(path)
    return _no_datum(_to_xyz(navsys, *(table[key].to_numpy(np.float64) for key in ("lon", "lat", "hgt"))))


def _oib(path: Path, navsys: str) -> Positions:
    """Read an HDF5 file of the airborne surveys of Alaska.

    Processed positions are used if the file has them. Raw ones repeat until the receiver has a new fix, so
    this interpolates between the changes.
    """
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


def _ghog(path: Path, navsys: str) -> Positions:
    """Read an HDF5 file of the bsi_airipr instrument.

    Positions come from the most processed group that the file has.
    """
    with h5py.File(path) as file:
        group = next((name for name in ("proc", "restack") if name in file), "raw")
        fixes = file[group]["gps0"][:]
    return _no_datum(_to_xyz(navsys, fixes["lon"], fixes["lat"], fixes["hgt"]))


type Reader = Callable[[Path, str], Positions]

# The names that config files use in navfunc.
READERS: dict[str, Reader] = {
    "GetNav_FPBgeom": _sharad,
    "GetNav_FPBgeom_PDS": partial(_sharad, areoid=3396000),
    "GetNav_QDAetm": _sharad_qda,
    "GetNav_MARSIS": _marsis,
    "kaguya": _kaguya,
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


def read(name: str, path: str | Path, navsys: str) -> Positions:
    """Read a track file with one of the READERS.

    Raises ValueError if the track does not move, or has positions that are not numbers.
    """
    positions = READERS[name](Path(path), navsys)
    if len(np.unique(positions.xyz, axis=0)) < 2:
        raise ValueError(f"{path} needs at least two different positions")
    if not np.isfinite(positions.xyz).all():
        raise ValueError(f"{path} has positions that are not numbers")
    return positions
