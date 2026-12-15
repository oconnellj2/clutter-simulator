"""Read track files.

Every radar has its own format. Each reader turns one of them into Positions. The readers of public archives
are in archives/, and the others are here. To support a new format, write a reader and add it to READERS.
"""

from collections.abc import Callable
from functools import partial
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from .archives import kaguya, marsis, sharad
from .positions import C, Floats, Positions, to_xyz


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


def _sharad_qda(path: Path, navsys: str) -> Positions:
    """Read a SHARAD track in the QDA format.

    This keeps the datum of simc 1, which looks wrong: it uses kilometers where the others use meters. There
    is no public file to check it with.
    """
    names = ["trace", "epoch", "alt", "sza", "lat", "lon", "nadir", "vrad", "vtan", "dist"]
    table = pd.read_csv(path, names=[*names, "tshift", "radius", "utc0", "utc1"], sep=r"\s+")
    lon, lat, altitude = (table[key].to_numpy(np.float64) for key in ("lon", "lat", "alt"))
    position = to_xyz(navsys, lon, lat, 1000 * altitude)
    # The original also uses kilometers in this datum. No public file is available to check it.
    return Positions(position, 2 * altitude / C - sharad.DATUM)


def _fixed_height(path: Path, _navsys: str, *, height: float, samples: int) -> Positions:
    """Read Cartesian positions of an orbit at constant height.

    The datum lies at that height below the platform, in the given row of the image.
    """
    position = _xyz(pd.read_csv(path))
    return Positions(position, np.full(len(position), 2 * height / C - samples * sharad.SAMPLE_TIME))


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
    return _no_datum(to_xyz(navsys, *(table[key].to_numpy(np.float64) for key in ("lon", "lat", "hgt"))))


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
    return _no_datum(to_xyz(navsys, lon, lat, height))


def _ghog(path: Path, navsys: str) -> Positions:
    """Read an HDF5 file of the bsi_airipr instrument.

    Positions come from the most processed group that the file has.
    """
    with h5py.File(path) as file:
        group = next((name for name in ("proc", "restack") if name in file), "raw")
        fixes = file[group]["gps0"][:]
    return _no_datum(to_xyz(navsys, fixes["lon"], fixes["lat"], fixes["hgt"]))


type Reader = Callable[[Path, str], Positions]

# The names that config files use in navfunc.
READERS: dict[str, Reader] = {
    "GetNav_FPBgeom": sharad.read_track,
    "GetNav_FPBgeom_PDS": partial(sharad.read_track, areoid=3396000),
    "GetNav_QDAetm": _sharad_qda,
    "GetNav_MARSIS": marsis.read_track,
    "kaguya": kaguya.read_track,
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
