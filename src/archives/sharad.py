"""SHARAD on Mars Reconnaissance Orbiter, from NASA's Planetary Data System."""

import re
from pathlib import Path

import numpy as np
import pandas as pd

from ..cache import fetch
from ..positions import C, Floats, Positions
from .archive import Archive
from .maps import PDS, mola_along

RADARGRAMS = f"{PDS}/mro/mro-m-sharad-5-radargram-v2/mrosh_2101"
SIMULATIONS = f"{PDS}/mro/urn-nasa-pds-mro_sharad_simulations/data"
ROWS = 3600
SAMPLE_TIME = 37.5e-9
DATUM = 1800 * SAMPLE_TIME  # the datum sits at sample 1800 of a radar image

INDEX_COLUMNS = {
    2: "product",
    6: "start",
    8: "start_latitude",
    9: "stop_latitude",
    10: "start_longitude",
    11: "stop_longitude",
}


def read_track(path: Path, _navsys: str, areoid: float | None = None) -> Positions:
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
    return Positions(radius[:, None] * direction, 2 * (radius - datum_radius) / C - DATUM)


class Sharad(Archive):
    """Observations of Mars since 2006.

    An ID such as s_00168901 is the orbit number (001689) and the number within that orbit (01).
    """

    radar = "SHARAD"
    body = "mars"
    instrument = "sharad_fpb"
    example = "s_00168901"
    pattern = re.compile(r"s_\d{8}")

    def track(self, observation: str) -> Path:
        """Download the geometry table."""
        return fetch(f"{RADARGRAMS}/data/geom/{observation[:6]}xx/{observation}_geom.tab", "sharad")

    def terrain(self, observation: str, reach: float, *, like_archive: bool = False) -> Path:
        """Download the MOLA terrain along the track. See maps.mola() for like_archive."""
        track = read_track(self.track(observation), "").xyz
        return mola_along(track, reach, like_archive=like_archive)

    def radar_image(self, observation: str) -> Floats:
        """Download the radargram."""
        path = fetch(f"{RADARGRAMS}/data/rgram/{observation[:6]}xx/{observation}_rgram.img", "sharad")
        return np.fromfile(path, "<f4").reshape(ROWS, -1).astype(np.float64)

    def observations(self) -> pd.DataFrame:
        """List all observations, from an index of 15 MB."""
        path = fetch(f"{RADARGRAMS}/index/index.tab", "sharad")
        table = pd.read_csv(path, header=None, usecols=list(INDEX_COLUMNS)).rename(columns=INDEX_COLUMNS)
        table = table[table["product"].str.contains("_RGRAM")].reset_index(drop=True)
        table["start"] = pd.to_datetime(table["start"])
        table.insert(0, "id", table.pop("product").str[:10].str.lower())
        return table

    def simulation(self, observation: str) -> tuple[Path, Path]:
        """Download NASA's clutter simulation of an observation.

        Returns the image, and the table with the positions of the first and nadir echoes.
        """
        base = f"{SIMULATIONS}/{observation[:6]}xx/{observation}/{observation}"
        return fetch(f"{base}_sim.img", "simulations"), fetch(f"{base}_rtrn.csv", "simulations")
