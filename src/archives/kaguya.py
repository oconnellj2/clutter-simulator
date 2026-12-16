"""The Lunar Radar Sounder on the Japanese orbiter Kaguya, from JAXA."""

import re
from importlib.resources import files
from pathlib import Path

import numpy as np
import pandas as pd

from ..cache import fetch
from ..positions import C, Floats, Positions, to_xyz
from .archive import Archive
from .maps import lola

IMAGES = "https://data.darts.isas.jaxa.jp/pub/pds3/sln-l-lrs-5-sndr-ss-high-v2.0"
MOON = "+proj=longlat +R=1737400 +no_defs"
RECORD = np.dtype(
    {
        "names": ["delay", "latitude", "longitude", "altitude"],
        "formats": ["<f4"] * 4,
        "offsets": [23, 29, 33, 37],
        "itemsize": 41,
    }
)
SAMPLE_TIME = 6.25e6 / 2048 / 1e10  # seconds in a row: 2048 points at 6.25 MHz, of a sweep of 10 kHz per us
DECIBELS = 115.3 / 255  # per gray level, from the labels


def image_columns(path: Path) -> int:
    """Look up the number of columns of a Kaguya radar image.

    It is only in the label, the .lbl file next to the image.
    """
    found = re.search(r"LINE_SAMPLES\s*=\s*(\d+)", path.with_suffix(".lbl").read_text(encoding="ascii"))
    if not found:
        raise ValueError(f"The label of {path} does not give LINE_SAMPLES")
    return int(found[1])


def read_track(path: Path, _navsys: str) -> Positions:
    """Read a track from a radar image of Kaguya, the Japanese lunar orbiter.

    The label does not say at which height the image starts. It is the highest altitude minus the shortest
    delay, which fits the surface echoes of the files tested. The number of rows follows from the same rule,
    so it is checked here. Broken records have no altitude, and get positions in between their neighbors.

    The strongest echoes come up to 8 rows (370 m) later than the simulated ground, and 3 rows in the median of
    15 random tracks. The difference is constant along most tracks, and its cause is unknown.
    """
    records = np.fromfile(path, RECORD, count=image_columns(path))
    longitude = records["longitude"].astype(np.float64)
    altitude, delay = records["altitude"] * 1000.0, records["delay"] * 1e-6 * C / 2
    good = (altitude > 0) & (delay > 1)
    if not good.any():
        raise ValueError(f"{path} has no altitudes")
    start = altitude[good].max() - delay[good].min()
    rows = path.stat().st_size / len(records) - RECORD.itemsize
    expected = 1024 + (start - (altitude - delay)[good].min()) / (SAMPLE_TIME * C / 2)
    if abs(rows - expected) > 2:
        raise ValueError(f"{path} has {rows:.0f} rows instead of {expected:.0f}, so its heights are unknown")
    column = np.arange(len(records))
    altitude = np.interp(column, column[good], altitude[good])
    position = to_xyz(
        MOON,
        np.interp(column, column[good], np.unwrap(longitude[good], period=360)),
        np.interp(column, column[good], records["latitude"][good]),
        altitude,
    )
    return Positions(position, 2 * (altitude - start) / C)


class Kaguya(Archive):
    """Observations of the Moon from November 2007 to November 2008.

    An ID such as LRS_SWH_RV20_20071220011059 ends in the start time.
    """

    radar = "Kaguya"
    body = "moon"
    instrument = "kaguya"
    example = "LRS_SWH_RV20_20071220011059"
    pattern = re.compile(r"LRS_SWH_RV20_\d{14}")

    def track(self, observation: str) -> Path:
        """Download the radar image, which has the track in it, and its label."""
        base = f"{IMAGES}/{observation[13:21]}/data/{observation}"
        fetch(f"{base}.lbl", "kaguya")
        return fetch(f"{base}.img", "kaguya")

    def terrain(self, observation: str, reach: float) -> Path:  # noqa: ARG002
        """Download the LOLA terrain of the whole Moon."""
        return lola()

    def radar_image(self, observation: str) -> Floats:
        """Download the radar image."""
        path = self.track(observation)
        columns = image_columns(path)
        pixels = np.fromfile(path, "u1", offset=columns * RECORD.itemsize)
        image: Floats = 10 ** ((255.0 - pixels.reshape(-1, columns)) * DECIBELS / 10)
        return image

    def observations(self) -> pd.DataFrame:
        """List all observations.

        The list is part of simc, because JAXA's index has no positions. tests/make_kaguya_index.py made it.
        """
        table = pd.read_csv(str(files(__package__) / "kaguya.csv"))
        table.insert(1, "start", pd.to_datetime(table["id"].str[-14:], format="%Y%m%d%H%M%S"))
        return table
