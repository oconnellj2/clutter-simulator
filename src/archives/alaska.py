"""The Arizona Radio-Echo Sounder (ARES), flown over the glaciers of Alaska for NASA's Operation IceBridge.

The recordings need a login at the National Snow and Ice Data Center (NSIDC). Nothing here does: the
tracks are part of simc, the radar images are the public previews, and the terrain is ArcticDEM.
"""

import re
from functools import cache
from importlib.resources import files
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.typing import NDArray
from PIL import Image

from ..cache import MissingError, cache_folder, fetch, write_atomically
from ..positions import Floats, to_xyz
from .archive import Archive
from .maps import arctic

PREVIEWS = "https://data.nsidc.earthdatacloud.nasa.gov/nsidc-cumulus-prod-public/ICEBRIDGE/IRARES1B/1"
WGS84 = "+proj=longlat +datum=WGS84 +no_defs"
DECIBELS = 0.126  # per gray level of a preview, measured with the recording IRARES1B_20150826-200755
ROWS = 2000  # samples of 10 ns that a preview covers. Some recordings have longer samples, and fewer rows.
SPACING = (
    10  # meters between simulated positions. The facets are larger, so more would not show anything new.
)


@cache
def _tracks() -> dict[str, tuple[NDArray[np.int64], Floats]]:
    """Read the tracks of all recordings, which tests/make_alaska_tracks.py collected.

    Each has some columns of the recording, and their latitude, longitude and height above the ellipsoid.
    """
    with np.load(str(files(__package__) / "alaska.npz")) as file:
        column, *fixes = np.cumsum(file["differences"], axis=1, dtype=np.int64)
        names, stop = file["id"], np.cumsum(file["count"])
    values = np.array(fixes, np.float64) / np.array([[1e6], [1e6], [10.0]])
    parts = [slice(*ends) for ends in zip(np.append(0, stop[:-1]), stop, strict=True)]
    return {str(name): (column[part], values[:, part]) for name, part in zip(names, parts, strict=True)}


class Alaska(Archive):
    """Recordings from 2015 to 2021. An ID such as IRARES1B_20160525-210510 ends in the start time.

    Only every second column is used, as in most of the previews.
    """

    radar = "ARES"
    body = "earth"
    instrument = "ares"
    example = "IRARES1B_20160525-210510"
    pattern = re.compile(r"IRARES1B_\d{8}-\d{6}")

    def _positions(self, observation: str) -> Floats:
        """Return latitude, longitude and height for each column, as (3, columns).

        They stay the same until the plane is SPACING further, because repeated positions are simulated once.
        """
        if observation not in _tracks():
            raise MissingError(f"{observation} is not in the list of recordings")
        known, fixes = _tracks()[observation]
        columns = np.arange(0, known[-1], 2)
        position = np.array([np.interp(columns, known, row) for row in fixes])
        north, east = (
            np.diff(position[0]) * 111e3,
            np.diff(position[1]) * 111e3 * np.cos(np.radians(position[0, 1:])),
        )
        step = np.cumsum(np.append(0, np.hypot(north, east))) // SPACING
        return position[:, np.searchsorted(step, step)]

    def track(self, observation: str) -> Path:
        """Write the track to a table in the cache."""
        path = cache_folder() / "alaska" / f"{observation}.csv"
        table = pd.DataFrame(self._positions(observation).T, columns=["lat", "lon", "hgt"])
        path.parent.mkdir(parents=True, exist_ok=True)
        write_atomically(path, table.to_csv(index=False))
        return path

    def terrain(self, observation: str, reach: float) -> Path:
        """Download the part of ArcticDEM around the track."""
        latitude, longitude, height = self._positions(observation)
        return arctic(observation, to_xyz(WGS84, longitude, latitude, height), reach)

    def radar_image(self, observation: str) -> Floats:
        """Download the public preview.

        Previews have different resolutions, and all cover the whole track and the first ROWS samples.
        """
        day = f"{observation[9:13]}/{observation[13:15]}/{observation[15:17]}"
        with Image.open(fetch(f"{PREVIEWS}/{day}/{observation}.png", "alaska")) as preview:
            gray = np.asarray(preview.convert("L"), np.float64)
        rows, columns = ROWS, self._positions(observation).shape[1]
        row = np.arange(rows) * gray.shape[0] // rows
        column = np.arange(columns) * gray.shape[1] // columns
        power: Floats = 10 ** (gray[np.ix_(row, column)] * DECIBELS / 10)
        return power

    def observations(self) -> pd.DataFrame:
        """List all recordings."""
        ends = np.array([fixes[:2, [0, -1]].ravel() for _, fixes in _tracks().values()])
        names = ["start_latitude", "stop_latitude", "start_longitude", "stop_longitude"]
        table = pd.DataFrame(ends, columns=names)
        table[names[2:]] %= 360
        table.insert(0, "id", list(_tracks()))
        table.insert(1, "start", pd.to_datetime(table["id"].str[9:], format="%Y%m%d-%H%M%S"))
        return table

    def segments(self) -> pd.DataFrame:
        """List the parts between the stored positions, because planes turn."""
        tracks = _tracks()
        fixes = [fixes[:2] for _, fixes in tracks.values()]
        start = np.concatenate([part[:, :-1] for part in fixes], axis=1)
        stop = np.concatenate([part[:, 1:] for part in fixes], axis=1)
        return pd.DataFrame(
            {
                "id": np.repeat(list(tracks), [part.shape[1] - 1 for part in fixes]),
                "start_latitude": start[0],
                "stop_latitude": stop[0],
                "start_longitude": start[1],
                "stop_longitude": stop[1],
            }
        )
