"""MARSIS on Mars Express, from NASA's Planetary Data System."""

import re
from pathlib import Path

import numpy as np

from ..cache import DataError, fetch
from ..positions import C, Positions
from .archive import Archive
from .maps import PDS, mola_along

# The last orbit in each volume.
VOLUMES = (
    (2418, "mex-m-marsis-2-edr-v2/mexme_1001"),
    (4918, "mex-m-marsis-2-edr-ext1-v2/mexme_1002"),
    (6836, "mex-m-marsis-2-edr-ext2-v1/mexme_1003"),
    (11454, "mex-m-marsis-2-edr-ext3-v1/mexme_1004"),
    (13960, "mex-m-marsis-2-edr-ext4-v1/mexme_1005"),
    (16469, "mex-m-marsis-2-edr-ext5-v1/mexme_1006"),
    (18975, "mex-m-marsis-2-edr-ext6-v1/mexme_1007"),
    (20228, "mex-m-marsis-2-edr-ext7-v1/mexme_1008"),
)


def read_track(path: Path, _navsys: str) -> Positions:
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


class Marsis(Archive):
    """Observations of Mars since 2005. An ID such as e_08700 is the orbit number.

    The archive has no ready radar images, and no list of observations that simc can read.
    """

    radar = "MARSIS"
    body = "mars"
    instrument = "marsis"
    example = "e_08700"
    pattern = re.compile(r"e_\d{5}")

    def track(self, observation: str) -> Path:
        """Download the track. Raises DataError for orbits after the last volume."""
        orbit = int(observation[2:])
        for last, volume in VOLUMES:
            if orbit <= last:
                name = f"{observation}_ss3_trk_cmp_m_g.dat"
                return fetch(f"{PDS}/mex/{volume}/data/edr{orbit // 10:04d}x/{name}", "marsis")
        raise DataError(f"MARSIS data is only available up to orbit {VOLUMES[-1][0]}")

    def terrain(self, observation: str, reach: float) -> Path:
        """Download the MOLA terrain along the track."""
        return mola_along(read_track(self.track(observation), "").xyz, reach)
