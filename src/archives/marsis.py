"""MARSIS on Mars Express, from NASA's Planetary Data System."""

import re
from pathlib import Path

import numpy as np

from ..cache import DataError, fetch
from ..positions import C, Floats, Positions
from .archive import Archive
from .ionosphere import remove_delay
from .maps import PDS, mola_along

# The last orbit in each volume. The raw data and the images have the same volumes.
VOLUMES = (
    (2418, "v2", 1001),
    (4918, "ext1-v1", 1002),
    (6836, "ext2-v1", 1003),
    (11454, "ext3-v1", 1004),
    (13960, "ext4-v1", 1005),
    (16469, "ext5-v1", 1006),
    (18975, "ext6-v1", 1007),
    (20228, "ext7-v1", 1008),
)
# The parts of a record of an image that simc needs: two frequencies, and the echoes of the filter that looks
# straight down, for each of them.
IMAGE_RECORD = np.dtype(
    {
        "names": ["frequency", "first", "second"],
        "formats": [("<f4", 2), ("<f4", 512), ("<f4", 512)],
        "offsets": [0, 4134, 16422],
        "itemsize": 24823,
    }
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


def _volume(orbit: int) -> tuple[str, int]:
    """Look up in which part of the archive an orbit is, and in which volume."""
    for last, part, volume in VOLUMES:
        if orbit <= last:
            return part, volume
    raise DataError(f"MARSIS data is only available up to orbit {VOLUMES[-1][0]}")


class Marsis(Archive):
    """Observations of Mars since 2005. An ID such as e_08700 is the orbit number.

    The archive has no list of observations that simc can read.
    """

    radar = "MARSIS"
    body = "mars"
    instrument = "marsis"
    example = "e_08700"
    pattern = re.compile(r"e_\d{5}")

    def track(self, observation: str) -> Path:
        """Download the track. Raises DataError for orbits after the last volume."""
        orbit = int(observation[2:])
        part, volume = _volume(orbit)
        folder = f"{PDS}/mex/mex-m-marsis-2-edr-{part}/mexme_{volume}/data/edr{orbit // 10:04d}x"
        return fetch(f"{folder}/{observation}_ss3_trk_cmp_m_g.dat", "marsis")

    def radar_image(self, observation: str) -> Floats:
        """Download the image of the higher frequency, and remove the delay of the ionosphere.

        The power is relative to the noise in each column, because the receiver changes its gain.
        """
        orbit = int(observation[2:])
        part, volume = _volume(orbit)
        folder = f"{PDS}/mex/mex-m-marsis-3-rdr-ss-{part}/mexmrs_{volume}/data/rdr{orbit // 10:04d}x"
        path = fetch(f"{folder}/r_{orbit:05d}_ss3_trk_cmp_m.dat", "marsis")
        records = np.fromfile(path, IMAGE_RECORD)
        megahertz = records["frequency"].astype(np.float64) / 1e6
        if (megahertz[:, 0] == megahertz[:, 1]).all():
            raise DataError(
                f"{observation} has only one frequency, so the delay of the ionosphere is unknown"
            )
        images = []
        for name in ("first", "second"):
            power = records[name].T.astype(np.float64) ** 2
            images.append(power / np.maximum(np.median(power, axis=0), 1e-30))
        return remove_delay(images[0], images[1], megahertz)

    def terrain(self, observation: str, reach: float) -> Path:
        """Download the MOLA terrain along the track."""
        return mola_along(read_track(self.track(observation), "").xyz, reach)
