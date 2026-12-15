"""Collect the flight tracks of the Alaska radar recordings, in src/archives/alaska.npz.

The recordings need an Earthdata login, and have 65 MB or more each. This reads only the positions in them, so
that users need neither. Run with: EARTHDATA_TOKEN=... uv run tests/make_alaska_tracks.py
"""

import io
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import h5py
import numpy as np
import requests
from requests.adapters import HTTPAdapter
from urllib3 import Retry

CATALOG = (
    "https://cmr.earthdata.nasa.gov/search/granules.umm_json?short_name=IRARES1B&version=1&page_size=2000"
)
OUTPUT = Path(__file__).parents[1] / "src" / "archives" / "alaska.npz"
SPACING = 50  # meters between the positions to keep. The plane flies smoothly, so the rest is interpolated.
BLOCK = 1 << 16


class RemoteFile(io.RawIOBase):
    """A file on a server that is read in blocks, as far as they are needed."""

    def __init__(self, session, url):
        self.session, self.position, self.blocks = session, 0, {}
        # The login only goes to NASA. It answers with a temporary address, which needs none.
        token = {"Authorization": f"Bearer {os.environ['EARTHDATA_TOKEN']}"}
        reply = session.get(url, headers=token, allow_redirects=False, timeout=60)
        reply.raise_for_status()
        self.url = reply.headers["Location"]
        self.size = int(self._get(0, 0).headers["Content-Range"].split("/")[1])

    def _get(self, first, last):
        reply = self.session.get(self.url, headers={"Range": f"bytes={first}-{last}"}, timeout=60)
        reply.raise_for_status()
        return reply

    def readable(self):
        return True

    def seekable(self):
        return True

    def seek(self, offset, whence=io.SEEK_SET):
        self.position = offset + {io.SEEK_SET: 0, io.SEEK_CUR: self.position, io.SEEK_END: self.size}[whence]
        return self.position

    def tell(self):
        return self.position

    def readinto(self, buffer):
        stop = min(self.position + len(buffer), self.size)
        data = b""
        for number in range(self.position // BLOCK, (stop + BLOCK - 1) // BLOCK):
            if number not in self.blocks:
                last = min((number + 1) * BLOCK, self.size) - 1
                self.blocks[number] = self._get(number * BLOCK, last).content
            data += self.blocks[number]
        start = self.position % BLOCK
        data = data[start : start + stop - self.position]
        buffer[: len(data)] = data
        self.position += len(data)
        return len(data)


session = requests.Session()
retry = Retry(total=5, backoff_factor=2, status_forcelist=(429, 500, 502, 503, 504))
session.mount("https://", HTTPAdapter(max_retries=retry))
session.headers["User-Agent"] = "simc"


def recordings():
    reply = session.get(CATALOG, timeout=60)
    reply.raise_for_status()
    for item in reply.json()["items"]:
        links = [link["URL"] for link in item["umm"]["RelatedUrls"]]
        yield next(link for link in links if link.startswith("https") and link.endswith(".h5"))


def track(url):
    name = url.rsplit("/", 1)[1].removesuffix(".h5")
    try:
        with h5py.File(RemoteFile(session, url)) as file:
            samples, columns = file["drv/proc0"].shape
            precise = "ext/nav0" in file
            fixes = file["ext/nav0" if precise else "raw/loc0"][:]
            picks = [file.get(f"drv/pick/twtt_{kind}", np.zeros(1))[:] for kind in ("surf", "bed")]
            rate = file["raw/rx0"].attrs["samplingFrequency"]["value"]
        # The counts of lidar and glacier bed picks help to choose good examples.
        print(name, samples, columns, precise, *((pick > 0).sum() for pick in picks), rate, flush=True)
        known = np.arange(columns)
        if not precise:
            # The radar's own receiver repeats each fix until the next one.
            known = np.flatnonzero(np.append(True, np.diff(fixes["lat"]) != 0) | (known == columns - 1))
        every = np.arange(columns)
        return (
            name,
            every,
            np.array([np.interp(every, known, fixes[key][known]) for key in ("lat", "lon", "hgt")]),
        )
    except (OSError, KeyError, requests.RequestException) as error:
        print(f"{name} cannot be used: {type(error).__name__}", file=sys.stderr, flush=True)
        return None


def thin(column, track):
    """Keep one position for each SPACING, the ends, and both sides of gaps in the recording."""
    north, east = np.diff(track[0]) * 111e3, np.diff(track[1]) * 111e3 * np.cos(np.radians(track[0][1:]))
    step = np.append(0, np.hypot(north, east))
    keep = np.append(1, np.diff(np.cumsum(step) // SPACING)) > 0
    keep[:-1] |= step[1:] > SPACING
    keep[-1] = True
    return column[keep], track[:, keep]


def save(names, tracks):
    """Write differences between neighbors as whole numbers, because those compress best."""
    thinned = [thin(*track) for track in tracks]
    column = np.concatenate([column for column, _ in thinned])
    # In 0.000001 degrees and 0.1 m.
    fixes = np.rint(np.concatenate([track for _, track in thinned], axis=1) * [[1e6], [1e6], [10]])
    differences = np.diff(np.vstack((column, fixes)).astype(np.int32), axis=1, prepend=0)
    count = [len(column) for column, _ in thinned]
    np.savez_compressed(OUTPUT, id=names, count=count, differences=differences)
    print(f"{len(names)} recordings, {OUTPUT.stat().st_size / 1e6:.1f} MB", file=sys.stderr)


if __name__ == "__main__":
    with ThreadPoolExecutor(6) as pool:
        found = [result for result in pool.map(track, sorted(recordings())) if result]
    save([name for name, *_ in found], [track for _, *track in found])
