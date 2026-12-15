"""Download files and keep them in a cache folder.

A download goes to a temporary file first, so an interrupted one never leaves a broken file behind. Each
file gets a .sha256 file next to it, to find damage later.
"""

import hashlib
import logging
import os
import shutil
import tempfile
from collections.abc import Iterator
from pathlib import Path
from urllib.parse import urlsplit

import platformdirs
import requests
from requests.adapters import HTTPAdapter
from urllib3 import Retry

from .progress import Progress

FOLDERS = ("sharad", "marsis", "kaguya", "alaska", "simulations", "mola", "lola", "places")

# Its warnings about each new attempt would only bury the message at the end.
logging.getLogger("urllib3").setLevel(logging.ERROR)


class DataError(RuntimeError):
    """Input data is missing, damaged or cannot be downloaded.

    The message names the file or observation.
    """


class MissingError(DataError):
    """The archive answered, but does not have the file."""


def cache_folder() -> Path:
    """Return the folder that holds all downloads.

    The SIMC_CACHE environment variable overrides the default of the operating system.
    """
    return Path(os.environ.get("SIMC_CACHE") or platformdirs.user_cache_dir("simc", appauthor=False))


def _sha256(path: Path) -> str:
    """Compute the checksum of a file.

    Reads the file in pieces, because terrain files are hundreds of megabytes.
    """
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def _checksum_file(path: Path) -> Path:
    """Return where the checksum of a cached file is stored.

    A cached file without one is treated as incomplete and downloaded again.
    """
    return path.with_name(path.name + ".sha256")


def fetch(url: str, folder: str, *, sha256: str | None = None) -> Path:
    """Return the path of a file in the cache, and download it first if needed.

    Failed requests are tried again a few times. If sha256 is given, the download has to match it. Raises
    MissingError if the file does not exist, and DataError if it cannot be reached or arrives damaged.
    """
    name = url.rsplit("/", 1)[1]
    path = cache_folder() / folder / name
    if is_cached(path):
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    with requests.Session() as session, tempfile.TemporaryDirectory(dir=path.parent) as temporary:
        retry = Retry(total=4, connect=2, backoff_factor=1, status_forcelist=(429, 500, 502, 503, 504))
        session.mount("https://", HTTPAdapter(max_retries=retry))
        session.headers["User-Agent"] = "simc"
        part = Path(temporary) / name
        try:
            with session.get(url, stream=True, timeout=60) as reply:
                if reply.status_code == requests.codes.not_found:
                    raise MissingError(f"{url} does not exist")
                reply.raise_for_status()
                size = int(reply.headers.get("Content-Length", 0))
                with (
                    part.open("wb") as file,
                    Progress(name, size, "B") as bar,
                ):
                    for chunk in reply.iter_content(1 << 20):
                        file.write(chunk)
                        bar.update(len(chunk))
        except (requests.ConnectionError, requests.Timeout) as error:
            raise DataError(
                f"Cannot reach {urlsplit(url).hostname}. Check the internet connection and try again. "
                "Finished downloads are kept."
            ) from error
        except requests.RequestException as error:
            raise DataError(
                f"{urlsplit(url).hostname} did not send {name}. Try again later. ({error})"
            ) from error
        if size and part.stat().st_size != size:
            raise DataError(f"The download of {url} is incomplete")
        if sha256 and _sha256(part) != sha256:
            raise DataError(f"{url} does not have the expected checksum")
        keep(part, path)
    return path


def is_cached(path: Path) -> bool:
    """Whether a file is in the cache and complete."""
    return path.exists() and _checksum_file(path).exists()


def keep(part: Path, path: Path) -> None:
    """Move a finished file to its place in the cache, and note its checksum."""
    digest = _sha256(part)
    part.replace(path)
    write_atomically(_checksum_file(path), digest)


def write_atomically(path: Path, text: str) -> None:
    """Write a text file so that other processes see all of it or nothing.

    Several simulations can share a cache, and may write the same file at once.
    """
    with tempfile.NamedTemporaryFile("w", encoding="utf-8", dir=path.parent, delete=False) as file:
        file.write(text)
    Path(file.name).replace(path)


def cached_files() -> Iterator[Path]:
    """List the downloaded files.

    Files that simc generates from them, such as terrain mosaics, are left out.
    """
    folder = cache_folder()
    yield from sorted(path.with_suffix("") for path in folder.glob("*/*.sha256"))


def damaged_files() -> list[Path]:
    """List the cached files that changed or disappeared since their download.

    Compares each file with the checksum from when it arrived.
    """
    return [
        path
        for path in cached_files()
        if not path.exists() or _sha256(path) != _checksum_file(path).read_text(encoding="utf-8").strip()
    ]


def clear() -> None:
    """Delete everything that simc has downloaded.

    Only removes the folders that simc makes, in case SIMC_CACHE holds other files.
    """
    for name in FOLDERS:
        shutil.rmtree(cache_folder() / name, ignore_errors=True)
