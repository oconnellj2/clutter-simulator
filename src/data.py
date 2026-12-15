"""Download public input data and keep it in a cache folder.

Files come from the Geosciences Node of NASA's Planetary Data System (PDS). A download
first goes to a temporary file, so an interrupted one never leaves a broken file behind.
"""

import hashlib
import math
import os
import re
import shutil
import tempfile
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from pathlib import Path

import platformdirs
import pyproj
import requests
from requests.adapters import HTTPAdapter
from tqdm import tqdm
from urllib3 import Retry

from . import navigation

PDS = "https://pds-geosciences.wustl.edu"
RADARGRAMS = f"{PDS}/mro/mro-m-sharad-5-radargram-v2/mrosh_2101/data"
SIMULATIONS = f"{PDS}/mro/urn-nasa-pds-mro_sharad_simulations/data"
MOLA = f"{PDS}/mgs/mgs-m-mola-5-megdr-l3-v1/mgsl_300x/meg128"
LOLA = f"{PDS}/lro/lro-l-lola-3-rdr-v1/lrolol_1xxx/data/lola_gdr/cylindrical/img"

# SHA-256 of the MOLA radius tiles, recorded on 2026-12-15.
CHECKSUMS = {
    "megr00n000hb.img": "d61a04104ab1c46d85746db92ab55f9b2c64b90ab5f1201fb3866c8fc94fd54b",
    "megr00n090hb.img": "4630167a89cdae983f71373c685cf34c998bfef3e62a0a7b04fae2fd72a74db0",
    "megr00n180hb.img": "026be59c98de736f533905db430fb44b0e227a0799267ed1c36892470ec7cc4f",
    "megr00n270hb.img": "4c5f8c3e13170bb2f62658ab038128d70ce124ce06f01cb070c39deb61be2461",
    "megr44n000hb.img": "b180ccf90aa8dd76f1fcadbcc53f8269250b488fab150160c7e3b0dc047ce3da",
    "megr44n090hb.img": "69ebfa850e8c1b96ae7840e7ec151e475fd8fbe9f319f0f2c16f4171d2d8626b",
    "megr44n180hb.img": "6f81a035fccd1757ef2ad294d02b16454ccf2d0e0c661e5424e4aa23d8713f4d",
    "megr44n270hb.img": "7d3d51bb2eaefc56dc27e8c80a950f6da88576130d4bda0cc4ccf4de1004c179",
    "megr44s000hb.img": "add00ca1cce2626f3f72898461e4ce4e65473b2e97fea9ea78627ed6c80b1ba4",
    "megr44s090hb.img": "5ed54633f4fb83014b88e7525e9b052266d11bfd5be6823e4dd66976638c688e",
    "megr44s180hb.img": "69c7e45690f9398598416667055494d88c9cbc43dd323a84b69c6c91de198c0c",
    "megr44s270hb.img": "bf990395530c2522c8bf69305ed4daad121e23818891c685c3afd0235fa839bc",
    "megr88n000hb.img": "51b1bb476ad96a3d0fb43f6dbc737f7a6ecece9838ddd0d89ee510511053b881",
    "megr88n090hb.img": "054b827ac8a8ebd5102fa546648f889b22027c2598c814b926866d2dfda7e418",
    "megr88n180hb.img": "034354dc1f546eaae7df23398366509d2c2602f7185e6371d68b8fcd8640d291",
    "megr88n270hb.img": "303aa0cd885d40bd3f8304bac33963113193c9130f7c2e69629a06e102d4088a",
}

# The last orbit in each MARSIS volume.
MARSIS_VOLUMES = (
    (2418, "mex-m-marsis-2-edr-v2/mexme_1001"),
    (4918, "mex-m-marsis-2-edr-ext1-v2/mexme_1002"),
    (6836, "mex-m-marsis-2-edr-ext2-v1/mexme_1003"),
    (11454, "mex-m-marsis-2-edr-ext3-v1/mexme_1004"),
    (13960, "mex-m-marsis-2-edr-ext4-v1/mexme_1005"),
    (16469, "mex-m-marsis-2-edr-ext5-v1/mexme_1006"),
    (18975, "mex-m-marsis-2-edr-ext6-v1/mexme_1007"),
    (20228, "mex-m-marsis-2-edr-ext7-v1/mexme_1008"),
)


class DataError(RuntimeError):
    """Input data is missing, damaged or cannot be downloaded."""


def cache_folder() -> Path:
    """The cache folder. The SIMC_CACHE environment variable overrides the default."""
    return Path(os.environ.get("SIMC_CACHE") or platformdirs.user_cache_dir("simc", appauthor=False))


def _sha256(path: Path) -> str:
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def _checksum_file(path: Path) -> Path:
    return path.with_name(path.name + ".sha256")


def fetch(url: str, folder: str, *, progress: bool = True) -> Path:
    """Return the cached copy of a file, after downloading it if needed."""
    name = url.rsplit("/", 1)[1]
    path = cache_folder() / folder / name
    if path.exists() and _checksum_file(path).exists():
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    with requests.Session() as session, tempfile.TemporaryDirectory(dir=path.parent) as temporary:
        retry = Retry(total=4, backoff_factor=1, status_forcelist=(429, 500, 502, 503, 504))
        session.mount("https://", HTTPAdapter(max_retries=retry))
        session.headers["User-Agent"] = "simc"
        part = Path(temporary) / name
        try:
            with session.get(url, stream=True, timeout=60) as reply:
                if reply.status_code == requests.codes.not_found:
                    raise DataError(f"{url} does not exist")
                reply.raise_for_status()
                size = int(reply.headers.get("Content-Length", 0))
                with (
                    part.open("wb") as file,
                    tqdm(
                        total=size, unit="B", unit_scale=True, desc=name, disable=None if progress else True
                    ) as bar,
                ):
                    for chunk in reply.iter_content(1 << 20):
                        file.write(chunk)
                        bar.update(len(chunk))
        except requests.RequestException as error:
            raise DataError(f"Cannot download {url}: {error}") from error
        if size and part.stat().st_size != size:
            raise DataError(f"The download of {url} is incomplete")
        digest = _sha256(part)
        if digest != CHECKSUMS.get(name, digest):
            raise DataError(f"{url} does not have the expected checksum")
        part.replace(path)
        _write(_checksum_file(path), digest)
    return path


def _write(path: Path, text: str) -> None:
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False) as file:
        file.write(text)
    Path(file.name).replace(path)


@dataclass(frozen=True)
class Observation:
    """A radar observation in the PDS, named by its archive ID.

    A SHARAD ID such as s_00168901 is the orbit number (001689) and the number of the
    observation in that orbit (01). A MARSIS ID such as e_08700 is only the orbit number.
    """

    id: str

    def __post_init__(self) -> None:
        if not re.fullmatch(r"s_\d{8}|e_\d{5}", self.id):
            raise DataError(
                f"{self.id!r} is not an observation ID like s_00168901 (SHARAD) or e_08700 (MARSIS)"
            )

    @property
    def is_sharad(self) -> bool:
        return self.id.startswith("s_")

    @property
    def orbit(self) -> int:
        return int(self.id[2:8] if self.is_sharad else self.id[2:])

    @property
    def config(self) -> str:
        """Name of the bundled config file."""
        return "sharad_fpb" if self.is_sharad else "marsis"

    @property
    def _folder(self) -> str:
        return f"{self.id[:6]}xx"

    def track(self) -> Path:
        if self.is_sharad:
            return fetch(f"{RADARGRAMS}/geom/{self._folder}/{self.id}_geom.tab", "sharad")
        for last, volume in MARSIS_VOLUMES:
            if self.orbit <= last:
                name = f"{self.id}_ss3_trk_cmp_m_g.dat"
                return fetch(f"{PDS}/mex/{volume}/data/edr{self.orbit // 10:04d}x/{name}", "marsis")
        raise DataError(f"The PDS volumes that simc knows end at orbit {MARSIS_VOLUMES[-1][0]}")

    def radargram(self) -> Path:
        """The real radar image of a SHARAD observation, 3600 lines of 32-bit floats."""
        return fetch(f"{RADARGRAMS}/rgram/{self._folder}/{self.id}_rgram.img", "sharad")

    def archived_simulation(self) -> tuple[Path, Path]:
        """The PDS clutter simulation of a SHARAD observation, and its table of echo locations."""
        if not self.is_sharad:
            raise DataError("The PDS only has clutter simulations of SHARAD observations")
        base = f"{SIMULATIONS}/{self._folder}/{self.id}/{self.id}"
        return fetch(f"{base}_sim.img", "simulations"), fetch(f"{base}_rtrn.csv", "simulations")

    def terrain(self, reader: str, navsys: str, reach: float, *, like_archive: bool = False) -> Path:
        """MOLA terrain that covers the track and the ground up to reach meters from it."""
        position = navigation.read(reader, self.track(), navsys).position
        to_degrees = pyproj.Transformer.from_crs(
            "+proj=geocent +R=3396000 +no_defs", "+proj=longlat +R=3396000 +no_defs", always_xy=True
        )
        longitude, latitude = to_degrees.transform(*position.T)[:2]
        return mola(zip(latitude, longitude, strict=True), reach, like_archive=like_archive)


ROWS, COLUMNS = 5632, 11520  # pixels in a MOLA tile, 44 by 90 degrees
# How far the terrain of the PDS simulations lies east and south of the MOLA label, in pixels.
# Measured from their nadir heights. The cause is unknown, and the USGS mosaic agrees with the label.
ARCHIVE_PLACEMENT = (2, 0.5)
TILE_ROWS = ("88n", "44n", "00n", "44s")


def mola_tiles(points: Iterable[tuple[float, float]], reach: float) -> set[str]:
    """Names of the MOLA tiles within reach meters of some latitudes and longitudes in degrees."""
    margin = math.degrees(reach / 3376200) + 0.1
    tiles = set()
    places = {(round(latitude, 1), round(longitude, 1)) for latitude, longitude in points}
    for latitude, longitude in places:
        rows = {min(3, max(0, int((88 - latitude + side * margin) // 44))) for side in (-1, 1)}
        widest = min(89.9, abs(latitude) + margin)
        spread = min(180, margin / math.cos(math.radians(widest)))
        first, last = math.floor((longitude - spread) / 90), math.floor((longitude + spread) / 90)
        columns = {column % 4 for column in range(first, last + 1)}
        # A track that crosses the edge of the map at longitude 0 needs the full width of the map.
        if {0, 3} <= columns:
            columns = {0, 1, 2, 3}
        tiles |= {f"megr{TILE_ROWS[row]}{90 * column:03d}hb" for row in rows for column in columns}
    used_columns = {name[7:10] for name in tiles}
    if {"000", "270"} <= used_columns:
        tiles |= {name[:7] + column + "hb" for name in tiles for column in ("000", "090", "180", "270")}
    return tiles


def mola(points: Iterable[tuple[float, float]], reach: float, *, like_archive: bool = False) -> Path:
    """Martian radius from MOLA, 128 pixels per degree, minus 3,396,000 m.

    Downloads the tiles around the points. The returned file refers to all 16 tiles. The option
    like_archive moves the terrain to where the PDS simulations have it.
    """
    for tile in sorted(mola_tiles(points, reach)):
        for suffix in ("lbl", "img"):
            fetch(f"{MOLA}/{tile}.{suffix}", "mola")
    # The labels round the pixel size to 463 m, which shifts high latitudes by half a kilometer.
    pixel = 2 * math.pi * 3396000 / 360 / 128
    east, south = ARCHIVE_PLACEMENT if like_archive else (0, 0)
    left, top = (east - 2 * COLUMNS) * pixel, (2 * ROWS - south) * pixel
    sources = "".join(
        f'''
    <SimpleSource>
      <SourceFilename relativeToVRT="1">megr{row}{90 * j:03d}hb.lbl</SourceFilename>
      <SourceBand>1</SourceBand>
      <SourceProperties RasterXSize="{COLUMNS}" RasterYSize="{ROWS}" DataType="Int16"/>
      <SrcRect xOff="0" yOff="0" xSize="{COLUMNS}" ySize="{ROWS}"/>
      <DstRect xOff="{j * COLUMNS}" yOff="{i * ROWS}" xSize="{COLUMNS}" ySize="{ROWS}"/>
    </SimpleSource>'''
        for i, row in enumerate(TILE_ROWS)
        for j in range(4)
    )
    path = cache_folder() / "mola" / f"mola_radius_128ppd{'_like_archive' if like_archive else ''}.vrt"
    _write(
        path,
        f'''<VRTDataset rasterXSize="{4 * COLUMNS}" rasterYSize="{4 * ROWS}">
  <SRS>+proj=eqc +lat_ts=0 +lat_0=0 +lon_0=180 +x_0=0 +y_0=0 +R=3396000 +units=m +no_defs</SRS>
  <GeoTransform>{left!r}, {pixel!r}, 0, {top!r}, 0, {-pixel!r}</GeoTransform>
  <VRTRasterBand dataType="Int16" band="1">{sources}
  </VRTRasterBand>
</VRTDataset>
''',
    )
    return path


def lola() -> Path:
    """Lunar heights from LOLA, 64 pixels per degree, in meters above a 1,737,400 m sphere."""
    fetch(f"{LOLA}/ldem_64.lbl", "lola")
    fetch(f"{LOLA}/ldem_64.img", "lola")
    pixel = 2 * math.pi * 1737400 / 360 / 64
    path = cache_folder() / "lola" / "lola_64ppd.vrt"
    _write(
        path,
        f"""<VRTDataset rasterXSize="23040" rasterYSize="11520">
  <SRS>+proj=eqc +lat_ts=0 +lat_0=0 +lon_0=180 +x_0=0 +y_0=0 +R=1737400 +units=m +no_defs</SRS>
  <GeoTransform>{-11520 * pixel!r}, {pixel!r}, 0, {5760 * pixel!r}, 0, {-pixel!r}</GeoTransform>
  <VRTRasterBand dataType="Int16" band="1">
    <Scale>0.5</Scale>
    <SimpleSource>
      <SourceFilename relativeToVRT="1">ldem_64.lbl</SourceFilename>
      <SourceBand>1</SourceBand>
    </SimpleSource>
  </VRTRasterBand>
</VRTDataset>
""",
    )
    return path


def cached_files() -> Iterator[Path]:
    folder = cache_folder()
    yield from sorted(path.with_suffix("") for path in folder.glob("*/*.sha256"))


def damaged_files() -> list[Path]:
    """Cached files that no longer match the checksum from their download."""
    return [
        path
        for path in cached_files()
        if not path.exists() or _sha256(path) != _checksum_file(path).read_text().strip()
    ]


def clear() -> None:
    """Delete the folders that simc made in the cache folder."""
    for name in ("sharad", "marsis", "simulations", "mola", "lola"):
        shutil.rmtree(cache_folder() / name, ignore_errors=True)
