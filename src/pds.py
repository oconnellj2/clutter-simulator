"""Find tracks, radar images and terrain in public archives.

Files for Mars and the terrain come from the Geosciences Node of NASA's Planetary Data System (PDS), and the
lunar radar images from JAXA. Terrain arrives as separate tiles, and small .vrt files join them
into one global map.
"""

import math
import re
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pyproj
from numpy.typing import NDArray

from . import navigation
from .cache import DataError, cache_folder, fetch, write_atomically

PDS = "https://pds-geosciences.wustl.edu"
RADARGRAMS = f"{PDS}/mro/mro-m-sharad-5-radargram-v2/mrosh_2101/data"
SIMULATIONS = f"{PDS}/mro/urn-nasa-pds-mro_sharad_simulations/data"
MOLA = f"{PDS}/mgs/mgs-m-mola-5-megdr-l3-v1/mgsl_300x/meg128"
KAGUYA = "https://data.darts.isas.jaxa.jp/pub/pds3/sln-l-lrs-5-sndr-ss-high-v2.0"
LOLA = f"{PDS}/lro/lro-l-lola-3-rdr-v1/lrolol_1xxx/data/lola_gdr/cylindrical/img"

KAGUYA_DECIBELS = 115.3 / 255  # per gray level, from the labels

type Floats = NDArray[np.float64]

# SHA-256 of the MOLA radius tiles, recorded on 2026-12-15.
MOLA_CHECKSUMS = {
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


INSTRUMENTS = {
    "sharad": re.compile(r"s_\d{8}"),
    "marsis": re.compile(r"e_\d{5}"),
    "kaguya": re.compile(r"LRS_SWH_RV20_\d{14}"),
}


@dataclass(frozen=True)
class Observation:
    """A radar observation, named by its archive ID.

    A SHARAD ID such as s_00168901 is the orbit number (001689) and the number of the observation in that
    orbit (01). A MARSIS ID such as e_08700 is only the orbit number. A Kaguya ID such as
    LRS_SWH_RV20_20071220011059 ends in the start time.
    """

    id: str

    def __post_init__(self) -> None:
        if not any(pattern.fullmatch(self.id) for pattern in INSTRUMENTS.values()):
            raise DataError(
                f"{self.id!r} is not an observation ID like s_00168901 (SHARAD), e_08700 (MARSIS) or "
                "LRS_SWH_RV20_20071220011059 (Kaguya)"
            )

    @property
    def instrument(self) -> str:
        """The radar that made the observation.

        One of the keys of INSTRUMENTS.
        """
        return next(name for name, pattern in INSTRUMENTS.items() if pattern.fullmatch(self.id))

    @property
    def config(self) -> str:
        """The bundled instrument that fits the observation.

        See instruments.toml for its settings.
        """
        return {"sharad": "sharad_fpb"}.get(self.instrument, self.instrument)

    @property
    def _folder(self) -> str:
        """The archive folder of a SHARAD observation.

        Each folder holds the observations of 100 orbits.
        """
        return f"{self.id[:6]}xx"

    def track(self) -> Path:
        """Download the track of the observation.

        Raises DataError for MARSIS orbits after the last archive volume that simc knows.
        """
        if self.instrument == "sharad":
            return fetch(f"{RADARGRAMS}/geom/{self._folder}/{self.id}_geom.tab", "sharad")
        if self.instrument == "kaguya":
            base = f"{KAGUYA}/{self.id[13:21]}/data/{self.id}"
            fetch(f"{base}.lbl", "kaguya")
            return fetch(f"{base}.img", "kaguya")
        orbit = int(self.id[2:])
        for last, volume in MARSIS_VOLUMES:
            if orbit <= last:
                name = f"{self.id}_ss3_trk_cmp_m_g.dat"
                return fetch(f"{PDS}/mex/{volume}/data/edr{orbit // 10:04d}x/{name}", "marsis")
        raise DataError(f"The PDS volumes that simc knows end at orbit {MARSIS_VOLUMES[-1][0]}")

    def radar_image(self) -> Floats | None:
        """Download the real radar image, as power with one row for each sample.

        The power has no absolute unit. Returns None for MARSIS, because the archive has no ready images of
        it.
        """
        if self.instrument == "sharad":
            path = fetch(f"{RADARGRAMS}/rgram/{self._folder}/{self.id}_rgram.img", "sharad")
            return np.fromfile(path, "<f4").reshape(3600, -1).astype(np.float64)
        if self.instrument == "kaguya":
            path = self.track()
            columns = navigation.kaguya_columns(path)
            pixels = np.fromfile(path, "u1", offset=columns * navigation.KAGUYA_RECORD.itemsize)
            image: Floats = 10 ** ((255.0 - pixels.reshape(-1, columns)) * KAGUYA_DECIBELS / 10)
            return image
        return None

    def archived_simulation(self) -> tuple[Path, Path]:
        """Download NASA's clutter simulation of a SHARAD observation.

        Returns the image, and the table with the positions of the first and nadir echoes.
        """
        if self.instrument != "sharad":
            raise DataError("The PDS only has clutter simulations of SHARAD observations")
        base = f"{SIMULATIONS}/{self._folder}/{self.id}/{self.id}"
        return fetch(f"{base}_sim.img", "simulations"), fetch(f"{base}_rtrn.csv", "simulations")

    def terrain(
        self, reader: str, coordinate_system: str, reach: float, *, like_archive: bool = False
    ) -> Path:
        """Download the terrain along the track.

        Reach is how far to both sides the simulation looks, in meters. See mola() for like_archive.
        """
        if self.instrument == "kaguya":
            return lola()
        position = navigation.read(reader, self.track(), coordinate_system).xyz
        to_degrees = pyproj.Transformer.from_crs(
            "+proj=geocent +R=3396000 +no_defs", "+proj=longlat +R=3396000 +no_defs", always_xy=True
        )
        longitude, latitude = to_degrees.transform(*position.T)[:2]
        return mola(zip(latitude, longitude, strict=True), reach, like_archive=like_archive)


def sharad_index() -> Path:
    """Download the list of all SHARAD observations.

    It is a table without a header. The label in the same archive folder describes the columns.
    """
    return fetch(f"{RADARGRAMS.removesuffix('data')}index/index.tab", "sharad")


ROWS, COLUMNS = 5632, 11520  # pixels in a MOLA tile, 44 by 90 degrees
# How far the terrain of the PDS simulations lies east and south of the MOLA label, in pixels, measured from
# their nadir heights. The cause is unknown. Real SHARAD echoes of steep ground fit the label better, on 15 of
# 16 tracks, and the USGS mosaic agrees with it too. So this is only used to compare with those simulations.
ARCHIVE_PLACEMENT = (2, 0.5)
TILE_ROWS = ("88n", "44n", "00n", "44s")


def mola_tiles(points: Iterable[tuple[float, float]], reach: float) -> set[str]:
    """Name the MOLA tiles near some places.

    Points are latitudes and longitudes in degrees, and reach is in meters. The 16 tiles cover 44 by 90
    degrees each.
    """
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
    """Download the Mars terrain near some places, as a global map.

    Heights are from MOLA, in meters above a sphere of 3,396,000 m. Tiles that are far away are missing from
    the cache, and cannot be read. With like_archive, the map is moved to where NASA's simulations have it.
    """
    for tile in sorted(mola_tiles(points, reach)):
        fetch(f"{MOLA}/{tile}.lbl", "mola")
        fetch(f"{MOLA}/{tile}.img", "mola", sha256=MOLA_CHECKSUMS[f"{tile}.img"])
    tiles = "".join(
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
    size = 4 * COLUMNS, 4 * ROWS
    if like_archive:
        return _global_map("mola/mola_radius_like_archive.vrt", 3396000, size, tiles, ARCHIVE_PLACEMENT)
    return _global_map("mola/mola_radius.vrt", 3396000, size, tiles)


def lola() -> Path:
    """Download the terrain of the whole Moon.

    Heights are from LOLA, in meters above a sphere of 1,737,400 m, with 64 pixels per degree.
    """
    for suffix in ("lbl", "img"):
        fetch(f"{LOLA}/ldem_64.{suffix}", "lola")
    source = """
    <Scale>0.5</Scale>
    <SimpleSource>
      <SourceFilename relativeToVRT="1">ldem_64.lbl</SourceFilename>
      <SourceBand>1</SourceBand>
    </SimpleSource>"""
    return _global_map("lola/lola_height.vrt", 1737400, (23040, 11520), source)


def _global_map(
    name: str, radius: float, size: tuple[int, int], sources: str, placement: tuple[float, float] = (0, 0)
) -> Path:
    """Write a .vrt file that places tiles on a global map.

    The pixel size follows from the radius, because the labels of the tiles round it. At high latitudes that
    rounding moves the ground by half a kilometer. Placement moves the map east and south, in pixels.
    """
    columns, rows = size
    pixel = 2 * math.pi * radius / columns
    left, top = (placement[0] - columns // 2) * pixel, (rows // 2 - placement[1]) * pixel
    path = cache_folder() / name
    write_atomically(
        path,
        f"""<VRTDataset rasterXSize="{columns}" rasterYSize="{rows}">
  <SRS>+proj=eqc +lat_ts=0 +lat_0=0 +lon_0=180 +x_0=0 +y_0=0 +R={radius} +units=m +no_defs</SRS>
  <GeoTransform>{left!r}, {pixel!r}, 0, {top!r}, 0, {-pixel!r}</GeoTransform>
  <VRTRasterBand dataType="Int16" band="1">{sources}
  </VRTRasterBand>
</VRTDataset>
""",
    )
    return path
