"""Download the terrain of Mars, the Moon and Alaska.

Mars and the Moon come from NASA's Planetary Data System (PDS), as separate tiles that small .vrt files
join into one global map. Alaska comes from ArcticDEM, of which only the part around a track is downloaded.
"""

import math
import os
import threading
from collections.abc import Callable, Iterable
from functools import partial
from pathlib import Path

import pyproj
import rasterio
from rasterio.errors import RasterioError
from rasterio.windows import Window

from ..cache import DataError, cache_folder, fetch, is_cached, keep, write_atomically
from ..positions import Floats
from ..progress import Progress

PDS = "https://pds-geosciences.wustl.edu"
MOLA = f"{PDS}/mgs/mgs-m-mola-5-megdr-l3-v1/mgsl_300x/meg128"
LOLA = f"{PDS}/lro/lro-l-lola-3-rdr-v1/lrolol_1xxx/data/lola_gdr/cylindrical/img"
ARCTIC = (
    "/vsicurl/https://pgc-opendata-dems.s3.us-west-2.amazonaws.com/arcticdem/mosaics/v4.1/10m_dem_tiles.vrt"
)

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

STALLED = 30  # seconds without data after which a download from ArcticDEM fails
STRIP = 512  # rows of ArcticDEM to read at a time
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


def mola_along(track: Floats, reach: float, *, like_archive: bool = False) -> Path:
    """Download the Mars terrain along a track of Cartesian positions.

    Reach is how far to both sides the simulation looks, in meters. See mola() for like_archive.
    """
    to_degrees = pyproj.Transformer.from_crs(
        "+proj=geocent +R=3396000 +no_defs", "+proj=longlat +R=3396000 +no_defs", always_xy=True
    )
    longitude, latitude = to_degrees.transform(*track.T)[:2]
    return mola(zip(latitude, longitude, strict=True), reach, like_archive=like_archive)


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


def arctic(name: str, track: Floats, reach: float) -> Path:
    """Download the terrain around a track in the Arctic, as a map of its own.

    Heights are from ArcticDEM of the Polar Geospatial Center, in meters above the WGS 84 ellipsoid, with a
    pixel every 10 m.
    """
    kilometers = math.ceil(reach / 1000)  # in the name, because the same track can need more terrain later
    path = cache_folder() / "alaska" / f"{name}_{kilometers}km.tif"
    if is_cached(path):
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    x, y = pyproj.Transformer.from_crs(4978, 3413, always_xy=True).transform(*track.T)[:2]
    # The map is stretched by a few percent away from 70 degrees north.
    reach = kilometers * 1100
    part = path.with_name(f"{path.stem}_{os.getpid()}.part")
    edges = x.min() - reach, y.min() - reach, x.max() + reach, y.max() + reach
    try:
        _interruptible(partial(_copy_arctic, edges, part))
        keep(part, path)
    except RasterioError as error:
        raise DataError(
            "Cannot load the terrain of Alaska from ArcticDEM. Check the internet connection and try again."
        ) from error
    finally:
        part.unlink(missing_ok=True)
    return path


def _copy_arctic(edges: tuple[float, float, float, float], part: Path) -> None:
    """Copy the part of ArcticDEM between the left, bottom, right and top edges to a file."""
    options = {
        "AWS_NO_SIGN_REQUEST": "YES",
        "GDAL_DISABLE_READDIR_ON_OPEN": "EMPTY_DIR",
        "GDAL_HTTP_CONNECTTIMEOUT": "20",
        "GDAL_HTTP_LOW_SPEED_LIMIT": "1000",  # bytes per second
        "GDAL_HTTP_LOW_SPEED_TIME": str(STALLED),
        "GDAL_HTTP_MAX_RETRY": "2",
    }
    left_edge, bottom_edge, right_edge, top_edge = edges
    with rasterio.Env(**options), rasterio.open(ARCTIC) as source:
        top, left = source.index(left_edge, top_edge)
        bottom, right = source.index(right_edge, bottom_edge)
        size = {"width": right - left, "height": bottom - top}
        place = source.window_transform(Window(left, top, **size))
        profile = {"driver": "GTiff", "count": 1, "dtype": "float32", "compress": "deflate"}
        profile |= {"crs": source.crs, "transform": place, "nodata": source.nodata} | size
        with (
            rasterio.open(part, "w", **profile) as file,
            Progress("ArcticDEM", size["height"], "rows") as bar,
        ):
            for start in range(0, size["height"], STRIP):
                rows = min(STRIP, size["height"] - start)
                heights = source.read(1, window=Window(left, top + start, size["width"], rows))
                file.write(heights, 1, window=Window(0, start, size["width"], rows))
                bar.update(rows)


def _interruptible(work: Callable[[], None]) -> None:
    """Do some work that Ctrl-C can stop even while it waits for a server.

    GDAL does not let Python react to Ctrl-C while it waits. So it works in another thread, which ends with
    the program.
    """
    failures: list[Exception] = []

    def attempt() -> None:
        try:
            work()
        except Exception as error:
            failures.append(error)

    thread = threading.Thread(target=attempt, daemon=True)
    thread.start()
    while thread.is_alive():
        thread.join(0.2)
    if failures:
        raise failures[0]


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
