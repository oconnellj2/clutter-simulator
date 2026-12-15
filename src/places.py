"""Look up places by name: features of Mars and the Moon, and glaciers of Alaska.

All names come from the USGS. Those of Mars and the Moon are official names of the International
Astronomical Union.
"""

import unicodedata
import zipfile
from dataclasses import dataclass
from xml.etree import ElementTree as ET

import pandas as pd

from .cache import DataError, fetch

NAMES = "https://asc-planetarynames-data.s3.us-west-2.amazonaws.com"
KML = "{http://www.opengis.net/kml/2.2}"
ALASKA = (
    "https://prd-tnm.s3.amazonaws.com/StagedProducts/GeographicNames/DomesticNames/DomesticNames_AK_Text.zip"
)
BODIES = ("mars", "moon", "earth")


@dataclass(frozen=True)
class Place:
    """A named feature, such as a mountain or a crater.

    Latitude and east longitude are of its center, in degrees.
    """

    name: str
    body: str
    latitude: float
    longitude: float
    diameter: float  # km, 0 if unknown
    plain_name: str = ""  # without special letters, if that differs


def _plain(name: str) -> str:
    """Reduce a name to small letters without accents, so that "sao vallis" finds São Vallis."""
    letters = unicodedata.normalize("NFKD", name)
    return "".join(letter for letter in letters if not unicodedata.combining(letter)).casefold().strip()


def _glaciers() -> list[Place]:
    """List the named glaciers of Alaska.

    The list has no sizes.
    """
    with (
        zipfile.ZipFile(fetch(ALASKA, "places")) as archive,
        archive.open("Text/DomesticNames_AK.txt") as file,
    ):
        table = pd.read_csv(file, sep="|", encoding="utf-8-sig")
    table = table[table["feature_class"] == "Glacier"]
    rows = zip(table["feature_name"], table["prim_lat_dec"], table["prim_long_dec"] % 360, strict=True)
    return [Place(name, "earth", latitude, longitude, 0) for name, latitude, longitude in rows]


def places(body: str) -> list[Place]:
    """List all named places on a body.

    Downloads the list the first time, 3 MB for Mars, 12 MB for the Moon and 1 MB for Alaska.
    """
    if body == "earth":
        return _glaciers()
    path = fetch(f"{NAMES}/{body.upper()}_nomenclature_center_pts.kmz", "places")
    with zipfile.ZipFile(path) as archive:
        kml = next(name for name in archive.namelist() if name.endswith(".kml"))
        tree = ET.fromstring(archive.read(kml))  # noqa: S314, the file comes from the USGS over HTTPS
    found = []
    for mark in tree.iter(f"{KML}Placemark"):
        data = {item.get("name"): item.text or "" for item in mark.iter(f"{KML}SimpleData")}
        latitude, longitude, diameter = (float(data[key]) for key in ("center_lat", "center_lon", "diameter"))
        name = mark.findtext(f"{KML}name", data["clean_name"])
        found.append(Place(name, body, latitude, longitude, diameter, data["clean_name"]))
    return found


def look_up(name: str, body: str | None = None) -> list[Place]:
    """Find the places with a name, on one body or on all of them.

    Raises DataError with similar names if there are none. A list that cannot be downloaded only matters if
    the name is not in the others.
    """
    everywhere: list[Place] = []
    failure = None
    for where in [body] if body else BODIES:
        try:
            everywhere += places(where)
        except DataError as error:
            failure = error
    wanted = _plain(name)
    found = [place for place in everywhere if wanted in (_plain(place.name), _plain(place.plain_name))]
    if not found and failure:
        raise failure
    if not found:
        similar = sorted(
            {place.name for place in everywhere if wanted in _plain(f"{place.name} {place.plain_name}")},
            key=len,
        )[:5]
        hint = f" Did you mean {', '.join(similar)}?" if similar else ""
        raise DataError(
            f"There is no place called {name!r} in the lists of {body or 'Mars, the Moon and Alaska'}.{hint}"
        )
    return found
