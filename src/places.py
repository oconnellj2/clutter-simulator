"""Look up places on Mars and the Moon by name.

The names are those of the International Astronomical Union, from the gazetteer of the USGS.
"""

import unicodedata
import zipfile
from dataclasses import dataclass
from xml.etree import ElementTree as ET

from .cache import DataError, fetch

NAMES = "https://asc-planetarynames-data.s3.us-west-2.amazonaws.com"
KML = "{http://www.opengis.net/kml/2.2}"
BODIES = ("mars", "moon")


@dataclass(frozen=True)
class Place:
    """A named feature, such as a mountain or a crater.

    Latitude and east longitude are of its center, in degrees.
    """

    name: str
    body: str
    latitude: float
    longitude: float
    diameter: float  # km


def _plain(name: str) -> str:
    """Reduce a name to small letters without accents, so that "sao vallis" finds São Vallis."""
    letters = unicodedata.normalize("NFKD", name)
    return "".join(letter for letter in letters if not unicodedata.combining(letter)).casefold().strip()


def places(body: str) -> list[Place]:
    """List all named places on a body.

    Downloads the list the first time, 3 MB for Mars and 12 MB for the Moon.
    """
    path = fetch(f"{NAMES}/{body.upper()}_nomenclature_center_pts.kmz", "places")
    with zipfile.ZipFile(path) as archive:
        kml = next(name for name in archive.namelist() if name.endswith(".kml"))
        tree = ET.fromstring(archive.read(kml))  # noqa: S314, the file comes from the USGS over HTTPS
    found = []
    for mark in tree.iter(f"{KML}Placemark"):
        data = {item.get("name"): item.text or "" for item in mark.iter(f"{KML}SimpleData")}
        numbers = (float(data[key]) for key in ("center_lat", "center_lon", "diameter"))
        found.append(Place(mark.findtext(f"{KML}name", data["clean_name"]), body, *numbers))
    return found


def look_up(name: str, body: str | None = None) -> list[Place]:
    """Find the places with a name, on one body or on all of them.

    Raises DataError with similar names if there are none.
    """
    everywhere = [place for where in ([body] if body else BODIES) for place in places(where)]
    wanted = _plain(name)
    found = [place for place in everywhere if _plain(place.name) == wanted]
    if not found:
        similar = sorted({place.name for place in everywhere if wanted in _plain(place.name)}, key=len)[:5]
        hint = f" Did you mean {', '.join(similar)}?" if similar else ""
        raise DataError(f"There is no place called {name!r} on {body or 'Mars or the Moon'}.{hint}")
    return found
