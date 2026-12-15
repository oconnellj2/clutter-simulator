"""Find observations by place and date, in the lists of the archives."""

from datetime import datetime

import numpy as np
import pandas as pd
from numpy.typing import NDArray

from .archives.archive import Archive
from .cache import DataError

RADII = {"mars": 3389.5, "moon": 1737.4, "earth": 6371.0}  # km, mean


def _vectors(latitude: pd.Series, longitude: pd.Series) -> NDArray[np.float64]:
    """Turn latitudes and longitudes in degrees into unit vectors.

    The result is (places, 3).
    """
    phi, theta = np.radians(latitude), np.radians(longitude)
    return np.column_stack((np.cos(phi) * np.cos(theta), np.cos(phi) * np.sin(theta), np.sin(phi)))


def _angle(a: NDArray[np.float64], b: NDArray[np.float64]) -> NDArray[np.float64]:
    """Measure the angle between unit vectors, in radians.

    Stays exact for vectors that are almost the same.
    """
    result: NDArray[np.float64] = np.arctan2(np.linalg.norm(np.cross(a, b), axis=1), (a * b).sum(axis=1))
    return result


def distances(table: pd.DataFrame, latitude: float, longitude: float) -> NDArray[np.float64]:
    """Measure how far each track passes from a place, as an angle in radians.

    Takes the shortest path between the ends of a track, because the index holds nothing in between.
    """
    place = _vectors(pd.Series([latitude]), pd.Series([longitude])).repeat(len(table), axis=0)
    first = _vectors(table["start_latitude"], table["start_longitude"])
    last = _vectors(table["stop_latitude"], table["stop_longitude"])
    normal = np.cross(first, last)
    length = np.linalg.norm(normal, axis=1, keepdims=True)
    normal = np.divide(normal, length, out=np.zeros_like(normal), where=length > 0)
    beside = (np.cross(normal, first) * place).sum(axis=1) > 0
    beside &= (np.cross(last, normal) * place).sum(axis=1) > 0
    to_path = np.abs(np.arcsin(np.clip((normal * place).sum(axis=1), -1, 1)))
    to_ends = np.minimum(_angle(place, first), _angle(place, last))
    return np.where(beside, to_path, to_ends)


def find(
    archive: Archive,
    near: tuple[float, float] | None = None,
    within: float = 25,
    since: datetime | None = None,
    until: datetime | None = None,
) -> pd.DataFrame:
    """Find observations of an archive near a place, in a period, or both.

    Near is a latitude and an east longitude in degrees, and within is in km. Until is not part of the period.
    Sorted by distance if there is a place, or else by time.
    """
    table = archive.observations()
    if table is None:
        raise DataError(f"There is no list of {archive.radar} observations to search")
    if since:
        table = table[table["start"] >= since]
    if until:
        table = table[table["start"] < until]
    if near:
        table = table.assign(distance=RADII[archive.body] * distances(table, *near))
        table = table[table["distance"] <= within].sort_values("distance", kind="stable")
    return table.reset_index(drop=True)
