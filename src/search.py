"""Find SHARAD observations by place and date, in the index of NASA's archive."""

from datetime import datetime

import numpy as np
import pandas as pd
from numpy.typing import NDArray

from . import pds

MARS_RADIUS = 3389.5  # km, mean
COLUMNS = {
    2: "product",
    6: "start",
    8: "start_latitude",
    9: "stop_latitude",
    10: "start_longitude",
    11: "stop_longitude",
}


def observations() -> pd.DataFrame:
    """List all SHARAD observations in the archive.

    Has the ID, start time, and the first and last latitude and longitude in degrees. Downloads the index (15
    MB) the first time.
    """
    table = pd.read_csv(pds.sharad_index(), header=None, usecols=list(COLUMNS)).rename(columns=COLUMNS)
    table = table[table["product"].str.contains("_RGRAM")].reset_index(drop=True)
    table["start"] = pd.to_datetime(table["start"])
    table.insert(0, "id", table.pop("product").str[:10].str.lower())
    return table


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
    """Measure how far each track passes from a place, in km.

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
    return MARS_RADIUS * np.where(beside, to_path, to_ends)


def find(
    near: tuple[float, float] | None = None,
    within: float = 25,
    since: datetime | None = None,
    until: datetime | None = None,
) -> pd.DataFrame:
    """Find observations near a place, in a period, or both.

    Near is a latitude and an east longitude in degrees, and within is in km. Until is not part of the period.
    Sorted by distance if there is a place, or else by time.
    """
    table = observations()
    if since:
        table = table[table["start"] >= since]
    if until:
        table = table[table["start"] < until]
    if near:
        table = table.assign(distance=distances(table, *near))
        table = table[table["distance"] <= within].sort_values("distance", kind="stable")
    return table.reset_index(drop=True)
