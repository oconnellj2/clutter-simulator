"""The result of a simulation, in memory.

Images have one column for each column of the radar image. Positions that repeat in the track are simulated
once, and become repeated columns again here.
"""

from dataclasses import dataclass

import numpy as np
import pandas as pd
import pyproj

from .config import BODIES, Config
from .positions import Floats
from .products import EchoMapGrid, Products
from .simulator import Track


def to_lonlat(config: Config, points: Floats) -> Floats:
    """Convert Cartesian points to longitude, latitude and height.

    Uses the ellipsoid of the body in degrees and meters. Missing points stay NaN.
    """
    body = BODIES[config.radar.body]
    ellipsoid = f"+a={body.a} +b={body.b} +no_defs"
    transformer = pyproj.Transformer.from_crs(
        f"+proj=geocent {ellipsoid}", f"+proj=longlat {ellipsoid}", always_xy=True
    )
    return np.where(np.isnan(points[0]), np.nan, np.stack(transformer.transform(*points)))


@dataclass(frozen=True)
class Result:
    """A simulated track.

    Nothing here depends on files, so other programs can use it as it is.
    """

    config: Config
    track: Track
    products: Products
    ground: EchoMapGrid | None  # where the georeferenced map lies, if the settings ask for one
    late: int  # echoes outside of the recorded time

    @property
    def combined(self) -> Floats:
        """The radar image of both sides together, as relative power."""
        return self.products.combined[:, self.track.column]

    @property
    def position(self) -> Floats:
        """Where the radar was for each column, as (columns, 3)."""
        return self.track.position[self.track.column]

    @property
    def first(self) -> Floats:
        """The ground of the first echo in each column, as (3, columns). NaN if there is none."""
        return self.products.first[:, self.track.column]

    @property
    def nadir(self) -> Floats:
        """The ground straight below in each column, as (3, columns). NaN without terrain data."""
        return self.products.nadir[:, self.track.column]

    def samples(self, points: Floats) -> Floats:
        """Find the image row of an echo from each Cartesian point.

        Points are (3, columns), with one for each column. Missing points give NaN.
        """
        distance = np.linalg.norm(points.T - self.position, axis=1)
        radar = self.config.radar
        datum = self.track.datum[self.track.column]
        return np.floor((2 * distance / radar.speed_of_light - datum) / radar.sample_time)

    def locations(self, points: Floats) -> pd.DataFrame:
        """List the latitude, longitude, height and image row of one point for each column.

        The heights are called elev_IAU2000 for every body, as in simc 1.
        """
        lon, lat, height = to_lonlat(self.config, points)
        return pd.DataFrame({"lat": lat, "lon": lon, "elev_IAU2000": height, "sample": self.samples(points)})
