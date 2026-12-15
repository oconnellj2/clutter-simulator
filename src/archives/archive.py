"""What every archive of radar observations can do."""

import re
from abc import ABC, abstractmethod
from pathlib import Path

import pandas as pd

from ..positions import Floats


class Archive(ABC):
    """The public observations of one radar.

    To support another radar, write a subclass in a file of its own and add it to ARCHIVES.
    """

    radar: str
    body: str  # a key of config.BODIES
    instrument: str  # the settings in instruments.toml
    example: str  # an observation ID
    pattern: re.Pattern[str]  # of the observation IDs

    @abstractmethod
    def track(self, observation: str) -> Path:
        """Download the track of an observation.

        Raises MissingError if the archive does not have it.
        """

    @abstractmethod
    def terrain(self, observation: str, reach: float) -> Path:
        """Download the terrain along the track of an observation.

        Reach is how far to both sides the simulation looks, in meters.
        """

    def radar_image(self, observation: str) -> Floats | None:  # noqa: ARG002
        """Download the real radar image, as power with one row for each sample.

        The power has no absolute unit. Returns None if the archive has no ready images.
        """
        return None

    def segments(self) -> pd.DataFrame:
        """List the straight parts of all tracks, in a table like that of observations().

        That is one part for each observation, if the archive only tells where they start and stop.
        """
        table = self.observations()
        return pd.DataFrame() if table is None else table

    def observations(self) -> pd.DataFrame | None:
        """List all observations in the archive, or return None if there is no list.

        Has the ID, start time, and the first and last latitude and longitude in degrees.
        """
        return None
