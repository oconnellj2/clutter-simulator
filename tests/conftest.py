from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pytest

from simc import config, pipeline

DATA = Path(__file__).parent / "data"
TRACKS = {
    "mars": "s_00168901_geom.tab",
    "moon": "track.csv",
    "earth": "track.h5",
    "drone": "track.csv",
}


@dataclass(frozen=True)
class Case:
    """A recorded simulation: its inputs and what the original simc made of them."""

    name: str

    @property
    def folder(self):
        return DATA / self.name

    @property
    def track(self):
        return self.folder / TRACKS[self.name]

    @property
    def terrain(self):
        return DATA / ("earth" if self.name == "drone" else self.name) / "dem.tif"

    @property
    def settings(self):
        return config.load(self.folder / "config.ini")

    @property
    def original(self):
        return np.load(self.folder / "upstream.npz")

    def run(self, folder, jobs=1, settings=None):
        pipeline.run(settings or self.settings, self.track, self.terrain, folder, jobs=jobs)
        return lambda name: folder / f"{self.track.stem}_{name}"


@pytest.fixture(params=TRACKS)
def case(request):
    return Case(request.param)


@pytest.fixture
def mars():
    return Case("mars")


@pytest.fixture
def moon():
    return Case("moon")
