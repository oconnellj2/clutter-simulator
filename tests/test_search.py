"""Finding observations by place and date."""

from datetime import datetime

import numpy as np
import pandas as pd
import pytest

from simc import cli, pds, search

ROW = (
    '"MROSH_2101","DATA/{kind}/S_0016XX/{id}_{kind}.LBL","{id}_{kind}","1.0",2021-05-19T16:15:43,001689,'
    "{time},{time},{a},{b},{c},{d}\n"
)
TRACKS = [
    ("S_00168901", "2006-12-06T02:08:22.929", 64.2, 59.9, 230.7, 229.4),
    ("S_00168902", "2006-12-06T02:18:01.928", 33.7, 16.9, 224.5, 222.3),
    ("S_01294501", "2009-05-01T10:00:00.000", 10.0, -10.0, 0.5, 359.5),
]


@pytest.fixture(autouse=True)
def index(tmp_path, monkeypatch):
    path = tmp_path / "index.tab"
    path.write_text(
        "".join(
            ROW.format(kind=kind, id=name, time=time, a=a, b=b, c=c, d=d)
            for name, time, a, b, c, d in TRACKS
            for kind in ("RGRAM", "GEOM")
        )
    )
    monkeypatch.setattr(pds, "sharad_index", lambda: path)


def test_each_observation_is_listed_once():
    assert list(search.observations()["id"]) == [name.lower() for name, *_ in TRACKS]


@pytest.mark.parametrize(
    ("latitude", "longitude", "degrees"),
    [(0, 0, 0), (0, 360, 0), (0, 2, 2), (0, 358, 2), (15, 0.5, 5), (-12, 359.5, 2)],
)
def test_distance_to_a_track(latitude, longitude, degrees):
    """The track runs from 10 north to 10 south, across longitude 0."""
    distance = search.distances(search.observations().iloc[[2]], latitude, longitude)
    assert distance[0] == pytest.approx(np.radians(degrees) * search.MARS_RADIUS, abs=2)


def test_place_and_period():
    assert list(search.find(near=(18.6, 222.5), within=50)["id"]) == ["s_00168902"]
    assert list(search.find(since=datetime(2007, 1, 1))["id"]) == ["s_01294501"]
    assert len(search.find(until=datetime(2007, 1, 1))) == 2
    assert search.find(near=(18.6, 222.5), since=datetime(2007, 1, 1)).empty


def test_command(capsys):
    assert cli.main(["find", "--near", "0", "0"]) == 0
    assert capsys.readouterr().out.startswith("s_01294501  2009-05-01 10:00")
    assert cli.main(["find", "--since", "2007", "--until", "2009-05"]) == 1
    assert cli.main(["find", "--since", "2009-05-01"]) == 0
    assert cli.main(["find", "--near", "226", "18"]) == 2


def test_dates_come_from_the_index():
    assert pd.api.types.is_datetime64_any_dtype(search.observations()["start"])
