"""Finding observations by place and date."""

import zipfile
from datetime import datetime

import numpy as np
import pandas as pd
import pytest

from simc import cli, places, search
from simc.archives import ARCHIVES, SHARAD, sharad
from simc.cache import DataError
from simc.places import Place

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
    monkeypatch.setattr(sharad, "fetch", lambda *_: path)


def test_each_observation_is_listed_once():
    assert list(SHARAD.observations()["id"]) == [name.lower() for name, *_ in TRACKS]


@pytest.mark.parametrize(
    ("latitude", "longitude", "degrees"),
    [(0, 0, 0), (0, 360, 0), (0, 2, 2), (0, 358, 2), (15, 0.5, 5), (-12, 359.5, 2)],
)
def test_distance_to_a_track(latitude, longitude, degrees):
    """The track runs from 10 north to 10 south, across longitude 0."""
    distance = search.distances(SHARAD.observations().iloc[[2]], latitude, longitude)
    assert distance[0] == pytest.approx(np.radians(degrees), abs=6e-4)


def test_place_and_period():
    assert list(search.find(SHARAD, near=[(18.6, 222.5)], within=50)["id"]) == ["s_00168902"]
    assert list(search.find(SHARAD, since=datetime(2007, 1, 1))["id"]) == ["s_01294501"]
    assert len(search.find(SHARAD, until=datetime(2007, 1, 1))) == 2
    assert search.find(SHARAD, near=[(18.6, 222.5)], since=datetime(2007, 1, 1)).empty
    both = search.find(SHARAD, near=[(0, 0.5), (18.6, 222.5)], within=50)
    assert set(both["id"]) == {"s_00168902", "s_01294501"}


def test_flights_are_found_where_they_turn():
    """A plane is often far from the line between the ends of its flight."""
    alaska = next(archive for archive in ARCHIVES if archive.body == "earth")
    parts = alaska.segments()
    name = parts["id"].value_counts().index[0]
    track = parts[parts["id"] == name]
    for _, part in track.iloc[:: len(track) // 7].iterrows():
        here = (part["start_latitude"], part["start_longitude"])
        assert name in set(search.find(alaska, near=[here], within=0.1)["id"])


def test_command(capsys):
    assert cli.main(["find", "--near", "0", "0"]) == 0
    assert capsys.readouterr().out.startswith("s_01294501  2009-05-01 10:00")
    assert cli.main(["find", "--since", "2007", "--until", "2009-05"]) == 1
    assert cli.main(["find", "--since", "2009-05-01"]) == 0
    assert cli.main(["find", "--near", "226", "18"]) == 2
    assert cli.main(["find", "--near", "18"]) == 2


def test_dates_come_from_the_index():
    assert pd.api.types.is_datetime64_any_dtype(SHARAD.observations()["start"])


KML = """<kml xmlns="http://www.opengis.net/kml/2.2"><Document>{}</Document></kml>"""
MARK = (
    "<Placemark><name>{}</name><ExtendedData><SchemaData>"
    '<SimpleData name="clean_name">{}</SimpleData><SimpleData name="diameter">{}</SimpleData>'
    '<SimpleData name="center_lon">{}</SimpleData><SimpleData name="center_lat">{}</SimpleData>'
    "</SchemaData></ExtendedData></Placemark>"
)


GLACIERS = """feature_name|feature_class|prim_lat_dec|prim_long_dec
Malaspina Glacier|Glacier|59.97|-140.52
Malaspina Lake|Lake|59.9|-140.3
"""


@pytest.fixture
def gazetteer(tmp_path, monkeypatch):
    """Two small files like those of the USGS."""
    marks = {
        "MARS": [
            ("São Vallis", "Sao Vallis", 80, 0, 0),
            ("Galle", "Galle", 10, 100, -50),
            ("Puławy", "Pulawy", 52, 283.4, -36.4),
        ],
        "MOON": [("Galle", "Galle", 21, 22.3, 55.9)],
    }

    def fetch(url, _folder):
        path = tmp_path / url.rsplit("/", 1)[1]
        if url == places.ALASKA:
            with zipfile.ZipFile(path, "w") as file:
                file.writestr("Text/DomesticNames_AK.txt", GLACIERS)
            return path
        body = path.name.split("_")[0]
        with zipfile.ZipFile(path, "w") as file:
            file.writestr("doc.kml", KML.format("".join(MARK.format(*mark) for mark in marks[body])))
        return path

    monkeypatch.setattr(places, "fetch", fetch)


@pytest.mark.usefixtures("gazetteer")
def test_names_work_without_accents_and_capitals():
    assert places.look_up("sao vallis") == [Place("São Vallis", "mars", 0, 0, 80, "Sao Vallis")]
    assert places.look_up("pulawy")[0].name == "Puławy"
    assert [place.body for place in places.look_up("Galle")] == ["mars", "moon"]
    assert [place.body for place in places.look_up("Galle", "moon")] == ["moon"]
    with pytest.raises(DataError, match="Did you mean São Vallis"):
        places.look_up("vallis")


@pytest.mark.usefixtures("gazetteer")
def test_glaciers_of_alaska(capsys):
    assert [place.name for place in places.places("earth")] == ["Malaspina Glacier"]
    assert cli.main(["find", "malaspina", "glacier"]) == 0
    assert "Next: make run IRARES1B_" in capsys.readouterr().err


@pytest.mark.usefixtures("gazetteer")
def test_command_takes_a_name(capsys):
    assert cli.main(["find", "Sao", "Vallis"]) == 0
    output = capsys.readouterr()
    assert output.out.startswith("s_01294501")
    assert "Next: make run s_01294501" in output.err
    assert cli.main(["find", "Galle"]) == 1
    assert "BODY=moon" in capsys.readouterr().err


def test_kaguya_list_is_complete():
    table = next(archive for archive in ARCHIVES if archive.radar == "Kaguya").observations()
    assert table["id"].is_unique
    assert table["start"].min() > pd.Timestamp("2007-10-01")
    assert table["start"].max() < pd.Timestamp("2009-07-01")
    assert table["start_latitude"].between(-90, 90).all()
    assert table["stop_longitude"].between(-180, 360).all()
    assert table.notna().all(axis=None)


@pytest.mark.usefixtures("gazetteer")
def test_places_that_share_a_name_are_all_searched(monkeypatch, capsys):
    twins = [
        Place("Twin Glacier", "earth", 60.0, 219.5, 0, ""),
        Place("Twin Glacier", "earth", 60.2, 220.7, 0, ""),
    ]
    monkeypatch.setattr(places, "look_up", lambda *_: twins)
    assert cli.main(["find", "Twin", "Glacier", "--limit", "1000"]) == 0
    output = capsys.readouterr()
    assert output.err.count("Twin Glacier on Earth") == 2
    found = {line.split()[0] for line in output.out.splitlines()}
    alaska = next(archive for archive in ARCHIVES if archive.body == "earth")
    for twin in twins:
        assert set(search.find(alaska, near=[(twin.latitude, twin.longitude)])["id"]) <= found


@pytest.mark.usefixtures("gazetteer")
def test_one_missing_list_does_not_stop_the_others(monkeypatch):
    working = places.fetch

    def fetch(url, folder):
        if url == places.ALASKA:
            raise DataError("Cannot download the glaciers")
        return working(url, folder)

    monkeypatch.setattr(places, "fetch", fetch)
    assert places.look_up("sao vallis")[0].body == "mars"
    with pytest.raises(DataError, match="Cannot download the glaciers"):
        places.look_up("malaspina glacier")
