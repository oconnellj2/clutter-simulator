"""Recordings over Alaska, with the list of tracks that is part of simc."""

import signal
import socket
import subprocess
import sys
import time

import numpy as np
import pytest
import rasterio
from PIL import Image
from rasterio.transform import from_origin

from simc import cache, cli, navigation
from simc.archives import alaska, archive_of, maps

ID = "IRARES1B_20160525-210510"
ALASKA = archive_of(ID)


@pytest.fixture(autouse=True)
def folder(tmp_path, monkeypatch):
    monkeypatch.setenv("SIMC_CACHE", str(tmp_path))
    return tmp_path


def test_list_covers_alaska():
    table = ALASKA.observations()
    assert len(table) > 1000
    assert table["id"].is_unique
    assert table["start"].dt.year.between(2015, 2021).all()
    for end in ("start", "stop"):
        assert table[f"{end}_latitude"].between(55, 65).all()
        assert table[f"{end}_longitude"].between(200, 235).all()


def test_every_track_moves_like_a_plane():
    """Some columns of the recordings have the position of another moment, far from the flight."""
    for name, (column, (latitude, longitude, height)) in alaska._tracks().items():
        north, east = np.diff(latitude) * 111e3, np.diff(longitude) * 111e3 * np.cos(np.radians(60))
        step = np.hypot(north, east)
        # The longest pause of a recording, without which the plane moves by less than 40 m per column.
        assert step.max() < 2500, name
        assert np.median(step / np.diff(column)) < 40, name
        assert ((height > 0) & (height < 7000)).all(), name


def test_unknown_recording_is_missing():
    with pytest.raises(cache.MissingError):
        ALASKA.track("IRARES1B_20160525-000000")


def test_preview_becomes_power_for_each_column(folder, monkeypatch):
    preview = np.zeros((1000, 900), np.uint8)
    preview[10, 20] = 100
    Image.fromarray(preview).save(folder / "preview.png")
    monkeypatch.setattr("simc.archives.alaska.fetch", lambda *_: folder / "preview.png")
    decibels = 10 * np.log10(ALASKA.radar_image(ID))
    columns = len(ALASKA.track(ID).read_text().splitlines()) - 1
    assert decibels.shape == (2000, columns)
    np.testing.assert_allclose(decibels[20:22, 20], 12.6)
    assert np.count_nonzero(decibels) == 2


def test_terrain_is_cut_out_around_the_track(folder, monkeypatch):
    track = navigation.read("GetNav_DJI", ALASKA.track(ID), "+proj=longlat +datum=WGS84").xyz
    x, y = maps.pyproj.Transformer.from_crs(4978, 3413, always_xy=True).transform(*track.T)[:2]
    place = from_origin(x.min() - 60000, y.max() + 60000, 100, 100)
    heights = np.full((1500, 1500), 500, np.float32)
    profile = {"driver": "GTiff", "count": 1, "dtype": "float32", "crs": "EPSG:3413", "transform": place}
    with rasterio.open(folder / "arctic.tif", "w", width=1500, height=1500, nodata=-9999, **profile) as file:
        file.write(heights, 1)
    monkeypatch.setattr(maps, "ARCTIC", str(folder / "arctic.tif"))
    path = ALASKA.terrain(ID, 4000)
    with rasterio.open(path) as file:
        assert (file.read(1) == 500).all()
        assert file.bounds.left == pytest.approx(x.min() - 4400, abs=100)
        assert file.bounds.top == pytest.approx(y.max() + 4400, abs=100)
    assert list(cache.cached_files()) == [path]


def test_more_terrain_is_loaded_for_a_wider_grid(monkeypatch):
    copied = []

    def copy(edges, part):
        copied.append(edges)
        part.write_bytes(b"terrain")

    monkeypatch.setattr(maps, "_copy_arctic", copy)
    narrow, wide = ALASKA.terrain(ID, 4000), ALASKA.terrain(ID, 9000)
    assert narrow != wide
    assert copied[1][0] < copied[0][0] - 5000
    assert ALASKA.terrain(ID, 4000) == narrow
    assert len(copied) == 2


@pytest.fixture
def silent_server():
    """Accept connections and never answer."""
    with socket.create_server(("127.0.0.1", 0)) as server:
        yield f"/vsicurl/http://127.0.0.1:{server.getsockname()[1]}/dem.vrt"


def test_silent_server_is_given_up(silent_server, monkeypatch):
    monkeypatch.setattr(maps, "ARCTIC", silent_server)
    monkeypatch.setattr(maps, "STALLED", 1)
    start = time.monotonic()
    with pytest.raises(cache.DataError, match="Check the internet connection"):
        ALASKA.terrain(ID, 4000)
    assert time.monotonic() - start < 60


def test_ctrl_c_works_while_waiting_for_a_server(silent_server):
    code = "import sys; from simc import cli; from simc.archives import maps; maps.ARCTIC = sys.argv[1]; "
    code += "cli.main(['fetch', sys.argv[2]])"
    process = subprocess.Popen(
        [sys.executable, "-c", code, silent_server, ID], stderr=subprocess.PIPE, text=True
    )
    time.sleep(4)
    process.send_signal(signal.SIGINT)
    try:
        assert "Stopped." in process.communicate(timeout=10)[1]
    finally:
        process.kill()


def test_terrain_without_a_connection_is_explained(monkeypatch):
    monkeypatch.setattr(maps, "ARCTIC", "/vsicurl/http://127.0.0.1:9/dem.vrt")
    with pytest.raises(cache.DataError, match="Check the internet connection"):
        ALASKA.terrain(ID, 4000)


@pytest.mark.network
def test_simulated_surface_is_where_the_lidar_saw_it(tmp_path):
    """The recording itself has the surface in these rows, from the lidar on the same plane."""
    assert cli.main(["run", ID, "-o", str(tmp_path)]) == 0
    rows = np.loadtxt(tmp_path / ID / "nadir.csv", delimiter=",", skiprows=1)[:, 3]
    np.testing.assert_allclose(rows[[0, 450, 899]], [286.4, 374.1, 349.0], atol=8)
    assert (tmp_path / ID / "overlay.png").exists()
