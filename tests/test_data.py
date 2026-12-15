"""Downloads and the cache, with a web server on this computer in place of the PDS."""

import functools
import http.server
import threading

import numpy as np
import pytest

from simc import data, navigation


@pytest.fixture
def cache(tmp_path, monkeypatch):
    monkeypatch.setenv("SIMC_CACHE", str(tmp_path / "cache"))
    return tmp_path / "cache"


@pytest.fixture
def server(tmp_path):
    folder = tmp_path / "server"
    folder.mkdir()
    requests = []

    class Handler(http.server.SimpleHTTPRequestHandler):
        def log_message(self, *_):
            requests.append(self.path)

    handler = functools.partial(Handler, directory=folder)
    with http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler) as httpd:
        threading.Thread(target=httpd.serve_forever, daemon=True).start()
        yield folder, f"http://127.0.0.1:{httpd.server_port}", requests
        httpd.shutdown()


def test_file_is_downloaded_once(cache, server):
    folder, url, requests = server
    (folder / "a.tab").write_text("data")
    for _ in range(2):
        assert data.fetch(f"{url}/a.tab", "sharad").read_text() == "data"
    assert len(requests) == 1
    assert list(data.cached_files()) == [cache / "sharad" / "a.tab"]


def test_missing_file_leaves_nothing_behind(cache, server):
    with pytest.raises(data.DataError, match="does not exist"):
        data.fetch(f"{server[1]}/b.tab", "sharad")
    assert list((cache / "sharad").iterdir()) == []


def test_unexpected_content_is_refused(cache, server):
    name = next(iter(data.CHECKSUMS))
    (server[0] / name).write_text("not MOLA")
    with pytest.raises(data.DataError, match="checksum"):
        data.fetch(f"{server[1]}/{name}", "mola")
    assert list((cache / "mola").iterdir()) == []


@pytest.mark.usefixtures("cache")
def test_damage_is_found(server):
    (server[0] / "a.tab").write_text("data")
    path = data.fetch(f"{server[1]}/a.tab", "sharad")
    assert data.damaged_files() == []
    path.write_text("dada")
    assert data.damaged_files() == [path]


def test_clear_keeps_other_files(cache, server):
    (server[0] / "a.tab").write_text("data")
    data.fetch(f"{server[1]}/a.tab", "sharad")
    (cache / "mine.txt").write_text("keep")
    data.clear()
    assert [path.name for path in cache.iterdir()] == ["mine.txt"]


def test_observation_id_holds_the_orbit():
    assert data.Observation("s_00168901").orbit == 1689
    assert data.Observation("e_08700").orbit == 8700


@pytest.mark.parametrize("name", ["s_168901", "S_00168901", "s_00168901/../x", "e_8700", ""])
def test_bad_observation_id_is_refused(name):
    with pytest.raises(data.DataError, match="is not an observation ID"):
        data.Observation(name)


@pytest.mark.parametrize(
    ("points", "expected"),
    [
        ([(62, 230)], {"88n180"}),
        ([(44.5, 230)], {"88n180", "44n180"}),
        ([(62, 180.2)], {"88n090", "88n180"}),
        ([(-10, 45)], {"00n000"}),
        ([(-60, -1)], {"44s000", "44s090", "44s180", "44s270"}),
        ([(87, 100)], {"88n000", "88n090"}),
        ([(10, 300), (10, 5)], {"44n000", "44n090", "44n180", "44n270"}),
    ],
)
def test_terrain_tiles_cover_the_track(points, expected):
    assert data.mola_tiles(points, reach=45000) == {f"megr{name}hb" for name in expected}


def test_marsis_record(tmp_path):
    """Two records with the layout of the PDS label: 215 bytes, with the position at byte 63."""
    position = np.array([[3700.0, 0, 0], [0, 0, 3700.0]])
    content = b"".join(bytes(63) + p.astype(">f8").tobytes() + bytes(128) for p in position)
    (tmp_path / "track.dat").write_bytes(content)
    result = navigation.read("GetNav_MARSIS", tmp_path / "track.dat", "")
    np.testing.assert_allclose(result.position, position * 1000)
    heights = 3.7e6 - np.array([3396190, 3376200])
    np.testing.assert_allclose(result.datum, 2 * heights / 299792458 - 256 / 1.4e6)
