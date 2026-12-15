"""Downloads and the cache, with a web server on this computer in place of the PDS."""

import functools
import http.server
import threading

import pytest

from simc import cache as simc_cache
from simc import pds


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
        assert simc_cache.fetch(f"{url}/a.tab", "sharad").read_text() == "data"
    assert len(requests) == 1
    assert list(simc_cache.cached_files()) == [cache / "sharad" / "a.tab"]


def test_missing_file_leaves_nothing_behind(cache, server):
    with pytest.raises(simc_cache.DataError, match="does not exist"):
        simc_cache.fetch(f"{server[1]}/b.tab", "sharad")
    assert list((cache / "sharad").iterdir()) == []


def test_unexpected_content_is_refused(cache, server):
    (server[0] / "a.img").write_text("not MOLA")
    with pytest.raises(simc_cache.DataError, match="checksum"):
        simc_cache.fetch(f"{server[1]}/a.img", "mola", sha256="0" * 64)
    assert list((cache / "mola").iterdir()) == []


@pytest.mark.usefixtures("cache")
def test_damage_is_found(server):
    (server[0] / "a.tab").write_text("data")
    path = simc_cache.fetch(f"{server[1]}/a.tab", "sharad")
    assert simc_cache.damaged_files() == []
    path.write_text("dada")
    assert simc_cache.damaged_files() == [path]


def test_clear_keeps_other_files(cache, server):
    (server[0] / "a.tab").write_text("data")
    simc_cache.fetch(f"{server[1]}/a.tab", "sharad")
    (cache / "mine.txt").write_text("keep")
    simc_cache.clear()
    assert [path.name for path in cache.iterdir()] == ["mine.txt"]


def test_observation_id_holds_the_orbit():
    assert pds.Observation("s_00168901").orbit == 1689
    assert pds.Observation("e_08700").orbit == 8700


@pytest.mark.parametrize("name", ["s_168901", "S_00168901", "s_00168901/../x", "e_8700", ""])
def test_bad_observation_id_is_refused(name):
    with pytest.raises(simc_cache.DataError, match="is not an observation ID"):
        pds.Observation(name)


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
    assert pds.mola_tiles(points, reach=45000) == {f"megr{name}hb" for name in expected}
