"""Downloads and the cache, with a web server on this computer in place of the PDS."""

import functools
import hashlib
import http.server
import threading

import numpy as np
import pytest

from simc import cache as simc_cache
from simc.archives import archive_of, maps, marsis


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
    with pytest.raises(simc_cache.MissingError, match="does not exist"):
        simc_cache.fetch(f"{server[1]}/b.tab", "sharad")
    assert list((cache / "sharad").iterdir()) == []


@pytest.mark.usefixtures("cache")
def test_no_connection_is_explained_in_one_line(caplog):
    with pytest.raises(simc_cache.DataError, match=r"^Cannot reach 127\.0\.0\.1\. Check the internet"):
        simc_cache.fetch("http://127.0.0.1:9/a.tab", "sharad")
    assert not caplog.records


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


def test_observation_id_tells_the_archive():
    assert archive_of("s_00168901").radar == "SHARAD"
    assert archive_of("e_08700").radar == "MARSIS"
    assert archive_of("LRS_SWH_RV20_20071220011059").radar == "Kaguya"


@pytest.mark.parametrize("name", ["s_168901", "S_00168901", "s_00168901/../x", "e_8700", ""])
def test_bad_observation_id_is_refused(name):
    with pytest.raises(simc_cache.DataError, match="is not an observation ID"):
        archive_of(name)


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
    assert maps.mola_tiles(points, reach=45000) == {f"megr{name}hb" for name in expected}


def cached(folder, name, content):
    """Put a file in the cache as if it had been downloaded."""
    path = simc_cache.cache_folder() / folder / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(content)
    path.with_name(name + ".sha256").write_text(hashlib.sha256(content).hexdigest())


def test_sharad_radar_image(tmp_path, monkeypatch):
    monkeypatch.setenv("SIMC_CACHE", str(tmp_path))
    cached("sharad", "s_00168901_rgram.img", np.arange(7200, dtype="<f4").tobytes())
    image = archive_of("s_00168901").radar_image("s_00168901")
    assert image.shape == (3600, 2)
    assert list(image[1]) == [2, 3]


def test_kaguya_radar_image_is_power(tmp_path, monkeypatch):
    """Gray level 255 is the weakest echo, and 115.3 decibels below gray level 0."""
    monkeypatch.setenv("SIMC_CACHE", str(tmp_path))
    name = "LRS_SWH_RV20_20071220011059"
    cached("kaguya", f"{name}.lbl", b"  LINE_SAMPLES = 2\n")
    cached("kaguya", f"{name}.img", bytes(2 * 41) + bytes([0, 255, 255, 0]))
    image = archive_of(name).radar_image(name)
    np.testing.assert_allclose(10 * np.log10(image), [[115.3, 0], [0, 115.3]], atol=1e-9)


def test_marsis_with_one_frequency_has_no_radar_image(tmp_path, monkeypatch):
    """Without a second frequency nothing tells how late the ionosphere makes the echoes."""
    monkeypatch.setenv("SIMC_CACHE", str(tmp_path))
    records = np.zeros(3, marsis.IMAGE_RECORD)
    records["frequency"] = 4e6
    cached("marsis", "r_08700_ss3_trk_cmp_m.dat", records.tobytes())
    with pytest.raises(simc_cache.DataError, match="only one frequency"):
        archive_of("e_08700").radar_image("e_08700")
