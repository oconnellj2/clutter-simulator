"""The commands that use NASA's archive, with the files already in the cache."""

import hashlib
import shutil
import signal
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import rasterio
from affine import Affine

from simc import cache, cli, pipeline
from simc.archives import SHARAD, maps, sharad

ID = "s_00168901"


@pytest.fixture
def cached(mars, tmp_path, monkeypatch):
    """Fill the cache with the start of an observation, so that nothing has to be downloaded."""
    folder = tmp_path / "cache"
    monkeypatch.setenv("SIMC_CACHE", str(folder))
    (folder / "sharad").mkdir(parents=True)
    (folder / "simulations").mkdir()
    shutil.copy(mars.track, folder / "sharad")
    archive = np.load(mars.folder / "archive.npz")
    sides = archive["left"], archive["right"]
    np.stack((*sides, sides[0] + sides[1])).astype("<f4").tofile(folder / "simulations" / f"{ID}_sim.img")
    table = pd.DataFrame({key: archive[key] for key in archive if key not in ("left", "right")})
    table.to_csv(folder / "simulations" / f"{ID}_rtrn.csv", index=False)
    for path in list(folder.glob("*/*")):
        path.with_name(path.name + ".sha256").write_text(hashlib.sha256(path.read_bytes()).hexdigest())

    def terrain(_track, _reach, *, like_archive=False):
        path = tmp_path / f"terrain_{like_archive}.tif"
        shutil.copy(mars.terrain, path)
        if like_archive:
            with rasterio.open(path, "r+") as file:
                file.transform = file.transform @ Affine.translation(*maps.ARCHIVE_PLACEMENT)
        return path

    monkeypatch.setattr(sharad, "mola_along", terrain)
    monkeypatch.setattr(SHARAD, "radar_image", lambda _: np.full((3600, 80), 1e-5))
    return folder


@pytest.mark.usefixtures("cached")
def test_run_makes_a_folder_for_the_observation(tmp_path, capsys):
    assert cli.main(["run", ID, "-o", str(tmp_path / "out"), "-j", "1"]) == 0
    names = {path.name for path in (tmp_path / "out" / ID).iterdir()}
    assert {"combined.img", "combinedAdj.png", "echomap.png", "echomapColored.png"} <= names
    assert {"nadir.csv", "firstReturn.csv"} <= names
    assert "overlay.png" in names
    assert capsys.readouterr().out == f"Done. Look at {tmp_path / 'out' / ID / 'overlay.png'} first\n"


@pytest.mark.usefixtures("cached")
def test_run_works_without_the_radar_image(tmp_path, monkeypatch, caplog):
    def missing(_):
        raise cache.DataError("radar image does not exist")

    monkeypatch.setattr(SHARAD, "radar_image", missing)
    assert cli.main(["run", ID, "-o", str(tmp_path / "out"), "-j", "1"]) == 0
    assert "No overlay: radar image does not exist" in caplog.text
    assert not list((tmp_path / "out").rglob("*overlay*"))


def test_fetch_names_the_files(cached, capsys):
    assert cli.main(["fetch", ID]) == 0
    track, terrain = capsys.readouterr().out.split()
    assert track == str(cached / "sharad" / f"{ID}_geom.tab")
    assert terrain.endswith(".tif")


def test_validate_fails_if_the_archive_differs(cached, capsys):
    assert cli.main(["validate", ID, "-j", "1"]) == 0
    assert "PASS" in capsys.readouterr().out
    image = cached / "simulations" / f"{ID}_sim.img"
    (np.fromfile(image, "<f4") * 2).tofile(image)
    assert cli.main(["validate", ID, "-j", "1"]) == 1
    assert "FAIL" in capsys.readouterr().out


def test_cache_commands(cached, capsys):
    assert cli.main(["cache", "path"]) == 0
    assert capsys.readouterr().out.strip() == str(cached)
    assert cli.main(["cache", "list"]) == 0
    assert f"{ID}_geom.tab" in capsys.readouterr().out
    assert cli.main(["cache", "verify"]) == 0
    (cached / "sharad" / f"{ID}_geom.tab").write_text("damaged")
    assert cli.main(["cache", "verify"]) == 1
    assert cli.main(["cache", "clear"]) == 0
    assert list(cached.iterdir()) == []


@pytest.mark.parametrize("command", [["run", "s_1"], ["fetch", "mars"], ["validate", "e_99999"]])
def test_unusable_observation_is_an_error(command, capsys):
    assert cli.main(command) == 2
    assert capsys.readouterr().err.startswith("Error: ")


def test_unknown_observation_is_explained(monkeypatch, capsys):
    def missing(_):
        raise cache.MissingError("https://example.org/s_99999901_geom.tab does not exist")

    monkeypatch.setattr(SHARAD, "track", missing)
    assert cli.main(["run", "s_99999901"]) == 2
    error = capsys.readouterr().err
    assert "no observation s_99999901" in error
    assert "https" not in error


def test_ctrl_c_stops_without_a_traceback(monkeypatch, capsys):
    def interrupted(*_):
        raise KeyboardInterrupt

    before = signal.getsignal(signal.SIGINT)
    monkeypatch.setattr(SHARAD, "track", interrupted)
    try:
        assert cli.main(["run", ID]) == 130
    finally:
        signal.signal(signal.SIGINT, before)
    assert "Stopped." in capsys.readouterr().err


def test_missing_terrain_is_not_called_a_missing_observation(cached, monkeypatch, capsys):
    def missing(*_, **__):
        raise cache.MissingError("https://example.org/tile.img does not exist")

    assert cached
    monkeypatch.setattr(sharad, "mola_along", missing)
    assert cli.main(["run", ID]) == 2
    assert "tile.img does not exist" in capsys.readouterr().err


@pytest.mark.usefixtures("cached")
def test_results_of_an_earlier_run_are_replaced(tmp_path, capsys):
    folder = tmp_path / "out" / ID
    folder.mkdir(parents=True)
    mine = "notes.txt", "combined_annotated.png", "echomap_paper.png", "fcalc_notes.csv"
    for name in ("overlay.png", "out.h5", "fcalc_0.csv", *mine):
        (folder / name).write_text("old")
    assert cli.main(["run", ID, "-o", str(tmp_path / "out"), "-j", "1", "--no-overlay"]) == 0
    assert "combinedAdj.png first" in capsys.readouterr().out
    assert not (folder / "overlay.png").exists()
    assert not (folder / "out.h5").exists()
    assert not (folder / "fcalc_0.csv").exists()
    assert {(folder / name).read_text() for name in mine} == {"old"}


@pytest.mark.usefixtures("cached")
@pytest.mark.parametrize("failure", [KeyboardInterrupt, OSError("The disk is full")])
def test_earlier_results_survive_a_run_that_fails(tmp_path, monkeypatch, failure):
    folder = tmp_path / "out" / ID
    folder.mkdir(parents=True)
    (folder / "combined.img").write_text("old")

    def run(_settings, _track, _terrain, new, **_):
        (Path(new) / "combined.img").write_text("half")
        raise failure

    monkeypatch.setattr(pipeline, "run", run)
    before = signal.getsignal(signal.SIGINT)
    try:
        assert cli.main(["run", ID, "-o", str(tmp_path / "out")]) != 0
    finally:
        signal.signal(signal.SIGINT, before)
    assert (folder / "combined.img").read_text() == "old"
    assert [path.name for path in (tmp_path / "out").iterdir()] == [ID]


@pytest.mark.skipif(not shutil.which("make"), reason="needs make")
@pytest.mark.parametrize("place", ["nix olympica", "Olympus Mons"])
def test_place_names_never_start_other_make_targets(place):
    """Make sees each word as something to build."""
    folder = Path(__file__).parents[1]
    result = subprocess.run(
        ["make", "-n", "find", *place.split()], cwd=folder, capture_output=True, text=True, check=True
    )
    assert f"find '{place}'" in result.stdout
    assert "flake" not in result.stdout
    assert not result.stderr
