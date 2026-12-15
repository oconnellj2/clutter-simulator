"""The commands that use NASA's archive, with the files already in the cache."""

import hashlib
import shutil

import numpy as np
import pandas as pd
import pytest
import rasterio
from affine import Affine

from simc import cache, cli, pds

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

    def terrain(_points, _reach, *, like_archive=False):
        path = tmp_path / f"terrain_{like_archive}.tif"
        shutil.copy(mars.terrain, path)
        if like_archive:
            with rasterio.open(path, "r+") as file:
                file.transform = file.transform @ Affine.translation(*pds.ARCHIVE_PLACEMENT)
        return path

    monkeypatch.setattr(pds, "mola", terrain)
    monkeypatch.setattr(pds.Observation, "radar_image", lambda _: np.full((3600, 80), 1e-5))
    return folder


@pytest.mark.usefixtures("cached")
def test_run_writes_the_outputs_of_the_instrument(tmp_path):
    assert cli.main(["run", ID, "-o", str(tmp_path / "out"), "-j", "1"]) == 0
    names = {path.name.removeprefix(f"{ID}_geom_") for path in (tmp_path / "out").iterdir()}
    assert {"combined.img", "combinedAdj.png", "echomap.tif", "nadir.csv", "firstReturn.csv"} <= names
    assert "overlay.png" in names


@pytest.mark.usefixtures("cached")
def test_run_works_without_the_radar_image(tmp_path, monkeypatch, caplog):
    def missing(_):
        raise cache.DataError("radar image does not exist")

    monkeypatch.setattr(pds.Observation, "radar_image", missing)
    assert cli.main(["run", ID, "-o", str(tmp_path / "out"), "-j", "1"]) == 0
    assert "No overlay: radar image does not exist" in caplog.text
    assert not list((tmp_path / "out").glob("*overlay*"))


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


@pytest.mark.parametrize("command", [["run", "s_1"], ["fetch", "mars"], ["validate", "e_08700"]])
def test_unusable_observation_is_an_error(command, capsys):
    assert cli.main(command) == 2
    assert "simc: error:" in capsys.readouterr().err
