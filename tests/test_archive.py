"""Simulations must match the ones in NASA's Planetary Data System."""

import dataclasses

import numpy as np
import pandas as pd
import pytest
import rasterio
from affine import Affine

from simc import cli, pipeline, validation
from simc.archives import archive_of
from simc.archives.maps import ARCHIVE_PLACEMENT


@pytest.fixture
def results(mars, tmp_path):
    """The start of orbit 1689: simulated, and as it is in the archive. Needs no network connection."""
    terrain = tmp_path / "dem.tif"
    terrain.write_bytes(mars.terrain.read_bytes())
    with rasterio.open(terrain, "r+") as file:
        file.transform = file.transform @ Affine.translation(*ARCHIVE_PLACEMENT)
    radar = dataclasses.replace(mars.settings.radar, interpolation="cells")
    pipeline.run(dataclasses.replace(mars.settings, radar=radar), mars.track, terrain, tmp_path, jobs=1)
    prefix = tmp_path / mars.track.stem

    archive = np.load(mars.folder / "archive.npz")
    returns = pd.DataFrame({key: archive[key] for key in archive if key not in ("left", "right")})
    archived = (archive["left"] + archive["right"]).astype(float)
    return {
        "simulated": np.fromfile(f"{prefix}_combined.img", "<f4").reshape(archived.shape).astype(float),
        "nadir": pd.read_csv(f"{prefix}_nadir.csv"),
        "first": pd.read_csv(f"{prefix}_firstReturn.csv"),
        "archived": archived,
        "returns": returns,
    }


def test_simulation_matches_the_archive(results):
    result = validation.compare(**results)
    assert result.passed, str(result)
    assert result.correlation > 0.97
    assert result.first_spread <= 2


def test_locations_match_the_archive(results):
    """The original gives these on a sphere, 0.27 degrees and 16 km away."""
    nadir, returns = results["nadir"], results["returns"]
    assert np.abs(nadir["elev_IAU2000"] - returns["NadirHgt"]).max() < 40
    first = results["first"]
    assert np.median(np.abs(first["elev_IAU2000"] - returns["FirstHgt"])) < 40
    assert np.median(np.abs(first["lat"] - returns["FirstLat"])) < 0.01


@pytest.mark.parametrize("change", ["brighter", "backwards", "shifted", "late"])
def test_comparison_notices_a_wrong_simulation(results, change):
    simulated = results["simulated"]
    if change == "brighter":
        results["simulated"] = simulated * 1.1
    elif change == "backwards":
        results["simulated"] = simulated[:, ::-1]
    elif change == "shifted":
        results["simulated"] = np.roll(simulated, 30, axis=0)
    else:
        results["first"]["sample"] += 10
    assert not validation.compare(**results).passed


# Orbits from different latitudes and years. The second one crosses Olympus Mons.
@pytest.mark.network
@pytest.mark.parametrize("observation", ["s_00168901", "s_00168902", "s_00440901", "s_04913501"])
def test_whole_observation_matches_the_archive(observation, capsys):
    status = cli.main(["validate", observation])
    assert status == 0, capsys.readouterr().out


@pytest.mark.network
@pytest.mark.parametrize(
    "observation", ["LRS_SWH_RV20_20080521041958", "IRARES1B_20160528-233635", "e_14354"]
)
def test_simulation_matches_the_radar_image(observation, capsys):
    status = cli.main(["validate", observation])
    assert status == 0, capsys.readouterr().out


@pytest.mark.network
def test_kaguya_sees_the_simulated_surface(tmp_path):
    """The strongest echo of a smooth lunar plain has to be where the simulation has the ground."""
    name = "LRS_SWH_RV20_20080620001958"
    assert cli.main(["run", name, "--no-overlay", "-o", str(tmp_path)]) == 0
    # The plain comes after column 6439, where the radar changes its delay.
    plain = slice(8000, 12000)
    expected = pd.read_csv(tmp_path / name / "nadir.csv")["sample"][plain]
    measured = archive_of(name).radar_image(name)[:, plain].argmax(axis=0)
    assert np.median(np.abs(measured - expected)) < 5
