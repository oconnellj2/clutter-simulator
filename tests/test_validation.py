"""Comparing simulations with radar images, on an invented track."""

import dataclasses

import numpy as np
import pandas as pd
import pytest
import scipy.ndimage

from simc import config, validation

RADAR = config.load("kaguya").radar
METERS = RADAR.sample_time * RADAR.speed_of_light / 2
ROWS, COLUMNS = 400, 2000


@pytest.fixture
def track():
    """Return hills below a radar, as the simulated image and the table of the ground."""
    noise = np.random.default_rng(1).normal(size=COLUMNS)
    height = scipy.ndimage.gaussian_filter1d(noise, 30)
    height *= 800 / height.std()
    ground = np.round(200 - height / METERS)
    after = np.arange(ROWS)[:, None] - ground
    simulated = np.where(after >= 0, np.exp(-np.maximum(after, 0) / 15), 0)
    return simulated, pd.DataFrame({"sample": ground, "elev_IAU2000": height})


def speckle(image):
    """Make a radar image out of a simulated one."""
    return (image + 0.01) * np.random.default_rng(2).exponential(size=image.shape)


def test_right_terrain_passes(track):
    simulated, nadir = track
    result = validation.compare_image(simulated, nadir, speckle(simulated), RADAR)
    assert result.passed
    assert result.match > max(result.level, result.mirrored)
    assert "PASS" in str(result)


@pytest.mark.parametrize("wrong", ["other end", "elsewhere", "level"])
def test_wrong_terrain_does_not_pass(track, wrong):
    simulated, nadir = track
    real = {
        "other end": simulated[:, ::-1],
        "elsewhere": np.roll(simulated, COLUMNS // 3, axis=1),
        "level": np.repeat(simulated[:, [0]], COLUMNS, axis=1),
    }[wrong]
    assert not validation.compare_image(simulated, nadir, speckle(real), RADAR).passed


def test_recording_without_the_ground_cannot_tell(track):
    simulated, nadir = track
    result = validation.compare_image(simulated, nadir, speckle(np.zeros_like(simulated)), RADAR)
    assert not result.passed
    assert "CANNOT TELL" in str(result)


def test_height_of_the_radar_is_no_evidence(track):
    """Level ground follows the radar up and down, so a match there says nothing about the terrain."""
    simulated, nadir = track
    climb = np.round(60 * np.sin(np.arange(COLUMNS) / 200)).astype(int)
    level = np.stack([np.roll(simulated[:, 0], shift) for shift in climb], axis=1)
    ground = nadir["sample"].iloc[0] + climb
    table = pd.DataFrame({"sample": ground, "elev_IAU2000": np.zeros(COLUMNS)})
    result = validation.compare_image(level, table, speckle(level), RADAR)
    assert result.match == pytest.approx(result.level, abs=0.02)
    assert not result.passed


def test_missing_terrain_is_an_error(track):
    simulated, nadir = track
    nadir.loc[: COLUMNS * 0.6] = np.nan
    with pytest.raises(ValueError, match="no terrain data"):
        validation.compare_image(simulated, nadir, simulated, RADAR)


def test_radars_with_short_samples_work(track):
    """The preview of ARES has samples of 10 ns, in which the same hills are much smaller."""
    simulated, nadir = track
    radar = dataclasses.replace(RADAR, sample_time=10e-9)
    nadir["elev_IAU2000"] *= radar.sample_time / RADAR.sample_time
    assert validation.compare_image(simulated, nadir, speckle(simulated), radar).passed
