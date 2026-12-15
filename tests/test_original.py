"""The outputs must match the original simc on Mars, the Moon and Earth.

The original's outputs are in tests/data, made by tests/make_fixtures.py. Each test that
leaves something out names the mistake in the original that makes it differ.
"""

import dataclasses

import numpy as np
import pytest
import rasterio
from PIL import Image

from simc import terrain

NADIR_COLOR = (50, 200, 200)
FIRST_RETURN_COLOR = (255, 0, 255)


@pytest.fixture
def outputs(case, tmp_path, monkeypatch):
    # The original crops the terrain without a margin, and so loses some facets at the edges.
    monkeypatch.setattr(terrain, "MARGIN_PIXELS", 0)
    monkeypatch.setattr(terrain, "MARGIN_SHARE", 0)
    return case.run(tmp_path)


@pytest.fixture
def wrapped(case, outputs, tmp_path):
    """The echoes after the recorded time, where the original put them: at the top of the image.

    Simulates twice the time to get them. Only the drone has any.
    """
    radar = case.settings.radar
    longer = dataclasses.replace(case.settings, radar=dataclasses.replace(radar, samples=2 * radar.samples))
    image = np.fromfile(case.run(tmp_path / "longer", settings=longer)("combined.img"), "<f4")
    recorded, late = image.reshape(2, radar.samples, -1)
    np.testing.assert_array_equal(recorded.ravel(), np.fromfile(outputs("combined.img"), "<f4"))
    assert (late > 0).any() == (case.name == "drone")
    return late


def test_power_matches(case, outputs, wrapped):
    expected = case.original["combined.img"]
    actual = np.fromfile(outputs("combined.img"), "<f4") + wrapped.ravel()
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-6 * expected.max())
    assert actual.sum() == pytest.approx(expected.sum(), rel=1e-6)


@pytest.mark.parametrize(
    "name",
    ["combined", "left", "right", "combinedColored", "echomap", "echomapAdj", "echomapColored"],
)
def test_image_matches(case, outputs, wrapped, name):
    expected = case.original[f"{name}.png"].astype(int)
    actual = np.asarray(Image.open(outputs(f"{name}.png"))).astype(int)
    if expected.ndim == 2:
        assert (actual == actual[..., :1]).all()
        actual = actual[..., 0]
    different = np.abs(actual - expected) > 1
    if different.ndim == 3:
        different = different.any(axis=2)
    if not name.startswith("echomap"):
        different &= wrapped == 0
    elif case.name == "drone":
        # The original takes the first wrapped echo for the first return.
        for image in (actual, expected):
            if image.ndim == 3:
                different &= ~(image == FIRST_RETURN_COLOR).all(axis=2)
    assert not different.any()


def test_image_with_return_lines_matches(case, outputs, wrapped):
    expected = case.original["combinedAdj.png"].astype(int)
    actual = np.asarray(Image.open(outputs("combinedAdj.png"))).astype(int)
    different = np.abs(actual - expected).max(axis=2) > 1
    if case.name in ("earth", "drone"):
        # The original swaps latitude and longitude of the nadir on terrain in EPSG:4326.
        for image in (actual, expected):
            different &= ~(image == NADIR_COLOR).all(axis=2)
    assert not different[wrapped == 0].any()


def test_first_return_matches(case, outputs):
    expected = case.original["firstReturn.csv"]
    actual = np.loadtxt(outputs("firstReturn.csv"), delimiter=",", skiprows=1)
    # The original gives Martian latitudes and heights on a sphere, though the header says IAU 2000.
    columns = [1, 3] if case.name == "mars" else slice(None)
    np.testing.assert_allclose(actual[:, columns], expected[:, columns], atol=1.1e-3)


def test_nadir_lies_on_the_terrain(case, outputs):
    lat, lon, height, sample = np.loadtxt(outputs("nadir.csv"), delimiter=",", skiprows=1).T
    if case.name in ("earth", "drone"):
        with rasterio.open(case.terrain) as dem:
            ground = [value[0] for value in dem.sample(zip(lon, lat, strict=True))]
        # A point on a pixel edge can round to the next pixel in the CSV file.
        assert np.mean(height == ground) > 0.9
    else:
        expected = case.original["nadir.csv"]
        np.testing.assert_array_equal(sample, expected[:, 3])
        np.testing.assert_allclose(lon, expected[:, 1], atol=1e-6)
