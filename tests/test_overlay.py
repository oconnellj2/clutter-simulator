"""The overlay of the simulation on the radar image."""

import numpy as np
import pytest
from PIL import Image

from simc import config, overlay

RADAR = config.load("sharad_fpb").radar
ROWS, COLUMNS = 900, 120
NADIR, HEIGHT, RADIUS = np.full(COLUMNS, 100.0), np.full(COLUMNS, 3e5), np.full(COLUMNS, 3.39e6)


@pytest.fixture
def level():
    """Give the echoes of level ground, scaled like those of a simulation."""
    return 1e-9 * overlay.level_ground(ROWS, NADIR, HEIGHT, RADIUS, RADAR)


def test_level_ground_explains_only_the_surface(level):
    rating = overlay.explained(level, NADIR, HEIGHT, RADIUS, RADAR)
    assert rating[98:103].min() > 0.9
    assert rating[130:].max() < 0.01


def test_bright_ground_to_the_side_explains_an_echo(level):
    level[400:410, 40:80] *= 10
    rating = overlay.explained(level, NADIR, HEIGHT, RADIUS, RADAR)
    assert rating[403:407, 50:70].min() > 0.9
    assert rating[500:].max() < 0.01
    assert rating[403:407, :30].max() < 0.01


def test_colors_show_what_the_surface_explains(level, tmp_path):
    """Two equal echoes get different colors if the simulation has only one of them."""
    simulated = level.copy()
    simulated[300:310] *= 30
    measured = np.random.default_rng(0).exponential(1e-5, level.shape)
    measured[100:104] = measured[300:310] = measured[450:460] = 1e-2
    overlay.save(tmp_path / "overlay.png", measured, simulated, NADIR, HEIGHT, RADIUS, RADAR)
    image = np.asarray(Image.open(tmp_path / "overlay.png")).astype(int)
    top = 100 - overlay.ROWS_ABOVE
    red, _, blue = image[300 + 5 - top, 60]
    assert red > blue + 50
    echo = image[450 + 5 - top, 60]
    assert echo.min() > 100
    assert np.ptp(echo) < 15


def test_track_without_terrain_is_refused(level, tmp_path):
    nowhere = np.full(COLUMNS, np.nan)
    with pytest.raises(ValueError, match="no terrain"):
        overlay.save(tmp_path / "overlay.png", level, level, nowhere, HEIGHT, RADIUS, RADAR)
