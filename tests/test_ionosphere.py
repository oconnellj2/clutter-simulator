"""Removing the delay of the ionosphere of Mars from the echoes of MARSIS."""

import numpy as np
import pytest

from simc.archives import ionosphere

ROWS, COLUMNS, GROUND = 512, 80, 200


@pytest.mark.parametrize("pair", [(4.0, 3.0), (5.0, 4.0), (3.0, 1.8)])
@pytest.mark.parametrize("strength", [0, 100, 200])
def test_delayed_echoes_move_back_to_the_ground(pair, strength):
    """A stronger ionosphere delays both frequencies more, and the lower one the most."""
    gap, delay = ionosphere._layer(*pair)
    late = delay[strength] - ionosphere.EARLY
    rng = np.random.default_rng(0)
    first, second = rng.exponential(1, (2, ROWS, COLUMNS))
    first[round(GROUND + late)] = 1000
    second[round(GROUND + late + gap[strength] + ionosphere.LEAST_GAP)] = 1000
    result = ionosphere.remove_delay(first, second, np.tile(pair, (COLUMNS, 1)))
    assert np.abs(result.argmax(axis=0) - GROUND).max() <= 3


def test_columns_with_equal_frequencies_are_left_empty():
    rng = np.random.default_rng(0)
    megahertz = np.tile((4.0, 3.0), (COLUMNS, 1))
    megahertz[40:] = 4.0
    result = ionosphere.remove_delay(*rng.exponential(1, (2, ROWS, COLUMNS)), megahertz)
    assert (result[:, 40:] == 1).all()
    assert (result[:, :40] != 1).any()
