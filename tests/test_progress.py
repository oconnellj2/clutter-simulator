"""The progress display."""

import re

import numpy as np

from simc.progress import Progress, ground_profile


def plain(text):
    return re.sub(r"\x1b\[[0-9;]*[mK]", "", text)


def test_profile_draws_the_ground_so_far():
    assert plain(ground_profile(np.array([0.0, 100, 200, 300]), 8, 8)) == "▁▃▆█····"


def test_profile_leaves_out_unknown_ground():
    assert plain(ground_profile(np.array([0.0, np.nan, 300]), 3, 3)) == "▁ █"
    assert plain(ground_profile(np.array([np.nan]), 2, 4)) == "····"


def test_quiet_unless_enabled(capsys):
    with Progress("track", 10, "columns") as progress:
        progress.update(10)
    assert capsys.readouterr().err == ""


def test_line_ends_complete(capsys):
    with Progress("track", 4000, "columns", enabled=True) as progress:
        progress.update(4000, np.linspace(0, 1, 4000))
    last = plain(capsys.readouterr().err.split("\r")[-1])
    assert last.startswith("track ▁")
    assert "100%  4,000 of 4,000 columns" in last
