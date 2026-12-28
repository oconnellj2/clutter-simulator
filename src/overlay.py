"""Lay a simulation over the radar image, to see which echoes the surface explains.

Level ground also returns a faint glow long after the first echo, so a simulated echo alone explains nothing.
What counts is ground that should be brighter than level ground would be at the same time, such as a crater
wall that faces the radar. The surface itself and those echoes are drawn in orange, and all others stay gray.

Gray does not prove that an echo comes from below the ground. The simulation knows no boulders or roughness,
and misses everything that the terrain file is too coarse to show.
"""

from pathlib import Path

import numpy as np
import scipy.ndimage
from numpy.typing import NDArray
from PIL import Image

from .config import RadarConfig

type Floats = NDArray[np.float64]

SIZE = 4800, 1200  # pixels, at most. Enough for most tracks to keep one pixel for each column and row
BACKGROUND = np.array([5, 7, 14]) / 255
EXPLAINED_FROM, EXPLAINED_AT = 2.0, 5.0  # decibels above level ground
# In SHARAD samples. Radars with shorter samples get more of them, for the same time.
SHARAD_SAMPLE = 37.5e-9  # seconds
SURFACE_ROWS = 8  # around the echo from straight below that count as the surface
ROWS_ABOVE, ROWS_BELOW = 60, 450  # to show around the surface
BLUR = 56e-9  # seconds. More would hide the thin echoes of slopes to the side


def _decibels(power: Floats) -> Floats:
    """Convert power to decibels.

    Empty parts become very small numbers instead of infinity.
    """
    result: Floats = 10 * np.log10(np.maximum(power, 1e-30))
    return result


def _ramp(value: Floats, start: float, stop: float) -> Floats:
    """Rise smoothly from 0 at start to 1 at stop.

    Values outside of that range give 0 or 1.
    """
    share = np.clip((value - start) / (stop - start), 0, 1)
    result: Floats = share * share * (3 - 2 * share)
    return result


def _finer(radar: RadarConfig) -> float:
    """Return how many samples of a radar fit in one of SHARAD, but at least 1."""
    return max(1.0, SHARAD_SAMPLE / radar.sample_time)


def level_ground(rows: int, nadir: Floats, height: Floats, radius: Floats, radar: RadarConfig) -> Floats:
    """Work out the echo power of level ground, up to a constant factor.

    Nadir is the row of the echo from straight below, height the distance to it, and radius that from the
    center of the body to the ground. Follows the same formula as the simulator, on a sphere.
    """
    step = radar.sample_time * radar.speed_of_light / 2
    after = np.arange(rows)[:, None] - np.round(nadir)
    distance = height + np.maximum(after, 0) * step
    orbit = height + radius

    def angle(length: Floats) -> Floats:
        cosine = (orbit**2 + radius**2 - length**2) / (2 * orbit * radius)
        result: Floats = np.arccos(np.clip(cosine, -1, 1))
        return result

    center = angle(distance)
    width = radius * (angle(distance + step) - center)
    incidence = np.clip((orbit * np.cos(center) - radius) / distance, 0, 1)
    power: Floats = np.where(after >= 0, width * incidence**2 / distance**4, 0)
    return power


def explained(simulated: Floats, nadir: Floats, height: Floats, radius: Floats, radar: RadarConfig) -> Floats:
    """Rate from 0 to 1 how well the surface explains an echo in each pixel.

    Compares the simulation with level ground. The factor between the two is the median of their ratio
    near the surface, because most ground is nearly level.
    """
    blur = (max(1.0, BLUR / radar.sample_time), 2)
    power = scipy.ndimage.gaussian_filter(simulated, blur)
    level = scipy.ndimage.gaussian_filter(level_ground(len(simulated), nadir, height, radius, radar), blur)
    both = (simulated > 0) & (level > 0)
    both[int(nadir.max()) + ROWS_BELOW :] = False  # further away there can be mountains
    factor = np.median(power[both] / level[both]) if both.any() else 1
    excess = _decibels(power) - _decibels(level * factor)
    bright = power > 1e-4 * power.max(axis=0)
    rating = np.where(bright, _ramp(excess, EXPLAINED_FROM, EXPLAINED_AT), 0)
    surface = np.abs(np.arange(len(simulated))[:, None] - nadir) < SURFACE_ROWS * _finer(radar)
    edges: Floats = scipy.ndimage.gaussian_filter(surface.astype(np.float64), (blur[0] / 2, 1))
    return np.maximum(rating, edges)


def _fit(image: Floats) -> Floats:
    """Shrink an image to SIZE by averaging.

    Images that are already smaller stay as they are.
    """
    shape = min(SIZE[1], image.shape[0]), min(SIZE[0], image.shape[1])
    blur = [max(0.6, old / new / 2) for old, new in zip(image.shape, shape, strict=True)]
    smooth = scipy.ndimage.gaussian_filter(image, blur).astype(np.float32)
    return np.asarray(Image.fromarray(smooth).resize(shape[::-1], Image.Resampling.BILINEAR), np.float64)


def save(
    path: Path,
    measured: Floats,
    simulated: Floats,
    nadir: Floats,
    height: Floats,
    radius: Floats,
    radar: RadarConfig,
) -> None:
    """Write the radar image, colored by what the surface explains.

    Both images hold power, with one row for each sample. Brightness comes only from the radar image, and
    color only from the simulation. Columns without terrain below stay gray.
    """
    rows = min(len(measured), len(simulated))
    known = np.isfinite(nadir)
    if not known.any():
        raise ValueError("There is no terrain below the track to compare the radar image with")
    nadir, height, radius = (np.where(known, a, np.nanmedian(a)) for a in (nadir, height, radius))
    top = max(0, int(nadir.min() - ROWS_ABOVE * _finer(radar)))
    part = slice(top, min(rows, int(nadir.max() + ROWS_BELOW * _finer(radar))))
    rating = explained(simulated[part], nadir - top, height, radius, radar) * known
    rating = np.clip(_fit(rating), 0, 1)[..., None]

    echo = _decibels(_fit(measured[part]))
    noise, strongest = np.percentile(echo, [30, 99.8])
    light = np.clip((echo - noise - 1) / max(strongest - noise - 1, 1), 0, 1)[..., None] ** 0.8
    orange = np.clip([1.25, 0.95, 0.55] * light ** [0.75, 1.5, 3.0], 0, 1)
    gray = [0.95, 0.97, 1.0] * light**1.25  # darker, so that orange stands out
    color = BACKGROUND + (1 - BACKGROUND) * (rating * orange + (1 - rating) * gray)
    Image.fromarray((color * 255).astype(np.uint8)).save(path)
