"""Remove the delay that the ionosphere of Mars adds to the echoes of MARSIS.

Sunlight charges the upper atmosphere, which slows down radio waves, and low frequencies the most. By day
echoes come up to 20 km too late. MARSIS records two frequencies at once, and the gap between them gives the
delay of both. The simulation of an observation plays no part in this, so the two can still be compared.
"""

from functools import cache

import numpy as np
import scipy.ndimage

from ..positions import C, Floats

SAMPLE_TIME = 1 / 1.4e6  # seconds
# These three were fitted to 9 random orbits, so that their echoes come from the MOLA surface.
SCALE_HEIGHT = 18200  # meters, the thickness of the ionosphere
LEAST_GAP = 2.5  # samples between the two frequencies without an ionosphere
EARLY = 7.9  # samples that all echoes come too early without an ionosphere
COLUMNS = 31  # to average over, because single echoes are noisy
MOST = 250  # samples, the largest gap to look for


@cache
def _layer(first: float, second: float) -> tuple[Floats, Floats]:
    """Work out the gap between two frequencies, in MHz, and the delay of the first one.

    Both are in samples, for ionospheres from none to one that nearly blocks the lower frequency. Its density
    follows the profile of Chapman, the usual one for a layer that sunlight makes.
    """
    height = np.linspace(-4, 12, 400)
    density = np.exp(0.5 * (1 - height - np.exp(-height)))
    peak = np.linspace(0, 0.995 * min(first, second), 300)[:, None]

    def delay(frequency: float) -> Floats:
        slower = 1 / np.sqrt(1 - (peak / frequency) ** 2 * density) - 1
        return np.asarray(np.trapezoid(slower, height, axis=1)) * SCALE_HEIGHT / (SAMPLE_TIME * C / 2)

    return delay(second) - delay(first), delay(first)


def _gap(first: Floats, second: Floats) -> Floats:
    """Measure how many samples later the echoes of the second image come, for each column."""
    rows, columns = first.shape
    spectra = []
    for image in (first, second):
        above = 10 * np.log10(np.maximum(image, 1e-30))
        above = np.maximum(above - np.median(above, axis=0), 0)
        above -= above.mean(axis=0)  # or else the noise matches best without a gap
        spectra.append(np.fft.rfft(scipy.ndimage.gaussian_filter1d(above, 1, axis=0), 2 * rows, axis=0))
    match = np.fft.irfft(spectra[0].conj() * spectra[1], 2 * rows, axis=0)[:MOST]
    width = min(COLUMNS, columns)
    best = scipy.ndimage.uniform_filter1d(match, width, axis=1, mode="nearest").argmax(axis=0)
    result: Floats = scipy.ndimage.median_filter(best.astype(np.float64), width, mode="nearest")
    return result


def remove_delay(first: Floats, second: Floats, megahertz: Floats) -> Floats:
    """Move the echoes of the first frequency to where they would be without an ionosphere.

    Images hold power, and megahertz the two frequencies of each column. Columns become noise of 1 where the
    two are equal, because the delay is unknown there.
    """
    result = np.ones_like(first)
    changes = np.flatnonzero(np.any(np.diff(megahertz, axis=0) != 0, axis=1)) + 1
    for part in np.split(np.arange(first.shape[1]), changes):
        pair = float(megahertz[part[0], 0]), float(megahertz[part[0], 1])
        if pair[0] == pair[1]:
            continue
        gap, delay = _layer(*pair)
        late = np.interp(_gap(first[:, part], second[:, part]) - LEAST_GAP, gap, delay) - EARLY
        rows = np.arange(len(first))[:, None] + np.round(late).astype(np.int64)
        inside = (rows >= 0) & (rows < len(first))
        moved = np.take_along_axis(first[:, part], np.clip(rows, 0, len(first) - 1), axis=0)
        result[:, part] = np.where(inside, moved, 1)
    return result
