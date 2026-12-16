"""Where a spacecraft was at some time, according to the navigation team of its mission.

They publish orbits as SPICE kernels, files that the SPICE library of NASA can read.
"""

from collections.abc import Iterable, Sequence
from pathlib import Path

import numpy as np
import spiceypy
from numpy.typing import NDArray

from ..positions import Floats


def positions(
    kernels: Iterable[Path], spacecraft: str, body: str, frame: str, times: Sequence[str] | NDArray[np.str_]
) -> Floats:
    """Look up the position for each time, as (times, 3) in meters from the center of the body.

    The frame turns with the body. Times are in UTC, and those that cannot be read are taken from the times
    before and after.
    """
    with spiceypy.KernelPool([str(kernel) for kernel in kernels]):
        seconds = np.full(len(times), np.nan)
        for i, time in enumerate(times):
            if time:
                seconds[i] = spiceypy.str2et(str(time))
        known = np.flatnonzero(np.isfinite(seconds))
        if not len(known):
            raise ValueError("The radar image has no times, so its positions are unknown")
        seconds = np.interp(np.arange(len(seconds)), known, seconds[known])
        kilometers = [spiceypy.spkpos(spacecraft, time, frame, "NONE", body)[0] for time in seconds]
    return np.array(kilometers) * 1000.0
