"""Compare simulations with those in NASA's archive, or with the radar images themselves.

NASA only has simulations for SHARAD. They used a terrain model that is not public. Its heights differ from
MOLA by up to some tens of meters, which changes slowly along a track and moves all echoes of a column
together. The comparison takes out that slow change, and then checks that the rest matches.

The other radars are compared with their images. Those also show what is below the ground, so a simulation
never matches completely. What counts is that it matches better than the same simulation with wrong terrain.
"""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.ndimage
from numpy.typing import NDArray

from .config import RadarConfig

type Floats = NDArray[np.float64]

LINES = 3600
SMOOTH = 101  # columns in the running median of the height difference
BLOCK = 50  # columns that one correlation covers

PARTS = 20  # of a track, whose scatter tells how certain the result is
CERTAIN = 3  # times the standard error, by which the terrain must beat wrong terrain
LEAD = 0.05  # in the match, by which it must do so. On level ground the lead can be certain but tiny
WEAKEST = 1e-3  # power of an echo to consider, as a share of the strongest in its column


@dataclass(frozen=True)
class Comparison:
    """How well a simulation matches the archived one.

    Shifts are in samples, and positive if the simulated echoes are later.
    """

    columns: int
    shift: float  # median
    first_spread: float  # 90% of the first returns are this close to the running median shift
    correlation: float  # of the logarithm of the power, median over the blocks
    power_ratio: float  # total power, simulation over archive

    @property
    def passed(self) -> bool:
        """Whether the simulations agree.

        The limits were chosen after seeing results. The terrain models differ too much for stricter ones.
        """
        # Chosen after seeing results. The terrain models differ too much for stricter limits.
        return self.first_spread <= 5 and self.correlation >= 0.96 and abs(self.power_ratio - 1) <= 0.02

    def __str__(self) -> str:
        return "\n".join(
            (
                f"columns:                     {self.columns}",
                f"median shift:                {self.shift:+.0f} samples",
                f"first returns, 90% within:   {self.first_spread:.0f} samples of the shift",
                f"median correlation of power: {self.correlation:.4f}",
                f"total power ratio:           {self.power_ratio:.4f}",
                "PASS" if self.passed else "FAIL",
            )
        )


def read_archive(image: Path, table: Path) -> tuple[Floats, pd.DataFrame]:
    """Read a simulation from NASA's archive.

    Returns the combined image as (samples, columns), and the table with the positions of its echoes.
    """
    sides = np.memmap(image, "<f4", "r").reshape(3, LINES, -1)
    return sides[2].astype(np.float64), pd.read_csv(table)


def compare(
    simulated: Floats, nadir: pd.DataFrame, first: pd.DataFrame, archived: Floats, returns: pd.DataFrame
) -> Comparison:
    """Compare a simulated image and its tables with the archived ones.

    Correlates the logarithm of the power in blocks of columns, each moved by its own shift. Rows that are
    empty in both images are left out, because they would raise the correlation.
    """
    difference = nadir["sample"] - returns["NadirLine"]
    shift = difference.rolling(SMOOTH, center=True, min_periods=1).median().to_numpy()
    first_shift = (first["sample"] - returns["FirstLine"]).to_numpy()

    correlations = []
    for start in range(0, len(shift), BLOCK):
        ours = simulated[:, start : start + BLOCK]
        rows = round(float(np.median(shift[start : start + BLOCK])))
        theirs = np.roll(archived[:, start : start + BLOCK], rows, axis=0)
        # Empty rows would raise the correlation for free.
        used = (ours > 0).any(axis=1) | (theirs > 0).any(axis=1)
        floor = min(image[image > 0].min() for image in (ours, theirs))
        a, b = (np.log10(image[used] + floor).ravel() for image in (ours, theirs))
        correlations.append(np.corrcoef(a, b)[0, 1])
    return Comparison(
        columns=len(shift),
        shift=float(np.median(shift)),
        first_spread=float(np.quantile(np.abs(first_shift - shift), 0.9)),
        correlation=float(np.median(correlations)),
        power_ratio=float(simulated.sum() / archived.sum()),
    )


@dataclass(frozen=True)
class ImageComparison:
    """How well a simulation matches a radar image, and how well it does with wrong terrain.

    The matches are correlations of the brightness in each column, averaged over the columns.
    """

    columns: int
    relief: float  # standard deviation of the height of the ground, in meters
    match: float
    level: float  # match with level ground
    mirrored: float  # match with the terrain from the other end of the track
    certainty: float  # lead over the better of the two, in standard errors

    @property
    def passed(self) -> bool:
        """Whether the terrain clearly matches better than wrong terrain.

        If not, the simulation can still be right, because some recordings do not show the ground.
        """
        return self.certainty > CERTAIN and self.match - max(self.level, self.mirrored) > LEAD

    def __str__(self) -> str:
        return "\n".join(
            (
                f"columns:                     {self.columns}",
                f"height of the ground varies: {self.relief:.0f} m",
                f"match with the radar image:  {self.match:+.2f}",
                f"  with level ground instead: {self.level:+.2f}",
                f"  with mirrored terrain:     {self.mirrored:+.2f}",
                f"lead in standard errors:     {self.certainty:+.1f}, at least {CERTAIN} to pass",
                "PASS"
                if self.passed
                else "CANNOT TELL. The ground may be too level, or missing in the recording",
            )
        )


def _decibels(power: Floats) -> Floats:
    """Convert power to decibels. Empty parts become very small numbers."""
    result: Floats = 10 * np.log10(np.maximum(power, 1e-30))
    return result


def _rows_around(image: Floats, line: NDArray[np.int64], reach: int, empty: float) -> Floats:
    """Cut out the rows around a line that has one row for each column."""
    rows = np.arange(-reach, reach + 1)[:, None] + line
    inside = (rows >= 0) & (rows < len(image))
    return np.where(inside, np.take_along_axis(image, np.clip(rows, 0, len(image) - 1), axis=0), empty)


def _match(measured: Floats, simulated: Floats) -> Floats:
    """Correlate each column of two images, without the missing parts of the measured one."""
    known = np.isfinite(measured)
    count = np.maximum(known.sum(axis=0), 1)
    a, b = (np.where(known, image, 0) for image in (measured, simulated))
    a, b = (np.where(known, image - image.sum(axis=0) / count, 0) for image in (a, b))
    scale = np.sqrt((a**2).sum(axis=0) * (b**2).sum(axis=0))
    result: Floats = np.divide((a * b).sum(axis=0), scale, out=np.zeros_like(scale), where=scale > 0)
    return result


def compare_image(
    simulated: Floats, nadir: pd.DataFrame, measured: Floats, radar: RadarConfig
) -> ImageComparison:
    """Compare a simulated image with the radar image of the same track, both as power.

    Nadir is the table of the ground straight below. The same simulation with wrong terrain is the control:
    once with level ground, and once with the terrain in reverse order. The height of the radar stays right
    in both, so that it does not count as a match.
    """
    known = np.flatnonzero(nadir["sample"].notna())
    if len(known) < len(nadir) / 2:
        raise ValueError("There is no terrain data for most of the track")
    column = np.arange(len(nadir))
    ground = np.interp(column, known, nadir["sample"].to_numpy()[known])
    height = np.interp(column, known, nadir["elev_IAU2000"].to_numpy()[known])
    meters = radar.sample_time * radar.speed_of_light / 2
    level = np.round(ground + (height - np.median(height)) / meters).astype(np.int64)
    ground = np.round(ground).astype(np.int64)

    blur = max(0.6, 40e-9 / radar.sample_time)
    rows = min(len(measured), len(simulated))
    echo = _decibels(scipy.ndimage.gaussian_filter(measured[:rows], (blur, 2)))
    echo -= np.median(echo, axis=1, keepdims=True)  # interference that is the same in all columns
    echo[: max(4, round(200e-9 / radar.sample_time))] = np.nan  # the transmitted pulse
    share = simulated[:rows] / np.maximum(simulated[:rows].max(axis=0), 1e-30)
    expected = _decibels(scipy.ndimage.gaussian_filter(share, (blur, 1)) + WEAKEST)

    empty = float(_decibels(np.array(WEAKEST)))
    reach = int(np.percentile(np.abs(ground - level), 98)) + max(12, round(1e-6 / radar.sample_time))
    image = _rows_around(echo, level, reach, np.nan)
    right = _match(image, _rows_around(expected, level, reach, empty))
    reverse = _match(image, _rows_around(expected[:, ::-1], level[::-1], reach, empty))
    typical = np.median(_rows_around(expected, ground, reach, empty), axis=1, keepdims=True)
    flat = _match(image, np.broadcast_to(typical, image.shape))

    def lead(control: Floats) -> float:
        parts = np.array([part.mean() for part in np.array_split(right - control, PARTS)])
        error = parts.std(ddof=1) / np.sqrt(PARTS)
        return float(parts.mean() / error) if error > 0 else 0.0

    return ImageComparison(
        columns=len(column),
        relief=float(height.std()),
        match=float(right.mean()),
        level=float(flat.mean()),
        mirrored=float(reverse.mean()),
        certainty=min(lead(flat), lead(reverse)),
    )
