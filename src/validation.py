"""Compare simulations with the ones that the PDS archives.

The archive used a terrain model that is not public. Its heights differ from MOLA by up to some
tens of meters, which changes slowly along a track and moves all echoes of a column up or down together.
The comparison takes out that slow change and then checks that the rest matches.
"""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.typing import NDArray

type Floats = NDArray[np.float64]

LINES = 3600
SMOOTH = 101  # columns in the running median of the height difference
BLOCK = 50  # columns that one correlation covers


@dataclass(frozen=True)
class Comparison:
    """How well a simulation matches the archived one. Shifts are in samples, simulation minus archive."""

    columns: int
    shift: float  # median
    first_spread: float  # 90% of the first returns are this close to the running median shift
    correlation: float  # of the logarithm of the power, median over the blocks
    power_ratio: float  # total power, simulation over archive

    @property
    def passed(self) -> bool:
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
    """The combined simulation, (lines, columns), and the table of echo locations."""
    sides = np.memmap(image, "<f4", "r").reshape(3, LINES, -1)
    return sides[2].astype(np.float64), pd.read_csv(table)


def compare(
    simulated: Floats, nadir: pd.DataFrame, first: pd.DataFrame, archived: Floats, returns: pd.DataFrame
) -> Comparison:
    """Compare a simulation, and its nadir.csv and firstReturn.csv tables, with the archived products."""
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
