"""Show progress in the terminal, on one line that updates itself.

Downloads get a plain bar. A simulation draws the ground that the radar has flown over so far.
"""

import shutil
import sys
import time
from types import TracebackType
from typing import Self

import numpy as np
from numpy.typing import NDArray

BLOCKS = " ▁▂▃▄▅▆▇█"
LOW, HIGH = (122, 46, 30), (255, 205, 150)  # colors of low and high ground
RESET, DIM, CLEAR = "\033[0m", "\033[2m", "\r\033[K"


def _colored(text: str, share: float) -> str:
    """Color text between the colors of low and high ground.

    Share is from 0 for low to 1 for high.
    """
    red, green, blue = (round(a + (b - a) * share) for a, b in zip(LOW, HIGH, strict=True))
    return f"\033[38;2;{red};{green};{blue}m{text}{RESET}"


def ground_profile(heights: NDArray[np.float64], total: int, width: int) -> str:
    """Draw heights as a row of blocks, as far as they are known.

    Heights can end before total, and the rest of the row is dots. Blocks are scaled to the lowest and highest
    ground so far.
    """
    known = heights[np.isfinite(heights)]
    if not known.size:
        return DIM + "·" * width + RESET
    low, span = known.min(), max(np.ptp(known), 1)
    edges = np.linspace(0, total, width + 1).astype(int)
    cells = []
    for start, stop in zip(edges, np.maximum(edges[1:], edges[:-1] + 1), strict=False):
        part = heights[start:stop]
        part = part[np.isfinite(part)]
        if start >= len(heights):
            cells.append(f"{DIM}·{RESET}")
        elif not part.size:
            cells.append(" ")
        else:
            share = float((part.mean() - low) / span)
            cells.append(_colored(BLOCKS[1 + round(share * 7)], share))
    return "".join(cells)


class Progress:
    """A line in the terminal that shows how far something is.

    Writes to stderr, and nothing at all if enabled is False. By default that is if stderr is not a terminal.
    """

    def __init__(self, label: str, total: int, unit: str, *, enabled: bool | None = None) -> None:
        self.label, self.total, self.unit = label, total, unit
        self.enabled = sys.stderr.isatty() if enabled is None else enabled
        self.done = 0
        self.heights = np.zeros(0)
        self.start = self.shown = time.perf_counter()

    def __enter__(self) -> Self:
        return self

    def __exit__(
        self, kind: type[BaseException] | None, error: BaseException | None, trace: TracebackType | None
    ) -> None:
        if self.enabled:
            self._show()
            print(file=sys.stderr)

    def update(self, amount: int, heights: NDArray[np.float64] | None = None) -> None:
        """Move on by some amount.

        Give the heights of the new ground to draw it. Draws at most 20 times per second.
        """
        self.done += amount
        if heights is not None:
            self.heights = np.append(self.heights, heights)
        if self.enabled and time.perf_counter() - self.shown > 0.05:
            self._show()

    def _show(self) -> None:
        """Draw the line.

        The picture takes the space that the numbers leave.
        """
        self.shown = time.perf_counter()
        seconds = self.shown - self.start
        share = self.done / self.total if self.total else 0
        scale, unit = (1e6, "MB") if self.unit == "B" else (1, self.unit)
        # The first pieces include the time to start, so they say little about the rest.
        numbers = f"{self.done / scale:,.0f} of {self.total / scale:,.0f} {unit}" if self.total else ""
        if share < 0.05:
            clock = ""
        elif share < 1:
            clock = f"{seconds * (1 - share) / share:.0f} s left"
        else:
            clock = f"{seconds:.1f} s"
        text = f" {share:4.0%}  {numbers}  {clock}"
        width = min(60, shutil.get_terminal_size().columns - len(self.label) - len(text) - 2)
        picture = ""
        if width >= 10 and self.heights.size:
            picture = ground_profile(self.heights, self.total, width)
        elif width >= 10:
            full = round(share * width)
            picture = _colored("━" * full, 0.6) + DIM + "─" * (width - full) + RESET
        print(f"{CLEAR}{self.label} {picture}{text}", end="", file=sys.stderr, flush=True)
