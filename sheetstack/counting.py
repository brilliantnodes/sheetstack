"""How many sheets lie between two heights?

A prediction misses sheets where they are pressed together, and the next band of it may be two sheets away. The distance
tells one sheet from two in most places; the winding density that the organisers' lasagna model predicts, summed up
along the way, tells it better, and both together best. Both vary from sheet to sheet by about a quarter; how much, and
how they go together, was measured on four papyri (PHerc. 191, 343, 1203 and 1545).

What distance is usual differs from scroll to scroll. This, too, the density map tells, and in the same way in every
papyrus: it counts 1.08 for one sheet where there is room, and sheets that touch are 94 micrometres apart, however much
it counts there. But where a scroll is loose, some of its sheets touch all the same. So every distance from that of a
tight scroll to that of the stack at hand passes for usual, and in between the summed density has to decide.
"""
from __future__ import annotations

import numba as nb
import numpy as np

SHEET_UM = 107.0  # usual distance between neighbouring sheets of a tight scroll; the four papyri agree within 6 %
PRESSED_UM = 94.0  # distance between sheets that touch
LOOSE = 1.08  # what the density map counts for one sheet where they do not
USUAL = 0.92  # the usual distance is a little less than the mean one, which the two numbers above give
SPREAD = np.array([[0.066, 0.025], [0.025, 0.058]])  # covariance of the logarithms of distance and summed density


def sheets_per_voxel(density, voxel_um: float):
    """How many sheets one really crosses per voxel, where the density map counts so many windings."""
    return density / (LOOSE**4 + (PRESSED_UM / voxel_um * density) ** 4) ** 0.25


@nb.njit(parallel=True, cache=True)
def _at(sums, height):
    """Values of the sums at heights counted from the middle layer (linear)."""
    n, h, w = sums.shape
    out = np.zeros((h, w), np.float32)
    for y in nb.prange(h):
        for x in range(w):
            z = min(max(height[y, x] + n // 2, 0.0), n - 1.001)
            k = int(z)
            out[y, x] = sums[k, y, x] * (1 - (z - k)) + sums[k + 1, y, x] * (z - k)
    return out


class Counter:
    """density: windings per voxel [layers, rows, columns], if there is such a map; where: the cells to learn from.

    distance: how far apart neighbouring sheets are in this stack on average, in voxels; usual: the least and the largest
    distance that says nothing against two sheets being neighbours."""

    def __init__(self, voxel_um: float, density: np.ndarray | None = None, where: np.ndarray | None = None):
        self.distance = SHEET_UM / voxel_um
        self.usual = self.distance, self.distance
        self.sums, self.windings = None, 1.0
        self.inverse = np.diag([1 / SPREAD[0, 0], 0.0])
        if density is not None:
            self.sums = np.cumsum(np.concatenate([density[:1] * 0, (density[1:] + density[:-1]) / 2]), 0, dtype=np.float32)
            middle, far = len(density) // 2, 3 * (len(density) // 2) // 4
            per_voxel = float(np.median((self.sums[middle + far] - self.sums[middle - far])[where])) / (2 * far)
            distance = ((PRESSED_UM / voxel_um) ** 4 + (LOOSE / max(per_voxel, 0.01)) ** 4) ** 0.25
            self.usual = tuple(sorted((self.distance, USUAL * distance)))
            self.windings = float(np.clip(per_voxel * USUAL * distance, 0.95, 1.75))  # what the map counts for one sheet
            self.distance = max(self.distance, distance)
            self.inverse = np.linalg.inv(SPREAD)

    def doubt(self, low: np.ndarray, high: np.ndarray) -> np.ndarray:
        """How unlikely it is that exactly one sheet further lies between two heights, against none and two: 0 is sure,
        0.7 is even, more is unlikely (minus the logarithm of the probability)."""
        x = np.log(np.maximum(high - low, 1.0))
        y = np.zeros_like(x)
        if self.sums is not None:
            y = np.maximum(np.log(np.maximum(_at(self.sums, high) - _at(self.sums, low), 1e-6) / self.windings), -2.0)
        (a, b), (_, c) = self.inverse
        least, most = np.log(self.usual)

        def unlikely(sheets):
            """For so many sheets further, up to a constant."""
            k = np.log(sheets)
            u, v = x - np.clip(x, least + k, most + k), y - k
            return 0.5 * (a * u**2 + 2 * b * u * v + c * v**2)

        one = unlikely(1)
        return np.logaddexp(0, np.logaddexp(one - unlikely(2), one - unlikely(0.5)))
