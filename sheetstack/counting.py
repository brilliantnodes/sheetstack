"""How many sheets lie between two heights?

A prediction misses sheets where they are pressed together, and the next band of it may be two sheets away. The distance
tells one sheet from two in most places; the winding density that the organisers' lasagna model predicts, summed up
along the way, tells it better, and both together best. Both vary from sheet to sheet by about a quarter; how much, and
how they go together, was measured on papyri that none of the tests use (PHerc. 191, 343, 1203 and 1545).
"""
from __future__ import annotations

import numba as nb
import numpy as np

SHEET_UM = 107.0  # usual distance between neighbouring sheets; the four papyri agree within 6 %
SPREAD = np.array([[0.066, 0.025], [0.025, 0.058]])  # covariance of the logarithms of distance and summed density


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
    """density: windings per voxel [layers, rows, columns], if there is such a map; where: the cells to learn from."""

    def __init__(self, voxel_um: float, density: np.ndarray | None = None, where: np.ndarray | None = None):
        self.distance = SHEET_UM / voxel_um
        self.sums, self.windings = None, 1.0
        self.inverse = np.diag([1 / SPREAD[0, 0], 0.0])
        if density is not None:
            self.sums = np.cumsum(np.concatenate([density[:1] * 0, (density[1:] + density[:-1]) / 2]), 0, dtype=np.float32)
            # what the map counts for one sheet differs from papyrus to papyrus, so it is taken from the whole stack
            middle, far = len(density) // 2, 3 * (len(density) // 2) // 4
            mean = (self.sums[middle + far] - self.sums[middle - far])[where] / (2 * far)
            self.windings = float(np.clip(np.median(mean) * self.distance, 0.95, 1.75))
            self.inverse = np.linalg.inv(SPREAD)

    def doubt(self, low: np.ndarray, high: np.ndarray) -> np.ndarray:
        """How unlikely it is that exactly one sheet further lies between two heights, against none and two: 0 is sure,
        0.7 is even, more is unlikely (minus the logarithm of the probability)."""
        x = np.log(np.maximum(high - low, 1.0) / self.distance)
        y = np.maximum(np.log(np.maximum(_at(self.sums, high) - _at(self.sums, low), 1e-6) / self.windings), -2.0) if self.sums is not None else x
        (a, b), (_, c) = self.inverse
        fit = lambda k: 0.5 * (a * (x - k) ** 2 + 2 * b * (x - k) * (y - k) + c * (y - k) ** 2)
        one = fit(0.0)
        return np.logaddexp(0, np.logaddexp(one - fit(np.log(2.0)), one - fit(-np.log(2.0))))
