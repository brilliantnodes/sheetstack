"""Step 2: find several neighbouring sheets, one after the other.

The surface runs along the stack now, but it may lie between two sheets, and the prediction has holes, doubled sheets
and places where two sheets touch. So a sheet is never laid through the prediction alone. The first one starts as the
straightened surface; it is followed from cell to cell (see follow.py) and shifted to where most of it lies on sheets.
Then, in turn, the next sheet on either side is looked for: about one sheet further (see counting.py), where prediction
and phase map show one. From there it is followed too, and held to where it was found. Following keeps a sheet on
course where the maps show nothing; the maps keep small errors from adding up.

Heights are in layers from the middle of the stack, one per cell of 4 x 4 grid points.
"""
from __future__ import annotations

from dataclasses import dataclass

import numba as nb
import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d

from .cheapest import cheapest
from .counting import Counter
from .follow import around, put_together, steps
from .straighten import CELL
from .surface import cells, spread


@dataclass
class Columns:
    """What is known along the normals of the straightened surface: layers x rows x columns."""

    layers: np.ndarray  # the prediction, 0 or 255, at every grid point
    papyrus: np.ndarray  # share of papyrus in every cell [rows, columns]
    clear: np.ndarray  # how clear the stack is around the middle layer, per cell
    voxel_um: float
    scan: np.ndarray | None = None  # brightness of the scan, per cell
    phase: np.ndarray | None = None  # phase map, 0 to 1 (1 = middle of a sheet), per cell
    density: np.ndarray | None = None  # windings per voxel, per cell


@dataclass
class Stack:
    heights: np.ndarray  # [sheets, rows, columns]
    numbers: list[int]  # number of each sheet, 0 = the one nearest to the straightened surface
    distance: float  # usual distance between neighbouring sheets, in voxels
    score: np.ndarray  # the signs that tell right places from wrong ones [sheets, signs, rows, columns] (see check.py)


def sheet_share(layers: np.ndarray) -> np.ndarray:
    """How much of each cell the prediction fills in each layer [layers, rows, columns]."""
    n, h, w = len(layers), layers.shape[1] // CELL, layers.shape[2] // CELL
    share = layers[:, : h * CELL, : w * CELL].reshape(n, h, CELL, w, CELL).mean((2, 4), dtype=np.float32) / 255
    return np.clip(gaussian_filter1d(share, 0.8, axis=0) * 1.15, 0, 1)


def _stretched(phase: np.ndarray, reach: int = 7, least: float = 0.12) -> np.ndarray:
    """The phase map, from its lowest value within `reach` layers (0) to its highest (1)."""
    window = [phase[max(0, i - reach) : i + reach + 1] for i in range(len(phase))]
    low = np.stack([a.min(0) for a in window])
    high = np.stack([a.max(0) for a in window])
    return ((phase - low) / np.maximum(high - low, least)).astype(np.float32)


def _varying(a: np.ndarray, width: float = 8.0) -> np.ndarray:
    """What changes from layer to layer, without the slow changes of brightness."""
    a = a.astype(np.float32)
    return a - gaussian_filter1d(a, width, axis=0)


@nb.njit(parallel=True, cache=True)
def _band(layers, height, half, thick):
    """First and last layer of the band of the prediction a sheet lies on, for every grid point; -1 where there is none
    within `half` layers, or where it is thicker than `thick`."""
    n, h, w = layers.shape
    first, last = np.full((h, w), -1, np.int16), np.full((h, w), -1, np.int16)
    for y in nb.prange(h):
        for x in range(w):
            t, on = int(np.floor(height[y, x] + n // 2 + 0.5)), -1
            for d in range(half + 1):
                if 0 <= t + d < n and layers[t + d, y, x] > 127:
                    on = t + d
                    break
                if 0 <= t - d < n and layers[t - d, y, x] > 127:
                    on = t - d
                    break
            if on < 0:
                continue
            a = b = on
            while a > 0 and layers[a - 1, y, x] > 127 and on - a <= thick:
                a -= 1
            while b < n - 1 and layers[b + 1, y, x] > 127 and b - on <= thick:
                b += 1
            if b - a + 1 <= thick:
                first[y, x], last[y, x] = a, b
    return first, last


def _without(layers: np.ndarray, height: np.ndarray) -> np.ndarray:
    """The prediction without the band a sheet lies on, unless the band is thicker than one sheet."""
    first, last = _band(layers, spread(height, layers.shape[1:], CELL), 2, 9)
    z = np.arange(len(layers), dtype=np.int16)[:, None, None]
    return np.where((z >= first) & (z <= last), np.uint8(0), layers)


def _centred(layers: np.ndarray, height: np.ndarray, alone: np.ndarray) -> np.ndarray:
    """Shift a sheet to the depth at which the prediction shows it. Only thin bands count, where the neighbouring sheets
    are not too near (alone), and the shift is smooth (3 cells): to move every cell to the band next to it would pull a
    sheet over to its neighbour where they are pressed together."""
    place = spread(height, layers.shape[1:], CELL)
    first, last = _band(layers, place, 3, 5)
    on = (first >= 0).astype(np.float64)
    share = cells(on, CELL)
    off = cells(on * ((first + last) / 2 - len(layers) // 2 - place), CELL) / np.maximum(share, 1e-6)
    weight = np.where(share > 0.25, share, 0)
    smooth = lambda a: gaussian_filter(a, 3.0, mode="nearest")
    return height + smooth(np.where(alone, off, 0) * weight) / (smooth(weight) + 1e-3)


class Fitter:
    """Finds the course of sheets in the columns.

    stiff: price of a step of one layer from cell to cell, off the followed course; reach: how many layers a sheet may be
    off that course; rounds: how often every sheet is followed; hold: how strongly it is held to where it was found;
    count_on: price of doubts that it is exactly one sheet further (see Counter.doubt)."""

    def __init__(self, columns: Columns, stiff: float = 0.3, reach: int = 4, rounds: int = 2, hold: float = 0.01, count_on: float = 0.25):
        self.stiff, self.reach, self.rounds, self.hold, self.count_on = stiff, reach, rounds, hold, count_on
        self.share = sheet_share(columns.layers)
        h, w = self.shape = self.share.shape[1:]
        self.layers = columns.layers[:, : h * CELL, : w * CELL]
        papyrus = columns.papyrus[:h, :w] > 0.5
        sure = papyrus & (columns.clear[:h, :w] > 0.5)
        self.sure = sure if sure.sum() > 100 else papyrus
        self.weight = (0.1 + 0.9 * papyrus).astype(np.float32)
        self.counter = Counter(columns.voxel_um, columns.density, self.sure)
        self.phase = _stretched(columns.phase) if columns.phase is not None else None
        self.evidence = self.shows(self.share)
        self.volumes = [self.share]
        if columns.scan is not None:
            self.volumes.append(gaussian_filter1d(_varying(columns.scan), 1, axis=0))
        if columns.phase is not None:
            self.volumes.append(_varying(columns.phase * 255))

    def shows(self, share):
        return (share + self.phase) / 2 if self.phase is not None else share

    def doubt(self, inner, height, side):
        return self.count_on * np.minimum(self.counter.doubt(*((inner, height) if side > 0 else (height, inner))), 6) * self.weight

    def followed(self, height, hold):
        w = self.weight
        down, along = steps(self.volumes, height)
        down = down[0], down[1] * np.minimum(w[1:], w[:-1])
        along = along[0], along[1] * np.minimum(w[:, 1:], w[:, :-1])
        if hold:
            return height + put_together(down, along, hold * (0.2 + around(self.evidence, height, 0, 0)[0]) * w)
        moved = put_together(down, along)
        return height + moved - np.median(moved[self.sure])

    def settled(self, height, inner=None, side=0, held=False):
        """Follow a sheet, then let it move a little, together with its surroundings, to where the maps show it. inner: the
        sheet before, which it lies one sheet further from, on this side; held: hold it to where it is now."""
        reach = self.reach
        for _ in range(self.rounds):
            course = self.followed(height, self.hold if side or held else 0.0)
            off = np.arange(-reach, reach + 1)
            cost = (1 - around(self.evidence, course, -reach, reach)) * self.weight + 0.01 * np.abs(off)[:, None, None]
            if side:
                cost += np.stack([self.doubt(inner, course + s, side) for s in off])
            height = gaussian_filter(course + cheapest(cost, self.stiff) - reach, 0.5, mode="nearest")
        return height

    def score(self, height):
        return _score(self.volumes, self.share, self.phase, height)

    def centred(self, height, alone):
        return _centred(self.layers, height, alone)


def fit(columns: Columns, count: int = 5, log=None) -> Stack:
    f = Fitter(columns)
    counter, sure, weight = f.counter, f.sure, f.weight

    # the first sheet: the course of the whole stack, shifted to where most of it lies on sheets
    first = f.followed(np.zeros(f.shape), 0.0)
    shifts = np.arange(-int(0.6 * counter.distance), int(0.6 * counter.distance) + 1)
    first += shifts[int(np.argmax([around(f.evidence, first, s, s)[0][sure].mean() for s in shifts]))]
    heights = {0: f.settled(first)}

    # then outwards, one on each side in turn
    low, high = max(4, int(0.4 * counter.distance)), int(round(2 * counter.distance))
    further = np.arange(low, high + 1)
    for j in range(1, count):
        side = 1 if j % 2 else -1
        k = side * ((j + 1) // 2)
        inner = heights[k - side]
        free = f.shows(sheet_share(_without(f.layers, inner)))
        out = around(free, inner, low, high) if side > 0 else around(free, inner, -high, -low)[::-1]
        cost = (1 - out) * weight + np.stack([f.doubt(inner, inner + side * s, side) for s in further])
        gap = cheapest(cost, f.stiff / 2) + low
        heights[k] = f.settled(inner + side * gaussian_filter(gap.astype(np.float64), 0.7, mode="nearest"), inner, side)
        if log:
            log(f"sheet {k:+d} found")

    numbers = sorted(heights)
    heights = np.stack([heights[k] for k in numbers])
    score = np.stack([f.score(a) for a in heights])
    heights = np.stack([f.centred(a, alone) for a, alone in zip(heights, are_alone(heights, counter.distance))])
    return Stack(heights, numbers, counter.distance, score)


def are_alone(heights: np.ndarray, distance: float) -> np.ndarray:
    """Where a sheet is not pressed against one of its neighbours [sheets, rows, columns]."""
    far = np.abs(np.diff(heights, axis=0)) > 0.85 * distance
    whole = np.ones((1, *far.shape[1:]), bool)
    return np.concatenate([whole, far]) & np.concatenate([far, whole])


def _score(volumes, share, phase, height) -> np.ndarray:
    """What tells right places from wrong ones best: how well the maps show the sheet in and around a cell, and how well
    the sheet keeps to the steps measured from cell to cell. [signs, rows, columns]"""
    (down, _), (along, _) = steps(volumes, height)
    off = np.zeros((4, *height.shape))
    off[0, :-1], off[1, 1:], off[2, :, :-1], off[3, :, 1:] = np.abs(down), np.abs(down), np.abs(along), np.abs(along)
    shown = [gaussian_filter(around(a, height, 0, 0)[0], 1.0) for a in (share, phase) if a is not None]
    return np.stack([*shown, gaussian_filter(off.mean(0), 1.5)])
