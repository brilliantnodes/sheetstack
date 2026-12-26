"""Numbering all windings of a scroll at once, from two maps: how many windings one crosses per voxel (density), and the
direction across the sheets.

Together they are the slope of the number of the winding at every place, all but its sign: a direction across a sheet
does not say which way is out. That is settled first, in planes across the scroll:

  1. A place is taken for the middle. D is the fewest windings one can cross on the way from there to a cell, T the
     fewest on the way from the cell out of the scroll. D / (D + T) grows from the middle outwards, so its slope says
     which way is out, also where one of the ways slips through a crack.
  2. With the signs, the numbers whose slopes fit best follow from least squares (a Poisson equation, solved with cosine
     transforms). Smoothed, they give better signs, and so on.
  3. Without a middle line, many places are tried. The one whose numbers fit best is kept, as long as the middle goes
     through the scroll without leaps.

Then all heights are fitted at once, which carries the numbers through bad places.
"""
from __future__ import annotations

import threading
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

import numpy as np
from scipy.fft import dctn, idctn
from scipy.ndimage import gaussian_filter, label
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra

from .volume import Volume

CELLS = 250  # about so many cells across the scan
STEPS = ((0, 1), (1, 0), (1, 1), (1, -1), (1, 2), (2, 1), (1, -2), (2, -1), (1, 3), (3, 1), (1, -3), (3, -1), (2, 3), (3, 2), (2, -3), (3, -2))
ALONG = 0.05  # going along a sheet costs this share of what going across it costs
UPRIGHT = 0.1  # how strongly the numbers of neighbouring heights hold together, against the slopes within a plane
SMOOTH = 0.05  # of the scroll's radius: the numbers are smoothed this much before signs are read off them
APART = 12  # cells between the planes in which the signs are settled
PLACES = 36  # so many places are tried as the middle of a plane
WORSE = 0.004  # so much worse may the numbers of a plane fit, to save the middle line a leap of 0.4 cells for every cell of height


@dataclass
class Windings:
    numbers: np.ndarray  # number of the winding, counted from the middle, in every cell [z, y, x]
    papyrus: np.ndarray  # where the maps show any
    fit: np.ndarray  # how well the numbers fit the maps, for every height; 1 = perfectly, below 0.8 they are of little use
    cell: float  # voxels of the prediction along a cell

    def voxels(self, cells):
        return (np.asarray(cells) + 0.5) * self.cell - 0.5

    def cells(self, voxels):
        return (np.asarray(voxels) + 0.5) / self.cell - 0.5


def read_slopes(density: Volume, across: tuple[Volume, Volume], coarser: float) -> tuple[np.ndarray, np.ndarray, float]:
    """Windings per cell along y and x, up to their common sign [z, y, x], and the voxels of the prediction along a cell.
    across: x and y of the direction across the sheets, 1 to 255 for -1 to 1; coarser: voxels of the prediction along one
    of the maps'. The maps are read whole, so give the coarsest copy."""
    each = max(1, round(density.shape[1] / CELLS))
    shape = density.shape // each
    sums, lock = np.zeros((3, *shape), np.float32), threading.Lock()

    def add(index):
        block = [v._chunk(index) for v in (density, *across)]
        if any(b is None for b in block):
            return
        windings, x, y = (b.astype(np.float32) for b in block)
        known = (x > 0) | (y > 0)
        x, y = (x - 128) / 127 * known, (y - 128) / 127 * known
        cell = [(i * c + np.arange(c)) // each for i, c in zip(index, density.chunk)]
        cut = [np.r_[0, np.flatnonzero(np.diff(c)) + 1] for c in cell]
        for i, a in enumerate((windings, windings * (x * x - y * y), 2 * windings * x * y)):  # twice the angle has no sign
            for axis in range(3):
                a = np.add.reduceat(a, cut[axis], axis=axis)
            to = tuple(slice(c[0], min(c[-1] + 1, n)) for c, n in zip(cell, shape))
            if all(s.start < s.stop for s in to):
                with lock:
                    sums[i][to] += a[tuple(slice(0, s.stop - s.start) for s in to)]

    with ThreadPoolExecutor(8) as pool:
        list(pool.map(add, np.ndindex(*(-(-density.shape // density.chunk)))))
    angle, per_cell = np.arctan2(sums[2], sums[1]) / 2, sums[0] / each**3 / 1000 * each * coarser
    return per_cell * np.sin(angle), per_cell * np.cos(angle), each * coarser


class Slopes:
    """Slopes of the numbers along y and x, up to their common sign, in one plane [y, x] or in all of them [z, y, x]."""

    def __init__(self, y: np.ndarray, x: np.ndarray, radius: float):
        self.y, self.x, self.radius = y, x, radius
        self.waves = [(2 - 2 * np.cos(np.pi * np.arange(n) / n)).astype(np.float32) for n in y.shape]

    def outwards(self, numbers: np.ndarray) -> np.ndarray:
        """The signs with which the slopes point to where the numbers grow."""
        return np.where(self.y * np.gradient(numbers, axis=-2) + self.x * np.gradient(numbers, axis=-1) < 0, np.float32(-1), np.float32(1))

    def solve(self, signs: np.ndarray, smooth: float = 0) -> np.ndarray:
        """The numbers whose slopes come closest to signs * slopes, smoothed over so many cells."""
        flow = np.zeros(self.y.shape, np.float32)
        a = signs * self.y
        a = (a[..., 1:, :] + a[..., :-1, :]) / 2
        flow[..., :-1, :] += a
        flow[..., 1:, :] -= a
        a = signs * self.x
        a = (a[..., 1:] + a[..., :-1]) / 2
        flow[..., :-1] += a
        flow[..., 1:] -= a
        waves = dctn(flow, norm="ortho", overwrite_x=True)
        *up, y, x = self.waves
        square = y[:, None] + x
        if up:
            square = UPRIGHT * up[0][:, None, None] + square
        square.flat[0] = np.inf
        waves /= -square
        if smooth:
            for axis, w in enumerate(self.waves):
                waves *= np.exp(-0.5 * smooth**2 * w).reshape([-1 if i == axis else 1 for i in range(waves.ndim)])
        return idctn(waves, norm="ortho", overwrite_x=True)

    def numbers(self, rough: np.ndarray, rounds: int = 2) -> tuple[np.ndarray, np.ndarray]:
        """From rough numbers that grow outwards to the best ones, and how well they fit in every plane."""
        signs = self.outwards(rough)
        for _ in range(rounds):
            signs = self.outwards(self.solve(signs, SMOOTH * self.radius))
        found = self.solve(signs)
        off = (np.gradient(found, axis=-2) - signs * self.y) ** 2 + (np.gradient(found, axis=-1) - signs * self.x) ** 2
        return found, 1 - off.sum((-2, -1), dtype=float) / np.maximum((self.y**2 + self.x**2).sum((-2, -1), dtype=float), 1e-9)


class Plane:
    """One plane across the scroll, and the ways in it that cross the fewest windings."""

    def __init__(self, y: np.ndarray, x: np.ndarray):
        self.papyrus = np.hypot(y, x) > 0
        self.slopes = Slopes(y, x, radius(self.papyrus))
        height, width = y.shape
        number = np.arange(height * width).reshape(height, width)
        begin, end, cost = [], [], []
        for dy, dx in STEPS:
            a = slice(0, height - dy), slice(max(0, -dx), width - max(0, dx))
            b = slice(dy, height), slice(max(0, dx), width - max(0, -dx))
            crossed = np.abs(dy * y + dx * x) + ALONG * np.hypot(dy, dx) * np.hypot(y, x)
            both = self.papyrus[a] & self.papyrus[b]
            begin.append(number[a][both])
            end.append(number[b][both])
            cost.append((crossed[a][both] + crossed[b][both]) / 2 + 1e-6)
        self.ways = coo_matrix((np.concatenate(cost), (np.concatenate(begin), np.concatenate(end))), (number.size,) * 2).tocsr()
        inner = np.zeros_like(self.papyrus)
        inner[1:-1, 1:-1] = self.papyrus[:-2, 1:-1] & self.papyrus[2:, 1:-1] & self.papyrus[1:-1, :-2] & self.papyrus[1:-1, 2:]
        self.out = self._fewest(number[self.papyrus & ~inner], min_only=True)[0]

    def _fewest(self, start, **options) -> np.ndarray:
        """Fewest windings crossed on the way to every cell from each of the starts, or from the nearest of them."""
        found = dijkstra(self.ways, directed=False, indices=start, **options).reshape(-1, *self.papyrus.shape).astype(np.float32)
        return np.where(np.isfinite(found), found, 1e3)

    def places(self) -> np.ndarray:
        """Places deep inside the scroll, evenly spread, and the deepest [n, 2]."""
        deep = np.where(self.papyrus, self.out, 0)
        inside = deep > 0.4 * deep.max()
        step = max(3, int(np.sqrt(inside.sum() / PLACES)))
        grid = np.mgrid[step // 2 : deep.shape[0] : step, step // 2 : deep.shape[1] : step].reshape(2, -1).T
        return np.r_[grid[inside[tuple(grid.T)]], [np.unravel_index(deep.argmax(), deep.shape)]]

    def begun_at(self, places: np.ndarray) -> list[tuple[float, np.ndarray, np.ndarray]]:
        """For every place taken as the middle: how well the numbers fit, the numbers, and where they are lowest."""
        cells = np.argwhere(self.papyrus)
        start = np.stack([cells[((cells - p) ** 2).sum(1).argmin()] for p in places])
        found = []
        for away in self._fewest(start @ [self.papyrus.shape[1], 1]):
            share = np.where(self.papyrus, away / np.maximum(away + self.out, 1e-6), 1)
            numbers, fit = self.slopes.numbers(gaussian_filter(share, 1.5))
            middle = lowest(numbers, self.papyrus)
            found.append((float(fit), numbers - numbers[middle], np.array(middle, float)))
        return found


def radius(papyrus: np.ndarray) -> float:
    return float(np.sqrt(papyrus.sum() / (2 * np.pi)))


def lowest(numbers: np.ndarray, papyrus: np.ndarray) -> tuple[int, int]:
    inside = gaussian_filter(papyrus.astype(np.float32), 1) > 0.5
    return np.unravel_index(np.where(inside, gaussian_filter(numbers, 1), np.inf).argmin(), numbers.shape)


def without_leaps(planes: list[list[tuple]], heights: np.ndarray) -> list[tuple]:
    """One of the ways to number every plane, so that they fit well and the middle does not leap from plane to plane."""
    worse = lambda plane: (max(f for f, *_ in plane) - np.array([f for f, *_ in plane])) / WORSE
    price, back = worse(planes[0]), []
    for before, plane, gap in zip(planes, planes[1:], np.diff(heights)):
        far = np.linalg.norm(np.array([m for *_, m in plane])[:, None] - np.array([m for *_, m in before]), axis=-1)
        total = price + np.minimum((far / (0.4 * gap)) ** 2, 9)
        back.append(total.argmin(1))
        price = total.min(1) + worse(plane)
    chosen = [int(price.argmin())]
    for b in back[::-1]:
        chosen.append(int(b[chosen[-1]]))
    return [plane[i] for plane, i in zip(planes, chosen[::-1])]


def number_windings(y: np.ndarray, x: np.ndarray, cell: float, middle: np.ndarray | None = None, log=None) -> Windings:
    """y, x: slopes in windings per cell, up to their common sign (see `read_slopes`); middle: z, y, x of points on the middle
    line of the scroll, in voxels, from low to high, if it is known."""
    papyrus = np.hypot(y, x) > 0
    share = papyrus.mean((1, 2))
    live = np.flatnonzero(share > 0.1 * np.median(share[share > 0]))
    heights = np.unique(np.linspace(live[0] + 1, live[-1] - 1, max(2, round(np.ptp(live) / APART))).astype(int))
    planes = []
    for z in heights:
        plane = Plane(y[z], x[z])
        at = (z + 0.5) * cell - 0.5
        known = middle is not None and middle[0, 0] <= at <= middle[-1, 0]
        planes.append(plane.begun_at([[(np.interp(at, middle[:, 0], middle[:, k]) + 0.5) / cell - 0.5 for k in (1, 2)]] if known else plane.places()))
    chosen = without_leaps(planes, heights)
    if log:
        log(f"which way is out: settled in {len(heights)} planes, the numbers fit to {np.median([f for f, *_ in chosen]):.3f}")
    rough = np.zeros(y.shape, np.float32)
    for z in range(len(y)):
        i = int(np.clip(np.searchsorted(heights, z) - 1, 0, len(heights) - 2))
        f = np.clip((z - heights[i]) / (heights[i + 1] - heights[i]), 0, 1)
        rough[z] = (1 - f) * chosen[i][1] + f * chosen[i + 1][1]
    numbers, fit = Slopes(y, x, np.median([radius(p) for p in papyrus[live]])).numbers(gaussian_filter(rough, (3, 1, 1)))
    for z in range(1, len(numbers)):
        numbers[z] += further(numbers[z - 1], numbers[z], papyrus[z - 1] & papyrus[z])
    return Windings(numbers - np.median([numbers[z][lowest(numbers[z], papyrus[z])] for z in live]), papyrus, fit, cell)


def further(before: np.ndarray, numbers: np.ndarray, where: np.ndarray) -> float:
    """What the numbers of a plane lack against those of the plane before. A sheet keeps its number from height to height,
    but the whole scroll may lean, which moves all of them to the side."""
    if where.sum() < 10:
        return 0.0
    lean = np.stack([np.gradient(numbers, axis=0)[where], np.gradient(numbers, axis=1)[where], np.ones(where.sum())], -1)
    lack = (before - numbers)[where]
    weight = np.ones(len(lack))
    for _ in range(3):
        found = np.linalg.lstsq(lean * weight[:, None], lack * weight, rcond=None)[0]
        weight = 1 / (1 + ((lack - lean @ found) / 0.2) ** 2)
    return float(found[2])
