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

Then the numbers of all heights are found at once. The maps know much better which way the sheets run and lean than how
many of them there are, and a number should stay on its sheet. So a slope along the sheets, on the way around the scroll or
upwards, counts ten times as much as one that is not what the density says across them.
"""
from __future__ import annotations

import threading
from dataclasses import dataclass, replace

import numba as nb
import numpy as np
from scipy.fft import dctn, idctn
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra

from .counting import sheets_per_voxel
from .volume import Volume

CELLS = 250  # about so many cells across the scan
STEPS = ((0, 1), (1, 0), (1, 1), (1, -1), (1, 2), (2, 1), (1, -2), (2, -1), (1, 3), (3, 1), (1, -3), (3, -1), (2, 3), (3, 2), (2, -3), (3, -2))
ALONG = 0.05  # going along a sheet costs this share of what going across it costs
STRICT = 10.0  # so many times as much a slope along the sheets counts
OUTSIDE = 1e-3  # what a cell without papyrus counts
CLOSE = 1e-5  # the numbers are found when so little is left to gain, against the sum of all slopes squared
TAKEN = 0.9  # that much of the slope across the sheets is left, as their directions are never exact; measured in six scrolls
SMOOTH = 0.05  # of the scroll's radius: the numbers are smoothed this much before signs are read off them
APART = 12  # cells between the planes in which the signs are settled
PLACES = 36  # so many places are tried as the middle of a plane
COARSER = 0.5  # what a copy that is twice as coarse counts against a cell of which something is known
INNER = 2.0  # turns at the inner end of a strip of papyrus, by which it is told how many there are further in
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


@nb.njit(nogil=True, cache=True)
def _sums(density, x, y, sheets, first, each, cells):
    """Adds up what the maps say in one block, for every cell of `each` voxels [5, z, y, x]: sheets crossed in the plane, the
    same times the cosine and the sine of twice their angle, and the products of their lean with their direction. Neither
    twice an angle nor such a product depends on the sign of a direction. first: place of the block in the first cell."""
    for i in range(density.shape[0]):
        for j in range(density.shape[1]):
            for k in range(density.shape[2]):
                if density[i, j, k] == 0 or (x[i, j, k] == 0 and y[i, j, k] == 0):
                    continue
                a, b = (x[i, j, k] - 128.0) / 127, (y[i, j, k] - 128.0) / 127
                flat = np.sqrt(a * a + b * b)
                crossed = sheets[density[i, j, k]]
                up = crossed * np.sqrt(max(1 - flat * flat, 0.0))
                a, b = a / max(flat, 1e-6), b / max(flat, 1e-6)
                p, q, s = (first[0] + i) // each, (first[1] + j) // each, (first[2] + k) // each
                cells[0, p, q, s] += crossed * flat
                cells[1, p, q, s] += crossed * flat * (a * a - b * b)
                cells[2, p, q, s] += crossed * flat * 2 * a * b
                cells[3, p, q, s] += up * a
                cells[4, p, q, s] += up * b


def read_slopes(density: Volume, across: tuple[Volume, Volume], coarser: float, voxel_um: float) -> tuple[np.ndarray, float]:
    """Windings per cell along z, y and x, up to their common sign [3, z, y, x], and the voxels of the prediction along a
    cell. across: x and y of the direction across the sheets, 1 to 255 for -1 to 1. It has the length 1 and points upwards,
    so what is missing to 1 is its part along z. coarser: voxels of the prediction along one of the maps'; voxel_um: their
    size. The maps are read whole, so give the coarsest copy."""
    each = max(1, round(density.shape[1] / CELLS))
    shape = density.shape // each
    sums, lock = np.zeros((5, *shape), np.float32), threading.Lock()
    sheets = sheets_per_voxel(np.arange(256) / 1000, voxel_um).astype(np.float32)

    def add(index):
        block = [v._chunk(index) for v in (density, *across)]
        if any(b is None for b in block):
            return
        corner = np.array(index) * density.chunk
        low, high = corner // each, np.minimum((corner + density.chunk - 1) // each + 1, shape)
        if (low >= high).any():
            return
        cells = np.zeros((5, *((corner + density.chunk - 1) // each + 1 - low)))
        _sums(*block, sheets, corner - low * each, each, cells)
        with lock:
            sums[(slice(None), *map(slice, low, high))] += cells[(slice(None), *map(slice, high - low))]

    list(density.pool.map(add, np.ndindex(*(-(-density.shape // density.chunk)))))
    angle = np.arctan2(sums[2], sums[1]) / 2
    x, y = np.cos(angle), np.sin(angle)
    return np.stack([sums[3] * x + sums[4] * y, sums[0] * y, sums[0] * x]) * (coarser / each**2), each * coarser


def frequencies(n: int) -> np.ndarray:
    """What the second differences of the cosine waves of a transform are, against the waves themselves."""
    return (2 - 2 * np.cos(np.pi * np.arange(n) / n)).astype(np.float32)


def squares(waves: list[np.ndarray]) -> np.ndarray:
    total = sum(w.reshape([-1 if i == axis else 1 for i in range(len(waves))]) for axis, w in enumerate(waves))
    total.flat[0] = np.inf  # the mean is free
    return total


class Slopes:
    """Slopes of the numbers along y and x, up to their common sign, in one plane [y, x], or in all of them [z, y, x] and
    along z too."""

    def __init__(self, y: np.ndarray, x: np.ndarray, radius: float, z: np.ndarray | None = None):
        self.y, self.x, self.z, self.radius = y, x, z, radius
        self.waves = [frequencies(n) for n in y.shape]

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
        if self.z is not None:
            a = signs * self.z
            a = (a[1:] + a[:-1]) / 2
            flow[:-1] += a
            flow[1:] -= a
        waves = dctn(flow, norm="ortho", overwrite_x=True)
        waves /= -squares(self.waves)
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


@nb.njit(parallel=True, cache=True)
def _pull(numbers, out, across, asked, strict, share):
    """How the sum of squares changes with the number of every cell. across: the direction in which the numbers grow [3, z,
    y, x]; asked: how much they should grow, times share, 0 where there is no papyrus; strict: what a slope along the sheets
    counts."""
    depth, height, width = numbers.shape
    out[:] = 0
    for turn in range(3):  # planes three apart do not pull at the same cells
        for third in nb.prange(depth // 3 + 1):
            z = 1 + turn + 3 * third
            if z > depth - 2:
                continue
            for y in range(1, height - 1):
                for x in range(1, width - 1):
                    weight = 1.0 if asked[z, y, x] > 0 else OUTSIDE
                    more = weight * (strict[z, y, x] - 1)
                    here = numbers[z, y, x]
                    a, b, c = across[0, z, y, x], across[1, z, y, x], across[2, z, y, x]
                    up, down = numbers[z + 1, y, x] - here, here - numbers[z - 1, y, x]
                    south, north = numbers[z, y + 1, x] - here, here - numbers[z, y - 1, x]
                    east, west = numbers[z, y, x + 1] - here, here - numbers[z, y, x - 1]
                    grows = (a * (up + down) + b * (south + north) + c * (east + west)) / 2
                    rest = more * grows + weight * share * asked[z, y, x]
                    k, q = weight + more * (1 - a * a), more * a * a * (up + down) / 2 - a * rest
                    out[z + 1, y, x] += (k * up + q) / 2
                    out[z - 1, y, x] -= (k * down + q) / 2
                    middle = k * (down - up)
                    k, q = weight + more * (1 - b * b), more * b * b * (south + north) / 2 - b * rest
                    out[z, y + 1, x] += (k * south + q) / 2
                    out[z, y - 1, x] -= (k * north + q) / 2
                    middle += k * (north - south)
                    k, q = weight + more * (1 - c * c), more * c * c * (east + west) / 2 - c * rest
                    out[z, y, x + 1] += (k * east + q) / 2
                    out[z, y, x - 1] -= (k * west + q) / 2
                    out[z, y, x] += (middle + k * (west - east)) / 2


def along_sheets(numbers: np.ndarray, slopes: np.ndarray, strict: np.ndarray, rounds: int = 30) -> np.ndarray:
    """The numbers that change least along the sheets and grow across them as the slopes say [3, z, y, x], begun with others.
    The slopes are used up.
    Conjugate gradients; were all cells alike, cosine transforms would give the answer at once, so they show the way."""
    asked = np.sqrt((slopes**2).sum(0))
    papyrus = asked > 0
    across = np.divide(slopes, np.maximum(asked, 1e-9), out=slopes)  # in place: with all cells of a scroll memory is short
    even = squares([frequencies(n) for n in asked.shape]) * float(papyrus.mean() * (1 + 2 * strict[papyrus].mean()) / 3)
    cores = nb.get_num_threads()
    guess = lambda a: idctn(dctn(a, norm="ortho", workers=cores) / even, norm="ortho", workers=cores)
    numbers, pull = numbers.copy(), np.empty_like(numbers)
    _pull(numbers, pull, across, asked, strict, 1.0)
    left = -pull
    way = guess(left)
    gain, enough = float(np.vdot(left, way)), CLOSE * float(np.vdot(asked, asked))
    for _ in range(rounds):
        _pull(way, pull, across, asked, strict, 0.0)
        far = np.float32(gain / float(np.vdot(way, pull)))
        numbers += far * way
        left -= far * pull
        step = guess(left)
        before, gain = gain, float(np.vdot(left, step))
        if gain < enough:
            break
        way = step + np.float32(gain / before) * way
    return numbers


def in_order(y: np.ndarray, x: np.ndarray) -> np.ndarray:
    """How well the directions of neighbouring cells agree, 0 to 1."""
    size = np.maximum(np.hypot(y, x), 1e-9)
    around = [gaussian_filter(a, 1) for a in ((x * x - y * y) / size, 2 * x * y / size, size)]
    return np.hypot(*around[:2]) / np.maximum(around[2], 1e-6)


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


def number_windings(slopes: np.ndarray, cell: float, middle: np.ndarray | None = None, log=None) -> Windings:
    """slopes: windings per cell along z, y and x, up to their common sign (see `read_slopes`); middle: z, y, x of points on
    the middle line of the scroll, in voxels, from low to high, if it is known."""
    up, y, x = slopes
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
    fitted = Slopes(y, x, np.median([radius(p) for p in papyrus[live]]), up)
    rough = gaussian_filter(rough, (3, 1, 1))
    numbers, fit = fitted.numbers(rough)
    del rough, planes, chosen
    strict = 1 + (STRICT - 1) * in_order(y, x) ** 4  # where sheets are in disorder, nobody knows what is along them
    around = tuple(slice(max(k[0] - 4, 0), k[-1] + 5) for k in (np.flatnonzero(papyrus.any(a)) for a in ((1, 2), (0, 2), (0, 1))))
    for _ in range(2):
        signs = fitted.outwards(gaussian_filter(numbers, 1))[around]
        numbers[around] = along_sheets(numbers[around], signs * slopes[(slice(None), *around)], strict[around])
    numbers /= TAKEN
    return Windings(numbers - np.median([numbers[z][lowest(numbers[z], papyrus[z])] for z in live]), papyrus, fit, cell)


def steepness(windings: Windings) -> float:
    """How many windings there are along a cell, on average."""
    return float(np.hypot(*np.gradient(windings.numbers, axis=(1, 2)))[windings.papyrus].mean())


def halved(a: np.ndarray) -> np.ndarray:
    """Sums over blocks of 2 x 2 x 2 cells."""
    a = np.pad(a, [(0, n % 2) for n in a.shape])
    return a.reshape([k for n in a.shape for k in (n // 2, 2)]).sum((1, 3, 5))


def doubled(a: np.ndarray, shape: tuple[int, ...]) -> np.ndarray:
    """What is known of blocks of 2 x 2 x 2 cells, for all cells: straight lines between the middles of the blocks."""
    for axis, (few, many) in enumerate(zip(a.shape, shape)):
        at = np.clip((np.arange(many) + 0.5) / 2 - 0.5, 0, few - 1)
        low = at.astype(int)
        share = (at - low).astype(np.float32).reshape([-1 if k == axis else 1 for k in range(len(shape))])
        a = np.take(a, low, axis) * (1 - share) + np.take(a, np.minimum(low + 1, few - 1), axis) * share
    return a


def carried_over(values: np.ndarray, known: np.ndarray) -> np.ndarray:
    """Values that are known in some places only, for all others too: they are taken from coarser and coarser copies, each of
    which has fewer holes. values: 0 where nothing is known; known: 1 where something is, otherwise 0."""
    if max(values.shape) <= 2:
        return np.full(values.shape, values.sum() / max(known.sum(), 1), np.float32)
    return (values + COARSER * doubled(carried_over(halved(values), halved(known)), values.shape)) / (known + COARSER)


def corrected(windings: Windings, strip: np.ndarray) -> Windings:
    """The windings with the numbers that the sheets give them. The maps know well which way the sheets run, but not so well
    how many there are, and so their numbers may be some turns too high at one end of the scroll and too low at the other.
    How much they are off shows wherever a turn is known, and is carried over to all places in between.
    strip: z, y, x of places on one strip of papyrus, in voxels, and the turn that each of them is on, counted from the inner
    end of the strip [n, 4]. How many turns there are further in, the maps have to say."""
    if not len(strip):
        return windings
    cells = windings.cells(strip[:, :3])
    more = strip[:, 3] - map_coordinates(windings.numbers, cells.T, order=1, mode="nearest")
    more += max(round(float(np.median(-more[strip[:, 3] < strip[:, 3].min() + INNER]))), 0)
    values, known = np.zeros((2, *windings.numbers.shape), np.float32)
    cell = np.clip(np.round(cells).astype(int), 0, np.array(values.shape) - 1)
    cell, which = np.unique(np.ravel_multi_index(cell.T, values.shape), return_inverse=True)
    values.flat[cell], known.flat[cell] = np.bincount(which, more) / np.bincount(which), 1
    return replace(windings, numbers=windings.numbers + carried_over(values, known))
