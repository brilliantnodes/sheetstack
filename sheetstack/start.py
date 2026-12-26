"""Rough surfaces for places where there are none, from the density and direction maps of a scroll alone.

First all windings of the scroll are numbered (see windings.py). A surface is drawn where the number is N: in every plane
across the scroll the line around everything below N, and from plane to plane these lines are matched point by point. No
single sheet is looked at, so on its way around the scroll such a surface slips over a sheet or two, but it runs along
them, also where a scroll is squashed, and that is all that sheetstack needs to begin with.

    sheetstack-start rough/PHerc0332 --scroll PHerc0332 --height 16000 --turn 15 25 35
    sheetstack rough/PHerc0332/* sheets/PHerc0332 --scroll PHerc0332

The maps know well which way the sheets run, but not so well how many there are. The sheets that sheetstack found around
such surfaces tell that much better, and with their help a second round draws surfaces that keep to one turn.

    sheetstack-start rough/PHerc0332 --scroll PHerc0332 --found sheets/PHerc0332
"""
from __future__ import annotations

import argparse
import heapq
import json
import os
from dataclasses import replace
from itertools import product
from string import ascii_lowercase
from threading import Lock

import numba as nb
import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d, label
from scipy.spatial import cKDTree

from .opendata import BUCKET, Addresses, coarsest, find, inside, middle_of, told
from .surface import write_tifxyz
from .turns import CLEAR, WAYS, count_turns, longest_strip, read
from .volume import Volume
from .windings import Windings, corrected, lowest, number_windings, read_slopes

EVERY = 20  # voxels between the points of the surfaces
CALM = 30.0  # voxels: the lines are smoothed over this distance
INNERMOST = 5  # turn; inside it the scroll is wound too tightly for the maps
FINE = 4  # places looked at along a line for every point of the line before


def middle_line(text: str, finer: int = 1) -> np.ndarray:
    """The control points of an umbilicus file -> z, y, x in voxels of the prediction, from low to high."""
    points = np.array([[p[k] for k in "zyx"] for p in json.loads(text)["control_points"]], float)
    return (points[np.argsort(points[:, 0])] + 0.5) / finer - 0.5


@nb.njit(cache=True)
def flooded(numbers, outside, y, x):
    """Water rises from the middle (y, x): the level at which it reaches every cell. So no line around the middle has
    islands, and cells outside are never reached."""
    height, width = numbers.shape
    level = np.full((height, width), np.inf)
    done = np.zeros((height, width), nb.boolean)
    level[y, x] = numbers[y, x]
    front = [(level[y, x], y, x)]
    while front:
        now, y, x = heapq.heappop(front)
        if done[y, x]:
            continue
        done[y, x] = True
        for p in range(max(y - 1, 0), min(y + 2, height)):
            for q in range(max(x - 1, 0), min(x + 2, width)):
                then = max(now, numbers[p, q])
                if not done[p, q] and not outside[p, q] and then < level[p, q]:
                    level[p, q] = then
                    heapq.heappush(front, (then, p, q))
    return level


@nb.njit(cache=True)
def around(level, number, y, x):
    """The line around all cells below a number, once around the middle (y, x) -> points, and whether there is papyrus
    beyond each of them."""
    height, width = level.shape
    points, beyond = [(0.0, 0.0)][:0], [True][:0]
    below = lambda a, b: 0 <= a < height and 0 <= b < width and level[a, b] < number
    first = 0
    while first < x and not below(y, first):
        first += 1
    if first == x:
        return np.zeros((0, 2)), np.zeros(0, nb.boolean)
    y0, x0 = y, x = y, first
    dy, dx = 0, -1  # from the cell inside the line to the one outside
    for _ in range(4 * height * width):
        p, q = y + dy, x + dx
        out = level[p, q] if 0 <= p < height and 0 <= q < width else np.inf
        share = min(max((number - level[y, x]) / (out - level[y, x]), 0.02), 0.98) if np.isfinite(out) else 0.5
        points.append((y + share * dy, x + share * dx))
        beyond.append(np.isfinite(out))
        along, across = dx, -dy
        if below(p + along, q + across):
            y, x, dy, dx = p + along, q + across, -along, -across
        elif below(y + along, x + across):
            y, x = y + along, x + across
        else:
            dy, dx = along, across
        if y == y0 and x == x0 and dy == 0 and dx == -1:
            break
    return np.array(points), np.array(beyond)


def evenly(line: np.ndarray, beyond: np.ndarray, count: int, calm: float) -> tuple[np.ndarray, np.ndarray]:
    """A closed line as so many evenly spaced points, smoothed over the length `calm`."""
    line, beyond = np.r_[line, line[:1]], np.r_[beyond, beyond[:1]].astype(float)
    long = np.r_[0, np.cumsum(np.linalg.norm(np.diff(line, axis=0), axis=1))]
    at = np.arange(count) * long[-1] / count
    points = np.stack([np.interp(at, long, line[:, k]) for k in (0, 1)], -1)
    return gaussian_filter1d(points, calm * count / long[-1], axis=0, mode="wrap"), np.interp(at, long, beyond) > 0.5


def outwards(line: np.ndarray) -> np.ndarray:
    along = np.roll(line, -1, 0) - np.roll(line, 1, 0)
    return np.stack([along[:, 1], -along[:, 0]], -1) / np.maximum(np.linalg.norm(along, axis=1, keepdims=True), 1e-9)


def matched(line: np.ndarray, beyond: np.ndarray, before: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The points of a closed line that lie next to those of the line in the plane before, with nearly even steps."""
    n, m = len(line), len(before)
    signs = lambda a: np.c_[a, 5 * outwards(a)]  # folds that touch are told apart by where they face
    even = np.arange(m) * n / m
    off = np.unwrap(cKDTree(signs(line)).query(signs(before))[1] - even, period=n)
    off -= n * np.round(np.median(off) / n)
    off = np.median([np.roll(off, k) for k in range(-4, 5)], axis=0)
    off = gaussian_filter1d(off, 6, mode="wrap")
    at = np.maximum.accumulate(even + 0.9 * off + 0.1 * off.mean())
    points = np.stack([np.interp(at % n, np.arange(n + 1), np.r_[line[:, k], line[:1, k]]) for k in (0, 1)], -1)
    return points, beyond[np.round(at).astype(int) % n]


class Window:
    """The planes between two heights, ready for surfaces to be drawn in."""

    def __init__(self, windings: Windings, heights: np.ndarray):
        first, last = np.floor(windings.cells(heights[0])), np.ceil(windings.cells(heights[-1]))
        planes = np.arange(max(int(first), 0), min(int(last), len(windings.numbers) - 1) + 1)
        near = slice(max(planes[0] - 3, 0), planes[-1] + 4)
        numbers = gaussian_filter(windings.numbers[near], (1, 1.2, 1.2))[planes - near.start]
        self.cell, self.heights, self.at = windings.cell, heights, windings.voxels(planes)
        self.levels, self.middles = [], []
        for number, papyrus in zip(numbers, windings.papyrus[planes]):
            empty = label(gaussian_filter(papyrus.astype(np.float32), 1) < 0.5)[0]
            edge = np.unique(np.r_[empty[0], empty[-1], empty[:, 0], empty[:, -1]])
            middle = lowest(number, papyrus)
            self.middles.append(middle)
            self.levels.append(flooded(number.astype(np.float64), np.isin(empty, edge[edge > 0]), *middle).astype(np.float32))
        self.most = np.median([a[np.isfinite(a)].max() for a in self.levels])

    def surface(self, number: float, overlap: float = 0) -> tuple[np.ndarray, np.ndarray] | None:
        """Where the winding has this number, once around the scroll and so many voxels further -> points, mask; or
        nothing, if less than a tenth of the way around goes along papyrus on both sides."""
        lines = [around(level, float(number), *middle) for level, middle in zip(self.levels, self.middles)]
        if min(len(points) for points, _ in lines) < 8:
            return None
        base, calm = len(lines) // 2, CALM / self.cell
        length = lambda a: np.linalg.norm(a - np.roll(a, 1, 0), axis=1).sum() * self.cell
        count = max(16, round(length(evenly(*lines[base], 256, calm)[0]) / EVERY))
        rows = {base: evenly(*lines[base], count, calm)}
        for i in (*range(base + 1, len(lines)), *range(base - 1, -1, -1)):
            rows[i] = matched(*evenly(*lines[i], FINE * count, calm), rows[i - 1 if i > base else i + 1][0])
        points = gaussian_filter1d(np.stack([rows[i][0] for i in range(len(lines))]), calm, axis=0, mode="nearest")
        known = np.stack([rows[i][1] for i in range(len(lines))])
        if known.mean() < 0.1:
            return None
        row = np.interp(self.heights, self.at, np.arange(len(self.at)))
        low = np.minimum(row.astype(int), len(self.at) - 2)
        column = np.arange(count + round(overlap / EVERY)) % count
        points = points[low] + (row - low)[:, None, None] * (points[low + 1] - points[low])
        places = (points[:, column] + 0.5) * self.cell - 0.5
        height = np.broadcast_to(self.heights[:, None, None], (len(self.heights), len(column), 1))
        return np.concatenate([height, places], -1), (known[low] & known[low + 1])[:, column]


def in_parts(points: np.ndarray, mask: np.ndarray, overlap: int, longest: float) -> list[tuple[np.ndarray, np.ndarray]]:
    """A surface that goes once around the scroll and `overlap` columns further, cut into parts of at most `longest` columns,
    each of which goes on over so many columns of the next one."""
    once = points.shape[1] - overlap
    edges = np.round(np.linspace(0, once, max(int(np.ceil(once / longest)), 1) + 1)).astype(int)
    return [(points[:, a : b + overlap], mask[:, a : b + overlap]) for a, b in zip(edges, edges[1:])]


def number_scroll(scroll: str, maps: Addresses, text: str | None = None) -> Windings:
    """All windings of a scroll in the public data, numbered. text: an umbilicus file; without one the newest public one is
    taken, and if there is none, the middle is looked for."""
    density, across, coarser = coarsest(maps)
    text = text or middle_of(scroll, maps)
    slopes = read_slopes(Volume(density), [Volume(v) for v in across], coarser, maps.voxel_um)
    return number_windings(*slopes, middle_line(text, maps.finer) if text else None, log=print)


def strip_of(folder: str, way: str | None) -> np.ndarray:
    """What the stacks in a folder tell about the turns of their scroll: places on their longest strip of papyrus, and the
    turns that they are on, see `corrected`. way: "CW" or "ACW", if it is known which way the scroll winds outwards."""
    sheets = read(folder)
    if not sheets:
        raise ValueError(f"no sheets in {folder}")
    sheets, _, count = count_turns(sheets, WAYS.get(way, 0))
    if not (way or count.lead >= CLEAR):
        raise ValueError(f"neither the public catalogue nor the sheets in {folder} tell which way the scroll winds outwards: give --outwards")
    return longest_strip(sheets, count)


def coarse_copy(levels: list[int], cell: float) -> int:
    """The coarsest copy of a scan of which whole voxels make up a cell. cell: voxels of the full scan along it."""
    return max(n for n in levels if cell % 2**n == 0)


def scanned(scan: Volume, coarser: float, windings: Windings, planes: slice = slice(None)) -> np.ndarray:
    """The cells that belong to the scroll: around it the public scans are 0. coarser: voxels of the prediction along one of
    the scan's; planes: those that matter, in cells. All of the scan there is read, so give a coarse copy."""
    each = max(1, round(windings.cell / coarser))
    filled, lock = np.zeros(windings.numbers.shape, np.int32), Lock()  # voxels of the scan that are not 0, in every cell
    first, last, _ = planes.indices(len(filled))

    def look(index):
        block = scan._chunk(index)
        if block is not None:
            part, place = (block > 0).astype(np.int32), []
            for axis, n in enumerate(block.shape):  # a cell may lie in two blocks
                cell = (index[axis] * scan.chunk[axis] + np.arange(n)) // each
                part = np.add.reduceat(part, np.flatnonzero(np.diff(cell, prepend=-1)), axis)
                place.append(slice(cell[0], cell[-1] + 1))
            with lock:
                view = filled[tuple(place)]
                view += part[tuple(map(slice, view.shape))]

    blocks, tall = -(-scan.shape // scan.chunk), scan.chunk[0]
    list(scan.pool.map(look, (index for index in np.ndindex(*blocks) if (index[0] + 1) * tall > first * each and index[0] * tall < last * each)))
    return filled > each**3 / 2


def within_scan(windings: Windings, maps: Addresses, heights: tuple[float, float] | None = None) -> Windings:
    """The windings without what does not belong to the scroll: the maps go on a little around it. heights: only what lies
    between them is needed, in voxels."""
    folder = maps.scan.rsplit("/", 1)[0]
    level = coarse_copy([int(name) for name in inside(folder[len(BUCKET) :] + "/") if name.isdigit()], windings.cell * maps.finer)
    planes = slice(*(int(k) for k in np.clip(windings.cells(np.array(heights)) + (-4, 5), 0, len(windings.numbers)))) if heights else slice(None)
    return replace(windings, papyrus=windings.papyrus & scanned(Volume(f"{folder}/{level}"), 2**level / maps.finer, windings, planes))


def main():
    p = argparse.ArgumentParser(prog="sheetstack-start", description="Rough surfaces from the density and direction maps of a scroll, for places where there are none.")
    p.add_argument("out", help="folder for the surfaces")
    p.add_argument("--scroll", help="for example PHerc0332: the maps are looked up in the public data, and the middle line, if there is one")
    p.add_argument("--scan", help="number of the scan, if the scroll has several")
    p.add_argument("--density", help="or your own maps, each one level of a Zarr v2 array. Windings per voxel, times 1000 (lasagna grad_mag)")
    p.add_argument("--across", nargs=2, metavar=("NX", "NY"), help="x and y of the direction across the sheets (lasagna nx and ny)")
    p.add_argument("--voxel-um", type=float, help="voxel size of the prediction in micrometres, for your own maps")
    p.add_argument("--coarser", type=float, default=16, help="voxels of the prediction along one voxel of your maps (default 16)")
    p.add_argument("--middle", help="middle line of the scroll, as an umbilicus file (default: the newest public one; without one the tool finds it)")
    p.add_argument("--found", metavar="SHEETS", help="for a second round: folder with the stacks that sheetstack wrote for the first one, on the same scan. They tell how many windings there are, and where, so that the surfaces keep to one turn. These are named u, not t")
    p.add_argument("--outwards", choices=tuple(WAYS), help="with --found: which way the scroll winds outwards, as for sheetstack-join (default: as the public catalogue says, or else as the sheets tell)")
    p.add_argument("--surface-voxel-um", type=float, help="voxel size of the grid the surfaces are drawn on (default: that of the scan)")
    p.add_argument("--height", type=float, nargs="*", help="lower edges of the surfaces, in voxels of that grid (default: the whole scroll)")
    p.add_argument("--tall", type=float, default=800, help="height of a surface in voxels of the prediction (default 800)")
    p.add_argument("--turn", type=float, nargs="*", help="counted from the middle outwards (default: every third, so that the stacks of five sheets overlap)")
    p.add_argument("--longest", type=float, default=10.0, help="length of a surface, in cm: longer turns are drawn in parts that overlap, named a, b, c and so on, because sheetstack needs about 0.25 GB of memory for every cm (default 10)")
    p.add_argument("--overlap", type=float, default=200, help="so many voxels of the prediction a surface goes on after a full turn, so that pages close without a gap (default 200)")
    a = p.parse_args()
    text = None
    try:
        if bool(a.scroll) == bool(a.density):
            raise ValueError("give either --scroll or --density")
        if a.density and not (a.across and a.voxel_um):
            raise ValueError("--density needs --across and --voxel-um")
        if a.middle:
            with open(a.middle) as f:
                text = f.read()
        maps = find(a.scroll, a.scan) if a.scroll else Addresses("", a.voxel_um)
        strip = strip_of(a.found, a.outwards or told(maps.scan)) if a.found else None
        if a.scroll:
            windings = number_scroll(a.scroll, maps, text)
        else:
            slopes = read_slopes(Volume(a.density), [Volume(v) for v in a.across], a.coarser, a.voxel_um)
            windings = number_windings(*slopes, middle_line(text) if text else None, log=print)
        if a.found:
            windings = corrected(windings, strip)
    except (ValueError, OSError) as e:
        p.error(str(e))
    finer = round(maps.voxel_um / a.surface_voxel_um) if a.surface_voxel_um else maps.finer
    low, high = windings.voxels(np.flatnonzero(windings.fit > 0.5)[[0, -1]])
    starts = [(h + 0.5) / finer - 0.5 for h in a.height] if a.height else np.arange(low, high - a.tall, 0.75 * a.tall)
    if (maps.scan or "").startswith(BUCKET):
        windings = within_scan(windings, maps, (starts[0], starts[-1] + a.tall))
    for start in starts:
        window = Window(windings, np.arange(start, start + a.tall + 1, EVERY))
        for number in a.turn or np.arange(INNERMOST, window.most, 3):
            surface = window.surface(number, a.overlap)
            if surface is None:
                continue
            parts = in_parts(*surface, round(a.overlap / EVERY), a.longest * 1e4 / maps.voxel_um / EVERY)
            letters = product(ascii_lowercase, repeat=int(np.ceil(np.log(len(parts)) / np.log(26))))  # none for a whole turn
            for part, letter in zip(parts, map("".join, letters)):
                if part[1].mean() < 0.1:
                    continue
                name = f"z{round((start + 0.5) * finer - 0.5):05d}_{'u' if a.found else 't'}{number:03g}{letter}"
                meta = write_tifxyz(os.path.join(a.out, name), *part, (EVERY, EVERY), maps.voxel_um, finer, turn=float(number))
                print(f"{name}: {meta['area_cm2']:.1f} cm2", flush=True)


if __name__ == "__main__":
    main()
