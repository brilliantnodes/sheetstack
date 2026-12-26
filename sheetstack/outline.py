"""The scroll as a whole, read off the numbers of all its windings: the middle line, the outermost winding, and how many
windings lie between them. The spiral fit cannot do without the first, and has to be told the others."""
from __future__ import annotations

from dataclasses import dataclass
from threading import Lock

import numpy as np
from scipy.ndimage import binary_fill_holes, distance_transform_edt, gaussian_filter, gaussian_filter1d, median_filter

from .start import EVERY, Window, around
from .volume import Volume
from .windings import Windings

MARKS = 100  # voxels between the points of the middle line
CALM = 100.0  # voxels: the middle line is smoothed over this distance
LEFT = 0.25  # the outermost winding is the last one of which so much is still there: the fit leaves out all that lies beyond
GONE = 2  # in places where no more windings than this are gone, the outermost one is carried on


@dataclass
class Outline:
    middle: np.ndarray  # z, y, x of points on the middle line, from low to high, in voxels of the prediction
    count: int  # number of the outermost winding, counted from the middle
    shell: np.ndarray  # points along it [rows, columns, 3], once around the scroll
    there: np.ndarray  # where it is still there, or can be carried on [rows, columns]
    reach: float  # how far from the middle line the scroll goes, in voxels
    pitch: float  # how far the windings lie apart, seen from the middle, in voxels


def scanned(scan: Volume, coarser: float, windings: Windings) -> np.ndarray:
    """The cells that belong to the scroll: around it the public scans are 0. coarser: voxels of the prediction along one of
    the scan's. The scan is read whole, so give a coarse copy."""
    each = max(1, round(windings.cell / coarser))
    filled, lock = np.zeros(windings.numbers.shape, np.int32), Lock()  # voxels of the scan that are not 0, in every cell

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

    list(scan.pool.map(look, np.ndindex(*(-(-scan.shape // scan.chunk)))))
    return filled > each**3 / 2


def with_rim(windings: Windings, count: int) -> Windings:
    """The scroll with GONE more windings around it. They lie as far apart as the last ten before number `count`, and count
    on from whatever is outermost in a place."""
    numbers, papyrus = windings.numbers.copy(), windings.papyrus.copy()
    steep = np.hypot(*np.gradient(numbers, axis=(1, 2)))
    each = np.median(steep[papyrus & (numbers > count - 10)])  # windings along a cell
    for number, there in zip(numbers, papyrus):
        if there.any():
            far, (y, x) = distance_transform_edt(~binary_fill_holes(there), return_indices=True)
            out = far > 0
            number[out] = number[y[out], x[out]] + far[out] * each
            there |= out & (far * each < GONE + 1)  # one more, as a line needs something beyond it
    return Windings(numbers, papyrus, windings.fit, windings.cell)


def share(window: Window, number: int) -> np.ndarray:
    """How much of a winding is there, at every height of a window."""
    lines = (around(level, float(number), *middle) for level, middle in zip(window.levels, window.middles))
    return np.array([beyond.mean() if len(points) > 8 else 0 for points, beyond in lines])


def outline(windings: Windings, inside: np.ndarray | None = None) -> Outline:
    """inside: the cells that belong to the scroll, if that is known; the maps go on a little around it."""
    if inside is not None:
        windings = Windings(windings.numbers, windings.papyrus & inside, windings.fit, windings.cell)
    whole = np.flatnonzero((windings.fit > 0.5) & windings.papyrus.any((1, 2)))
    heights = windings.voxels(np.arange(whole[0], whole[-1] + 1))
    window = Window(windings, heights)
    y, x = (gaussian_filter1d(median_filter(a, 9, mode="nearest").astype(float), CALM / windings.cell, mode="nearest") for a in np.transpose(window.middles))
    line = np.stack([window.at, windings.voxels(y), windings.voxels(x)], -1)

    count = int(max(np.max(level[np.isfinite(level)]) for level in window.levels))
    while count > 2 and share(window, count).mean() < LEFT:
        count -= 1
    rim = with_rim(windings, count)
    has = np.flatnonzero(share(Window(rim, heights), count) > 0)
    run = max(np.split(has, np.flatnonzero(np.diff(has) > 1) + 1), key=len)
    shell, there = Window(rim, np.arange(window.at[run[0]], window.at[run[-1]], EVERY)).surface(count)
    there = gaussian_filter(there.astype(np.float32), 2, mode=("nearest", "wrap")) > 0.5
    far = [np.hypot(*(np.argwhere(papyrus) - middle).T).max(initial=0) for papyrus, middle in zip(windings.papyrus[whole[0] :], window.middles)]
    off = [q - np.interp(shell[..., 0], line[:, 0], line[:, k]) for k, q in ((1, shell[..., 1]), (2, shell[..., 2]))]
    pitch = float(np.median(np.hypot(*off)[there])) / count
    return Outline(line[:: max(1, round(MARKS / windings.cell))], count, shell, there, float(np.percentile(far, 98)) * windings.cell, pitch)
