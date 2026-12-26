"""Step 3: which parts of the sheets can be relied on.

Right places can be told from wrong ones: by how well the prediction and the phase map show the sheet in and around a
cell, and by how well it keeps to the steps that were measured from cell to cell. These signs are weighed as learned on 25
surfaces of four scrolls (see docs/tests.md) and give the chance that a cell is on the right sheet: the one most of its
surroundings are on, and exactly one sheet further than the sheet before. Places whose chance, averaged over the cells
next to them, is below a level are cut, and so are those where the surface is torn or folded over, and those that have no
fibres: around a scroll, predictions and maps take the wall of its container for a sheet. Small holes that this leaves
inside are filled again: a sheet that is right all around a hole is right in it. What is left falls into connected parts;
thin bridges between them are cut as well, small parts are dropped.
"""
from __future__ import annotations

import numpy as np
from scipy.ndimage import binary_dilation, binary_erosion, distance_transform_edt, gaussian_filter, label

from .stack import Stack
from .straighten import CELL
from .surface import STEP, cells, normals, spread, unit

# logarithm of the odds that a cell is right = weights x (prediction, phase, steps, 1), with and without a phase map
WEIGHTS = {3: (0.20, 1.49, -2.36, 2.15), 2: (0.74, -2.56, 2.95)}
LEVEL = 0.94  # the least chance of being right for what is called certain
FIBRES = 0.025  # the least fine contrast of papyrus: 9999 of 10000 good cells have more, the wall of a container has 0.015


def chance(stack: Stack) -> np.ndarray:
    """The chance that a cell of a sheet is on the right sheet [sheets, rows, columns]."""
    *weights, constant = WEIGHTS[stack.score.shape[1]]
    return 1 / (1 + np.exp(-(np.tensordot(weights, stack.score, (0, 1)) + constant)))


def contrast(flat: np.ndarray) -> np.ndarray:
    """The fine contrast of the scan along a sheet as a share of its brightness, per cell. Fibres give papyrus a lot."""
    seen, image = (flat > 0).astype(np.float32), flat.astype(np.float32)
    near = lambda a, width: gaussian_filter(a, width) / np.maximum(gaussian_filter(seen, width), 1e-3)
    fine = (image - near(image, 2.0)) * seen
    return cells(np.sqrt(near(fine**2, 4.0)) / np.maximum(near(image, 4.0), 8), CELL)


def without_fibres(flat: np.ndarray, margin: int = 3) -> np.ndarray:
    """The cells, with some around them, where what a sheet shows is too smooth for papyrus."""
    smooth = (contrast(flat) < FIBRES) & (cells((flat > 0).astype(np.float32), CELL) > 0.5)
    return binary_dilation(smooth, iterations=margin)


def stretch(points: np.ndarray, base: np.ndarray, shape: tuple[int, int]) -> tuple[np.ndarray, np.ndarray]:
    """Smallest and largest step between neighbouring points in and around each cell, in units of the usual one, counted
    in the direction of the same step of a base surface. Less than nothing: the sheet is folded over there, which happens
    on the inner side of a bend that is sharper than the sheet is far away."""
    h, w = shape
    low, high = np.full(points.shape[:2], np.inf), np.full(points.shape[:2], -np.inf)
    for axis in (0, 1):
        step = (np.diff(points, axis=axis) * unit(np.diff(base, axis=axis))).sum(-1) / STEP
        for k in (slice(None, -1), slice(1, None)):
            place = (k, slice(None)) if axis == 0 else (slice(None), k)
            low[place], high[place] = np.minimum(low[place], step), np.maximum(high[place], step)
    whole = lambda a: a[: h * CELL, : w * CELL].reshape(h, CELL, w, CELL)
    return whole(low).min((1, 3)), whole(high).max((1, 3))


def parts(good: np.ndarray, bridge: int = 1, least: int = 60) -> np.ndarray:
    """Connected parts of a mask, 1 = the largest; bridges up to 2 x `bridge` cells wide do not connect."""
    core, n = label(binary_erosion(good, iterations=bridge))
    if n == 0:
        return np.zeros(good.shape, np.int32)
    core[np.bincount(core.ravel())[core] < 4] = 0
    if not core.any():
        return np.zeros(good.shape, np.int32)
    distance, nearest = distance_transform_edt(core == 0, return_indices=True)
    whole = np.where(good & (distance <= bridge + 0.5), core[tuple(nearest)], 0)
    size = np.bincount(whole.ravel(), minlength=n + 1)
    size[0] = 0
    rank = np.zeros(n + 1, np.int32)
    order = [i for i in np.argsort(-size) if size[i] >= least]
    rank[order] = np.arange(1, len(order) + 1)
    return rank[whole]


def without_holes(good: np.ndarray, whole: np.ndarray, most: int = 40) -> np.ndarray:
    """Fill the holes of a mask that have up to `most` cells, all of them on whole papyrus."""
    hole, n = label(~good)
    size = np.bincount(hole.ravel(), minlength=n + 1)
    fill = (size <= most) & (np.bincount(hole.ravel(), ~whole.ravel(), n + 1) == 0)
    fill[np.unique(np.r_[0, hole[0], hole[-1], hole[:, 0], hole[:, -1]])] = False
    return good | fill[hole]


def certain(points: np.ndarray, papyrus: np.ndarray, stack: Stack, level: float = LEVEL, flat: np.ndarray | None = None, torn: float = 1.45, narrow: float = 0.35, wide: float = 2.2, least: int = 60) -> np.ndarray:
    """-> [sheets, rows, columns]: 0 = not certain, otherwise the number of the part (1 = the largest of that sheet).

    points: the straightened surface the heights are counted from; papyrus: share of papyrus per cell; level: the least
    chance of being right; flat: the scan along every sheet, if there is one."""
    whole = (papyrus > 0.5) & (stretch(points, points, papyrus.shape)[1] < torn)
    grid = papyrus.shape[0] * CELL, papyrus.shape[1] * CELL
    base, normal = points[: grid[0], : grid[1]], normals(points)[: grid[0], : grid[1]]
    out = np.zeros(stack.heights.shape, np.int32)
    for i, (height, right) in enumerate(zip(stack.heights, chance(stack))):
        low, high = stretch(base + spread(height, grid, CELL)[..., None] * normal, base, papyrus.shape)
        sound = whole & (low > narrow) & (high < wide)
        if flat is not None:
            sound &= ~without_fibres(flat[i])
        around = gaussian_filter(np.where(sound, right, 0), 1.0) / np.maximum(gaussian_filter(sound.astype(float), 1.0), 0.3)
        out[i] = parts(without_holes(sound & (around >= level), sound), least=least)
    return out
