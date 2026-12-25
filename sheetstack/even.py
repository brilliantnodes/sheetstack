"""An even grid: the surface laid flat, and its points set out again, four voxels apart in both directions.

A rough surface that cuts across the sheets at an angle covers much less papyrus than the sheet it is bent to: its grid
is torn wide open there, and cells that should be 16 voxels wide end up several times as wide. The steps between them
could not be followed any more, and writing would be drawn out of shape. So after every bend the surface is laid flat
with as little stretching as possible, and gets a new grid.
"""
from __future__ import annotations

import numpy as np
from scipy.interpolate import LinearNDInterpolator

from .follow import least_squares, pairs
from .surface import STEP, at_places, cells, continue_over_holes, spread, unit

BLOCK = 4  # grid points along each side of the blocks the flat places are worked out on


def lay_flat(points: np.ndarray, trust: np.ndarray, rounds: int = 5, cut: float = 0.3, longest: float = 1.25) -> tuple[np.ndarray, np.ndarray]:
    """points [rows, columns, 3], one unit apart if they were even -> where each of them belongs on a flat sheet, as
    (row, column). Every step between neighbours should keep its length and its angles; the directions are turned until
    they agree with each other (as rigid as possible, Liu et al. 2008). Steps that cannot be kept, by more than `cut`,
    count less in a second pass. Steps longer than `longest` are taken for no longer than that: a surface that is torn in
    crushed papyrus must not grow without end."""
    rows, columns = points.shape[:2]
    a, b = pairs(rows, columns)
    flat = points.reshape(-1, 3)
    # the pair of upright directions in the surface that is nearest to the two directions of the grid
    u, v = unit(np.gradient(points, axis=0)).reshape(-1, 3), unit(np.gradient(points, axis=1)).reshape(-1, 3)
    half, across = unit(u + v), unit(u - v)
    first, second = unit(half + across), unit(half - across)
    step = flat[b] - flat[a]
    step *= np.minimum(1, longest / np.maximum(np.linalg.norm(step, axis=-1, keepdims=True), 1e-9))
    seen = [(step * first[k]).sum(-1) + 1j * (step * second[k]).sum(-1) for k in (a, b)]  # from both ends
    trust = np.minimum(trust.ravel()[a], trust.ravel()[b])
    n, weight, turn = len(flat), trust, np.ones(len(flat), complex)
    collect = lambda at, z: np.bincount(at, z.real, n) + 1j * np.bincount(at, z.imag, n)
    for again in range(2):
        solve = least_squares(a, b, weight, np.full(n, 1e-9)).solve
        for _ in range(rounds):
            aim = 0.5 * (turn[a] * seen[0] + turn[b] * seen[1])
            pull = collect(b, weight * aim) - collect(a, weight * aim)
            place = solve(pull.real) + 1j * solve(pull.imag)
            got = place[b] - place[a]
            turn = collect(a, weight * got * seen[0].conj()) + collect(b, weight * got * seen[1].conj())
            turn /= np.maximum(np.abs(turn), 1e-9)
        weight = trust * np.maximum(1 / (1 + (np.abs(got - 0.5 * (turn[a] * seen[0] + turn[b] * seen[1])) / cut) ** 2), 0.03)
    return place.real.reshape(rows, columns), place.imag.reshape(rows, columns)


def even(points: np.ndarray, mask: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The surface on an even grid -> points, mask. The new grid is as large as the papyrus laid flat."""
    papyrus = cells(mask.astype(np.float32), BLOCK)
    row, column = lay_flat(cells(points, BLOCK) / (BLOCK * STEP), papyrus + 1e-3)
    here = papyrus > 0.5
    rows, columns = (np.arange(np.floor(a[here].min()) - 1, np.ceil(a[here].max()) + 2) for a in (row, column))
    some = papyrus > 0
    back = LinearNDInterpolator(np.stack([row[some], column[some]], -1), np.argwhere(some).astype(float))(*np.meshgrid(rows, columns, indexing="ij"))
    back, _ = continue_over_holes(np.nan_to_num(back), np.isfinite(back).all(-1))
    shape = len(rows) * BLOCK, len(columns) * BLOCK
    r, c = (spread(back[..., k], shape, BLOCK) * BLOCK + (BLOCK - 1) / 2 for k in (0, 1))
    margin = 32  # the surface goes on beyond its old edge as it did before it
    wide = np.pad(points, ((margin, margin), (margin, margin), (0, 0)), mode="reflect", reflect_type="odd")
    inside = (r > -0.5) & (r < mask.shape[0] - 0.5) & (c > -0.5) & (c < mask.shape[1] - 0.5)
    return at_places(wide, r + margin, c + margin), inside & (at_places(mask.astype(np.float32), r, c) > 0.5)
