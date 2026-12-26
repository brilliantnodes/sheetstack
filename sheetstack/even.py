"""An even grid: the surface laid flat, and its points set out again, four voxels apart in both directions.

A rough surface that cuts across the sheets at an angle covers much less papyrus than the sheet it is bent to: its grid
is torn wide open there, and cells that should be 16 voxels wide end up several times as wide. The steps between them
could not be followed any more, and writing would be drawn out of shape. So after every bend the surface is laid flat
with as little stretching as possible, and gets a new grid.
"""
from __future__ import annotations

import numpy as np
from scipy.interpolate import LinearNDInterpolator
from scipy.ndimage import binary_dilation
from scipy.spatial import Delaunay

from .follow import least_squares, pairs
from .surface import STEP, at_places, cells, continue_over_holes, spread, unit

BLOCK = 4  # grid points along each side of the blocks the flat places are worked out on
TORN = 1.5  # a step this many times too long is no papyrus that leans, but a leap to another sheet


def directions(points: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The pair of upright directions in a surface that is nearest to the two directions of its grid -> [n, 3] each. A leap
    says nothing about the papyrus on either side of it, so there the direction comes from the other side alone."""
    way = []
    for axis in (0, 1):
        step = np.diff(points, axis=axis)
        step *= np.minimum(1, TORN / np.maximum(np.linalg.norm(step, axis=-1, keepdims=True), 1e-9)) ** 8
        before, after = [[0, 0]] * 3, [[0, 0]] * 3
        before[axis], after[axis] = [1, 0], [0, 1]
        way.append(unit(np.pad(step, before) + np.pad(step, after)).reshape(-1, 3))
    half, across = unit(way[0] + way[1]), unit(way[0] - way[1])
    return unit(half + across), unit(half - across)


def lay_flat(points: np.ndarray, trust: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """points [rows, columns, 3], one unit apart if they were even -> where each of them belongs on a flat sheet, as
    (row, column)."""
    a, b = pairs(*points.shape[:2])
    trust = np.minimum(trust.ravel()[a], trust.ravel()[b])
    row, column = lay_flat_graph(points.reshape(-1, 3), *directions(points), a, b, trust)
    return row.reshape(points.shape[:2]), column.reshape(points.shape[:2])


def lay_flat_graph(points, first, second, a, b, trust, sure=False, known=None, held: float = 1e-9, rounds: int = 5, cut: float = 0.3, longest: float = 1.25) -> tuple[np.ndarray, np.ndarray]:
    """The same for points in any order [n, 3], with their directions down and along, and steps from points a to points b.
    Every step should keep its length and its angles; the directions are turned until they agree with each other (as
    rigid as possible, Liu et al. 2008). Steps that cannot be kept, by more than `cut`, count less in a second pass.
    Steps longer than `longest` are taken for no longer than that, and a leap from one sheet to another gets the room of
    one step at most: there is no papyrus in between. sure: steps that are known to stay on the sheet keep their length.
    known: more pairs of points, (a, b, the way from a to b on the flat sheet as seen from a, the same as seen from b,
    trust), a way being down + 1j * along; they keep their weight. held: how strongly every point is held at zero."""
    step = points[b] - points[a]
    most = np.where(sure, np.inf, np.where(np.linalg.norm(step, axis=-1) > TORN, 1.0, longest))
    seen = [(step * first[k]).sum(-1) + 1j * (step * second[k]).sum(-1) for k in (a, b)]  # from both ends
    seen = [z * np.minimum(1, most / np.maximum(np.abs(z), 1e-9)) for z in seen]
    if known is not None:
        cut = np.r_[np.full(len(a), cut), np.full(len(known[0]), np.inf)]
        a, b, trust = (np.concatenate(k) for k in ((a, known[0]), (b, known[1]), (trust, known[4])))
        seen = [np.concatenate(k) for k in zip(seen, known[2:4])]
    n, weight, turn = len(points), trust, np.ones(len(points), complex)
    collect = lambda at, z: np.bincount(at, z.real, n) + 1j * np.bincount(at, z.imag, n)
    for again in range(2):
        solve = least_squares(a, b, weight, np.full(n, held)).solve
        for _ in range(rounds):
            aim = 0.5 * (turn[a] * seen[0] + turn[b] * seen[1])
            pull = collect(b, weight * aim) - collect(a, weight * aim)
            place = solve(pull.real) + 1j * solve(pull.imag)
            got = place[b] - place[a]
            turn = collect(a, weight * got * seen[0].conj()) + collect(b, weight * got * seen[1].conj())
            turn /= np.maximum(np.abs(turn), 1e-9)
        weight = trust * np.maximum(1 / (1 + (np.abs(got - 0.5 * (turn[a] * seen[0] + turn[b] * seen[1])) / cut) ** 2), 0.03)
    return place.real, place.imag


def even(points: np.ndarray, mask: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The surface on an even grid -> points, mask. The new grid is as large as the papyrus laid flat."""
    papyrus = cells(mask.astype(np.float32), BLOCK)
    back, near = set_out_again(*lay_flat(cells(points, BLOCK) / (BLOCK * STEP), papyrus + 1e-3), papyrus)
    shape = back.shape[0] * BLOCK, back.shape[1] * BLOCK
    r, c = (spread(back[..., k], shape, BLOCK) * BLOCK + (BLOCK - 1) / 2 for k in (0, 1))
    margin = 32  # the surface goes on beyond its old edge as it did before it
    wide = np.pad(points, ((margin, margin), (margin, margin), (0, 0)), mode="reflect", reflect_type="odd")
    inside = (r > -0.5) & (r < mask.shape[0] - 0.5) & (c > -0.5) & (c < mask.shape[1] - 0.5)
    inside &= spread(near.astype(float), shape, BLOCK) > 0.2
    return at_places(wide, r + margin, c + margin), inside & (at_places(mask.astype(np.float32), r, c) > 0.5)


def set_out_again(row: np.ndarray, column: np.ndarray, papyrus: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """row, column: where every block belongs on the flat sheet -> where every block of the new grid was in the old one
    [rows, columns, 2], and which of them have papyrus or lie on its edge.

    Blocks that become neighbours were neighbours before. Where they were not, a flap lies folded over the sheet, or there
    is a gap; such places are left out."""
    here = papyrus > 0.5
    rows, columns = (np.arange(np.floor(a[here].min()) - 1, np.ceil(a[here].max()) + 2) for a in (row, column))
    grid = np.stack(np.meshgrid(rows, columns, indexing="ij"), -1)
    some = np.argwhere(papyrus > 0)
    triangles = Delaunay(np.stack([row[papyrus > 0], column[papyrus > 0]], -1))
    back = LinearNDInterpolator(triangles, some.astype(float))(grid)
    apart = np.ptp(some[triangles.simplices], axis=1).max(-1) > 2
    which = triangles.find_simplex(grid)
    folded = (which >= 0) & apart[which]
    back[folded] = np.nan
    found = np.isfinite(back).all(-1)
    near = binary_dilation(found, iterations=2) & ~folded  # the edge of the papyrus is less than two blocks further out
    return continue_over_holes(np.nan_to_num(back), found)[0], near
