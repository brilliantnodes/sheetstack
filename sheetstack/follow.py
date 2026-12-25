"""Following a sheet from cell to cell by how alike neighbouring columns of the stack look.

A column is what lies above and below one cell: the prediction, the scan, the phase map. Papyrus is not a regular pile:
sheets differ in thickness, brightness and spacing, and what a column shows goes on in the columns around it. So the step
a sheet makes from one cell to the next is the shift at which the two columns, near the sheet, look most alike. This
still works where the prediction shows nothing at the sheet itself. All steps are put together into one height field;
steps that contradict the rest lose their weight, and the sheet is held, weakly, to where it was found, because small
errors add up over long ways.
"""
from __future__ import annotations

import numba as nb
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

SYMMETRIC = dict(permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, relax=8, panel_size=8, options={"SymmetricMode": True})


@nb.njit(parallel=True, cache=True)
def around(volume, base, low, high):
    """The layers low..high counted from a surface, interpolated between layers -> [high - low + 1, rows, columns]."""
    n, h, w = volume.shape
    out = np.zeros((high - low + 1, h, w), np.float32)
    for y in nb.prange(h):
        for x in range(w):
            z = base[y, x] + n // 2
            k = int(np.floor(z))
            f = np.float32(z - k)
            for j in range(low, high + 1):
                a = volume[k + j, y, x] if 0 <= k + j < n else np.float32(0)
                b = volume[k + j + 1, y, x] if 0 <= k + j + 1 < n else np.float32(0)
                out[j - low, y, x] = a * (1 - f) + b * f
    return out


@nb.njit(parallel=True, fastmath=True, cache=True)
def likeness(a, b, window, reach):
    """Correlation of the columns a [layers, n] with the columns b, shifted by -reach..reach layers -> [shifts, n]."""
    layers, n = a.shape
    out = np.zeros((2 * reach + 1, n), np.float32)
    for part in nb.prange((n + 255) // 256):
        first, last = part * 256, min(n, (part + 1) * 256)
        m = last - first
        sums = np.zeros((5, m), np.float32)
        sa, sb, saa, sbb, sab = sums[0], sums[1], sums[2], sums[3], sums[4]
        for d in range(-reach, reach + 1):
            sums[:] = 0
            total = np.float32(0)
            for z in range(max(0, -d), min(layers, layers - d)):
                w = window[z] * window[z + d]
                total += w
                x, y = a[z], b[z + d]
                for i in range(m):
                    u, v = x[first + i], y[first + i]
                    sa[i] += w * u
                    sb[i] += w * v
                    saa[i] += w * u * u
                    sbb[i] += w * v * v
                    sab[i] += w * u * v
            for i in range(m):
                va, vb = saa[i] / total - (sa[i] / total) ** 2, sbb[i] / total - (sb[i] / total) ** 2
                if va > 1e-7 and vb > 1e-7:
                    out[d + reach, first + i] = (sab[i] / total - sa[i] * sb[i] / total / total) / np.sqrt(va * vb)
    return out


def best_shift(like: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The shift of the greatest likeness (fractions of a layer), and how far it can be trusted: by how great the
    likeness is, and by how far it stands out against shifts more than three layers off."""
    reach = len(like) // 2
    k = np.clip(like.argmax(0), 1, 2 * reach - 1)
    at = lambda j: np.take_along_axis(like, (k + j)[None], 0)[0]
    left, top, right = at(-1), at(0), at(1)
    bend = left - 2 * top + right
    shift = k - reach + np.where(np.abs(bend) > 1e-6, 0.5 * (left - right) / np.where(np.abs(bend) > 1e-6, bend, 1), 0).clip(-1, 1)
    far = np.abs(np.arange(len(like))[:, None, None] - k) > 3
    stands_out = top - np.where(far, like, -1).max(0)
    return shift, np.maximum(top, 0) ** 2 * np.clip(stands_out / 0.3, 0.02, 1)


def steps(volumes: list[np.ndarray], height: np.ndarray, depth: float = 8.0, reach: int = 5) -> list[tuple[np.ndarray, np.ndarray]]:
    """What a sheet at `height` should still move from every cell to the next one, down and along -> [(shift, trust), ..].
    depth: how far around the sheet the columns count (Gaussian, in layers)."""
    m = int(2.2 * depth) + reach
    z = np.arange(-m, m + 1)
    window = np.exp(-0.25 * (z / depth) ** 2).astype(np.float32)
    near = [around(v, height, -m, m) for v in volumes]
    flat = lambda a: np.ascontiguousarray(a.reshape(len(z), -1))
    out = []
    for here, there in (((slice(None, -1), slice(None)), (slice(1, None), slice(None))), ((slice(None), slice(None, -1)), (slice(None), slice(1, None)))):
        shape = near[0][(slice(None), *here)].shape[1:]
        like = sum(likeness(flat(v[(slice(None), *here)]), flat(v[(slice(None), *there)]), window, reach) for v in near) / len(near)
        out.append(best_shift(like.reshape(-1, *shape)))
    return out


def pairs(rows: int, columns: int) -> tuple[np.ndarray, np.ndarray]:
    """The numbers of all cells that have a neighbour below, then of all that have one to the right; and the neighbours."""
    index = np.arange(rows * columns).reshape(rows, columns)
    return np.r_[index[:-1].ravel(), index[:, :-1].ravel()], np.r_[index[1:].ravel(), index[:, 1:].ravel()]


def least_squares(a, b, weight, held):
    """The normal equations for given steps from cells a to cells b, factorised. `held` pulls every cell towards zero."""
    n, each = len(held), np.arange(len(held))
    matrix = coo_matrix((np.r_[weight, weight, -weight, -weight, held], (np.r_[a, b, a, b, each], np.r_[a, b, b, a, each])), shape=(n, n))
    return splu(matrix.tocsc(), **SYMMETRIC)


def put_together(down, along, hold=0.0, rounds: int = 5, cut: float = 1.0, off: float = 3.0) -> np.ndarray:
    """The height field whose steps fit (shift, trust) best. hold: how strongly every cell is held at zero. Steps lose
    their weight where they are off by more than `cut`, the hold where it is off by more than `off`."""
    (sy, wy), (sx, wx) = down, along
    rows, columns = sx.shape[0], sy.shape[1]
    n = rows * columns
    a, b = pairs(rows, columns)
    step = np.r_[sy.ravel(), sx.ravel()].astype(np.float64)
    trust = np.r_[wy.ravel(), wx.ravel()].astype(np.float64) + 1e-5
    held = np.broadcast_to(hold, (rows, columns)).ravel().astype(np.float64) + 1e-6
    w, v = trust, held
    for _ in range(rounds):
        u = least_squares(a, b, w, v).solve(np.bincount(b, w * step, n) - np.bincount(a, w * step, n))
        w = trust / (1 + ((u[b] - u[a] - step) / cut) ** 2)
        v = held / (1 + (u / off) ** 2)
    return u.reshape(rows, columns)
