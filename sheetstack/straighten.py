"""Step 1: bend a rough surface until the stack of papyrus sheets around it lies flat.

Around a rough surface the prediction shows many sheets, close together and roughly parallel. Which of them the surface
is on may be hopeless to say, but how the whole stack rises and falls from point to point can be measured well: all
sheets within reach vote. These slopes are put together into one height field (least squares, in which places that
contradict the rest lose their weight) and the surface is moved by it. After three rounds the surface no longer wanders
from sheet to sheet, although it may still lie between two of them.
"""
from __future__ import annotations

import numba as nb
import numpy as np
from scipy.ndimage import binary_dilation, gaussian_filter
from scipy.spatial import cKDTree

from .even import even
from .follow import put_together
from .surface import STEP, cells, eroded, normals, spread
from .volume import Volume

CELL = 4  # grid points along each side of the cells the equations are solved on (16 voxels)
ROUNDS = (22, 9.0, 3.0), (20, 8.0, 2.0), (18, 7.0, 1.5)  # for each round: reach in layers, depth and width for `slopes`
FAR = 300  # voxels: a stack is moved no further than that to where its rough surface is
STRIDE = 36  # voxels: so far a surface is moved before it is straightened again


def read_layers(volume: Volume, points: np.ndarray, normal: np.ndarray, mask: np.ndarray, reach: int, margin: int = 8, smooth: bool = False) -> np.ndarray:
    """The volume along the normals of a surface -> [2 reach + 1, rows, columns] bytes, zero away from the papyrus."""
    out = np.zeros((2 * reach + 1, *mask.shape), np.uint8)
    use = binary_dilation(mask, iterations=margin) if margin else mask
    look = volume.smooth_layers if smooth else volume.layers
    for a in range(0, mask.shape[0], 128):
        k = use[a : a + 128]
        if k.any():
            out[:, a : a + 128][:, k] = look(points[a : a + 128][k], normal[a : a + 128][k], reach)
    return out


@nb.njit(parallel=True, fastmath=True, cache=True)
def _products(s, weight):
    """Products of the gradients of s, summed over the layers."""
    layers, rows, columns = s.shape
    t = np.zeros((6, rows, columns), np.float32)
    for y in nb.prange(rows):
        y0, y1 = max(y - 1, 0), min(y + 1, rows - 1)
        fy = np.float32(1.0 / max(y1 - y0, 1))
        for z in range(layers):
            z0, z1, c = max(z - 1, 0), min(z + 1, layers - 1), weight[z]
            fz = np.float32(1.0 / max(z1 - z0, 1))
            for x in range(columns):
                x0, x1 = max(x - 1, 0), min(x + 1, columns - 1)
                gz = (s[z1, y, x] - s[z0, y, x]) * fz
                gy = (s[z, y1, x] - s[z, y0, x]) * fy
                gx = (s[z, y, x1] - s[z, y, x0]) * np.float32(1.0 / max(x1 - x0, 1))
                t[0, y, x] += c * gz * gz
                t[1, y, x] += c * gy * gy
                t[2, y, x] += c * gx * gx
                t[3, y, x] += c * gz * gy
                t[4, y, x] += c * gz * gx
                t[5, y, x] += c * gy * gx
    return t


def slopes(layers: np.ndarray, depth: float, width: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """How steeply the sheets near the middle layer rise along columns and along rows, in voxels per grid step, and how
    sure that is (0 to 1). The structure tensor of the layers, weighted towards the middle (Gaussian of `depth` layers)
    and averaged over `width` grid points; its main direction is the normal of the sheets."""
    middle, rows = len(layers) // 2, layers.shape[1]
    weight = np.exp(-0.5 * ((np.arange(len(layers)) - middle) / depth) ** 2).astype(np.float32)
    tensor = np.zeros((6, *layers.shape[1:]), np.float32)
    for a in range(0, rows, 128):  # in strips, for the sake of the memory
        first, last = max(a - 4, 0), min(a + 132, rows)
        s = gaussian_filter(layers[:, first:last].astype(np.float32) / 255, 1.0, truncate=2.5)
        tensor[:, a : a + 128] = _products(s, weight)[:, a - first : a - first + 128]
    down, along, clear, total = _main_direction(*(gaussian_filter(t, width, truncate=3.0) for t in tensor))
    usual = np.median(total[total > 1e-5]) if (total > 1e-5).any() else 1.0
    return down * STEP, along * STEP, clear * total / (total + 0.25 * usual)


@nb.njit(parallel=True, cache=True)
def _main_direction(zz, yy, xx, zy, zx, yx):
    """For every 3 x 3 tensor: the slopes that belong to the direction with the largest eigenvalue, how much that value
    stands out against the second (squared), and the sum of all three. Rows and columns count in voxels."""
    rows, columns = zz.shape
    down, along = np.zeros((rows, columns), np.float32), np.zeros((rows, columns), np.float32)
    clear, total = np.zeros((rows, columns), np.float32), np.zeros((rows, columns), np.float32)
    f = 1.0 / STEP
    for y in nb.prange(rows):
        for x in range(columns):
            a, b, c = float(zz[y, x]), float(yy[y, x]) * f * f, float(xx[y, x]) * f * f
            d, e, g = float(zy[y, x]) * f, float(zx[y, x]) * f, float(yx[y, x]) * f * f
            m = (a + b + c) / 3
            total[y, x] = 3 * m
            p = np.sqrt(max(((a - m) ** 2 + (b - m) ** 2 + (c - m) ** 2 + 2 * (d * d + e * e + g * g)) / 6, 0.0))
            if m < 1e-12 or p < 1e-9 * m:
                continue
            # eigenvalues of a symmetric matrix in closed form
            i, j, k = (a - m) / p, (b - m) / p, (c - m) / p
            o, q, r = d / p, e / p, g / p
            half = (i * (j * k - r * r) - o * (o * k - r * q) + q * (o * r - j * q)) / 2
            angle = np.arccos(min(max(half, -1.0), 1.0)) / 3
            top = m + 2 * p * np.cos(angle)
            least = m + 2 * p * np.cos(angle + 2 * np.pi / 3)
            second = 3 * m - top - least
            clear[y, x] = min(max((top - second) / (3 * m), 0.0), 1.0) ** 2
            # its direction: the longest cross product of two rows of (tensor - top)
            r0, r1, r2 = (a - top, d, e), (d, b - top, g), (e, g, c - top)
            best, n0, n1, n2 = 0.0, 1.0, 0.0, 0.0
            for u, v in ((r0, r1), (r0, r2), (r1, r2)):
                w0, w1, w2 = u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]
                size = w0 * w0 + w1 * w1 + w2 * w2
                if size > best:
                    best, n0, n1, n2 = size, w0, w1, w2
            size = np.sqrt(n0 * n0 + n1 * n1 + n2 * n2)
            sign = -1.0 if n0 < 0 else 1.0
            up = max(sign * n0 / size, 0.25)
            down[y, x], along[y, x] = -sign * n1 / size / up, -sign * n2 / size / up
    return down, along, clear, total


def stack_height(layers: np.ndarray, mask: np.ndarray, depth: float, width: float, rounds: int = 6) -> tuple[np.ndarray, np.ndarray]:
    """How far the stack of sheets rises and falls over the grid, per cell, up to a constant; and how clear it is there."""
    down, along, sure = slopes(layers, depth, width)
    sure = sure * (0.02 + eroded(mask, 1))
    clear = cells(sure, CELL) + 1e-6
    down, along = (np.clip(cells(s * sure, CELL) / clear * CELL, -8 * CELL, 8 * CELL) for s in (down, along))
    trust, limit = clear**2, 4 * CELL
    height = put_together(
        (np.clip(0.5 * (down[1:] + down[:-1]), -limit, limit), np.minimum(trust[1:], trust[:-1])),
        (np.clip(0.5 * (along[:, 1:] + along[:, :-1]), -limit, limit), np.minimum(trust[:, 1:], trust[:, :-1])),
        rounds=rounds,
    )
    return height, clear


def straighten(volume: Volume, points: np.ndarray, mask: np.ndarray, rounds=ROUNDS, more: int = 3, calm: float = 10.0, log=None) -> tuple[np.ndarray, np.ndarray]:
    """-> the moved surface on an even grid of its own, and the mask of its papyrus. The last round is repeated up to `more`
    times as long as nine tenths of the moves still span more than `calm` voxels."""
    for i, (reach, depth, width) in enumerate(tuple(rounds) + (rounds[-1],) * more):
        normal, papyrus = normals(points, 2.5), cells(mask.astype(np.float32), CELL) > 0.5
        height, clear = stack_height(read_layers(volume, points, normal, mask, reach), mask, depth, width)
        sure = papyrus & (clear > 0.3)
        height = np.clip(height - np.median(height[sure if sure.any() else papyrus]), -60, 60)
        step = spread(gaussian_filter(height, 0.6, mode="nearest"), mask.shape, CELL)
        points, mask = even(points + step[..., None] * normal, mask)
        low, high = np.percentile(height[papyrus], [5, 95])
        if log:
            log(f"straightened {i + 1}: nine tenths moved by {low:.1f} to {high:.1f} voxels")
        if i + 1 >= len(rounds) and high - low <= calm:
            break
    return points, mask


def best_place(points: np.ndarray, mask: np.ndarray, rough: np.ndarray, there: np.ndarray, half: float) -> tuple[float, float, float]:
    """Where a stack that reaches `half` voxels to either side of a straightened surface holds most of the rough surface it
    came from -> how far off that is, the share of the rough surface it holds now, and the share it would hold there.

    A straightened surface keeps to the middle of the rough one. Where that leaps by many sheets there may be nothing of it
    in the middle: one part lies far above, the other far below."""
    papyrus, there = (cells(m.astype(np.float32), CELL) > 0.5 for m in (mask, there))
    own, normal, rough = cells(points, CELL)[papyrus], cells(normals(points, 2.5), CELL)[papyrus], cells(rough, CELL)[there]
    apart, near = cKDTree(own).query(rough, distance_upper_bound=1.5 * FAR)
    found, height = np.isfinite(apart), np.full(len(rough), np.inf)
    away = ((rough[found] - own[near[found]]) * normal[near[found]]).sum(-1)
    beside = np.sqrt(np.maximum(apart[found] ** 2 - away**2, 0))
    height[found] = np.where(beside < 1.5 * CELL * STEP, away, np.inf)
    holds = lambda place: float((np.abs(height - place) < half).mean())
    places = np.arange(-FAR, FAR + 1, 2.0)
    best = places[np.argmax([np.maximum(1 - ((height - p) / half) ** 4, 0).sum() for p in places])]  # not at the very edge
    return float(best), holds(0), holds(best)


def walk(volume: Volume, points: np.ndarray, mask: np.ndarray, way: float, log=None) -> tuple[np.ndarray, np.ndarray]:
    """Moves a straightened surface as a whole by `way` voxels, step by step, and straightens it again after every step."""
    steps = int(np.ceil(abs(way) / STRIDE))
    for _ in range(steps):
        points, mask = straighten(volume, points + way / steps * normals(points, 2.5), mask, ROUNDS[-1:], 1, log=log)
    return points, mask
