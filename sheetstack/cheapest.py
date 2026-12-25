"""The surface with the lowest total cost, through a stack of layers.

Every cell of a grid picks one layer. Picking a layer costs what `cost` says, and neighbouring cells pay for every layer
they differ; they may not differ by more than `max_step`. These terms are convex, so the cheapest surface could be found
by one minimum cut in a graph with a node per cell and layer. Here it is found by passing messages between the cells
(sequential tree-reweighted message passing, Kolmogorov, IEEE PAMI 28, 2006), which comes closer and closer to the same
optimum and needs no graph library. After the usual 40 rounds the answer costs a few per cent more than the cheapest
one; going on to the optimum took ten times as long and did not make the sheets better.

The order of work is chosen for speed: strips of rows, every second strip at the same time on different cores; in a
strip row by row; in a row first all even cells, then all odd ones, so that the inner loops run over many cells at once.
Arrays therefore hold even and odd cells apart: [row, parity, layer, cell / 2], with a border all around.
"""
from __future__ import annotations

import numba as nb
import numpy as np

STRIP = 12  # rows in a strip
WRONG = 5.0  # what every layer beyond max_step costs when the layers are picked

# the neighbour in direction d has this cell in direction 7 - d
DY = np.array([-1, -1, -1, 0, 0, 1, 1, 1])
DX = np.array([-1, 0, 1, -1, 1, -1, 0, 1])


def cheapest(cost: np.ndarray, step: float, max_step: int = 3, rounds: int = 40) -> np.ndarray:
    """cost [layers, rows, columns] -> the picked layers [rows, columns].

    step: price of every layer between a cell and its four next neighbours; half of it for the four across the corners.
    rounds: sweeps there and back."""
    layers, rows, columns = cost.shape
    half = (columns + 1) // 2
    c = np.zeros((rows + 2, 2, layers, half + 2), np.float32)
    share = np.zeros((rows + 2, 2, half + 2), np.float32)
    inside = np.zeros((rows + 2, columns + 4), bool)
    inside[1:-1, 2 : columns + 2] = True
    y = np.arange(rows) + 1
    for p in range(2):
        n = len(range(p, columns, 2))
        c[1:-1, p, :, 1 : n + 1] = np.moveaxis(cost[..., p::2], 1, 0)
        # one over the number of neighbours before or after a cell in the order of work, whichever is larger
        after, before = np.zeros((rows, n)), np.zeros((rows, n))
        for d in range(8):
            there = inside[y + DY[d]][:, 2 + DX[d] + np.arange(p, columns, 2)]
            later = np.array([_later(r, p, d) for r in range(rows)])[:, None]
            after += there & later
            before += there & ~later
        share[1:-1, p, 1 : n + 1] = 1 / np.maximum(np.maximum(after, before), 1)
    messages = np.zeros((8, *c.shape), np.float32)
    pay = np.where((DY != 0) & (DX != 0), 0.5 * step, step).astype(np.float32)
    for _ in range(rounds):
        _sweep(c, messages, share, pay, max_step, True)
        _sweep(c, messages, share, pay, max_step, False)
    picked = _pick(c, messages, pay, max_step)
    out = np.zeros((rows, columns), np.int64)
    for p in range(2):
        out[:, p::2] = picked[1:-1, p, 1 : len(range(p, columns, 2)) + 1]
    return out


@nb.njit
def _later(row, parity, d):
    """Does the neighbour in direction d come later in the order of work?"""
    here, there = row // STRIP, (row + DY[d]) // STRIP
    if here != there:
        return here % 2 == 0
    return d >= 5 or (d in (3, 4) and parity == 0)


@nb.njit
def _beside(parity, d):
    """Where the neighbour in direction d is kept: its parity, and how far its place is off this cell's."""
    if DX[d] == 0:
        return parity, 0
    if DX[d] == 1:
        return 1 - parity, 1 if parity == 1 else 0
    return 1 - parity, -1 if parity == 0 else 0


@nb.njit(parallel=True, fastmath=True, cache=True)
def _sweep(cost, messages, share, pay, max_step, forward):
    rows, _, layers, width = cost.shape
    rows -= 2
    strips = (rows + STRIP - 1) // STRIP
    for colour in range(2):
        parity = colour if forward else 1 - colour
        for i in nb.prange((strips + 1 - parity) // 2):
            first, last = (2 * i + parity) * STRIP, min(rows, (2 * i + parity + 1) * STRIP)
            have, send, out = np.zeros((layers, width), np.float32), np.zeros((layers, width), np.float32), np.zeros((layers, width), np.float32)
            low = np.zeros(width, np.float32)
            for a in range(last - first):
                row = first + a if forward else last - 1 - a
                for b in range(2):
                    _cells(cost, messages, share, pay, max_step, forward, row, b if forward else 1 - b, have, send, out, low)


@nb.njit(fastmath=True, cache=True)
def _cells(cost, messages, share, pay, max_step, forward, row, p, have, send, out, low):
    """All cells of one parity of one row: gather what they are told, tell those that come later."""
    layers, width = cost.shape[2], cost.shape[3]
    y = row + 1
    for l in range(layers):
        h, c = have[l], cost[y, p, l]
        for i in range(width):
            h[i] = c[i]
    for d in range(8):
        for l in range(layers):
            h, m = have[l], messages[d, y, p, l]
            for i in range(width):
                h[i] += m[i]
    _lowest(have, low)
    weight = share[y, p]
    for l in range(layers):
        h = have[l]
        for i in range(width):
            h[i] = (h[i] - low[i]) * weight[i]
    for d in range(8):
        if _later(row, p, d) != forward:
            continue
        for l in range(layers):
            h, m, a, o = have[l], messages[d, y, p, l], send[l], out[l]
            for i in range(width):
                a[i] = h[i] - m[i]
            for i in range(width):
                o[i] = a[i]
        for j in range(1, max_step + 1):
            price = pay[d] * np.float32(j)
            for l in range(layers - j):
                up, a = out[l], send[l + j]
                for i in range(width):
                    up[i] = min(up[i], a[i] + price)
                down, a = out[l + j], send[l]
                for i in range(width):
                    down[i] = min(down[i], a[i] + price)
        _lowest(out, low)
        q, shift = _beside(p, d)
        for l in range(layers):
            to, o = messages[7 - d, y + DY[d], q, l], out[l]
            for i in range(1, width - 1):
                to[i + shift] = o[i] - low[i]
        if shift == 1:  # nothing is ever told by a cell of the border
            for l in range(layers):
                messages[7 - d, y + DY[d], q, l, 1] = 0


@nb.njit(fastmath=True, cache=True)
def _lowest(values, low):
    for i in range(len(low)):
        low[i] = values[0, i]
    for l in range(1, len(values)):
        v = values[l]
        for i in range(len(low)):
            low[i] = min(low[i], v[i])


@nb.njit(parallel=True, fastmath=True, cache=True)
def _pick(cost, messages, pay, max_step):
    """Layers cell by cell, in the order of work: what is already picked counts as it is, the rest by its message."""
    rows, _, layers, width = cost.shape
    rows -= 2
    picked = np.full((rows + 2, 2, width), -1, np.int64)
    strips = (rows + STRIP - 1) // STRIP
    for parity in range(2):
        for n in nb.prange((strips + 1 - parity) // 2):
            have = np.zeros(layers, np.float32)
            for row in range((2 * n + parity) * STRIP, min(rows, (2 * n + parity + 1) * STRIP)):
                y = row + 1
                for p in range(2):
                    for i in range(1, width - 1):
                        for l in range(layers):
                            have[l] = cost[y, p, l, i]
                        for d in range(8):
                            if _later(row, p, d):
                                for l in range(layers):
                                    have[l] += messages[d, y, p, l, i]
                                continue
                            q, shift = _beside(p, d)
                            t = picked[y + DY[d], q, i + shift]
                            if t < 0:
                                continue
                            for l in range(layers):
                                j = abs(l - t)
                                have[l] += pay[d] * np.float32(j) + (np.float32(WRONG) * np.float32(j - max_step) if j > max_step else np.float32(0))
                        picked[y, p, i] = np.argmin(have)
    return picked
