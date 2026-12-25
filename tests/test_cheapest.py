"""The solver against exact answers: along a line by dynamic programming, on a grid by a minimum cut."""
import numpy as np
import pytest
from scipy.ndimage import gaussian_filter
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import maximum_flow

from sheetstack.cheapest import cheapest


def total(cost, picked, step):
    s = picked.astype(np.float64)
    across = np.abs(s[1:, 1:] - s[:-1, :-1]).sum() + np.abs(s[1:, :-1] - s[:-1, 1:]).sum()
    return np.take_along_axis(cost, picked[None], 0).sum() + step * (np.abs(np.diff(s, axis=0)).sum() + np.abs(np.diff(s, axis=1)).sum() + 0.5 * across)


def test_line_is_exact():
    r = np.random.default_rng(0)
    layers, n, step = 9, 70, 0.4
    cost = r.random((layers, 1, n)) * 3
    price = step * np.abs(np.subtract.outer(np.arange(layers), np.arange(layers)))
    price[price > 3 * step + 1e-9] = np.inf
    best = cost[:, 0, 0]
    for x in range(1, n):
        best = cost[:, 0, x] + (best[:, None] + price).min(0)
    picked = cheapest(cost, step)
    assert np.abs(np.diff(picked[0])).max() <= 3
    assert total(cost, picked, step) == pytest.approx(best.min(), rel=1e-5)


def cut(cost, step, most=3):
    """Lowest total by a minimum cut (Ishikawa): a chain of layers for every cell, cut at the layer that is picked. Edges
    that cannot be cut keep neighbours within `most` layers."""
    layers, rows, columns = cost.shape
    unit = 1e5
    node = np.arange((layers + 1) * rows * columns).reshape(layers + 1, rows, columns)
    source, sink = node.size, node.size + 1
    big = 10**9
    edges = [(node[:-1], node[1:], np.round(cost * unit)), (node[1:], node[:-1], np.full(cost.shape, big))]
    edges += [(np.full(node[0].shape, source), node[0], np.full(node[0].shape, big)), (node[-1], np.full(node[0].shape, sink), np.full(node[0].shape, big))]
    for price, a, b in (
        (step, node[:, 1:], node[:, :-1]),
        (step, node[:, :, 1:], node[:, :, :-1]),
        (step / 2, node[:, 1:, 1:], node[:, :-1, :-1]),
        (step / 2, node[:, 1:, :-1], node[:, :-1, 1:]),
    ):
        for a, b in ((a, b), (b, a)):
            edges += [(a[1:-1], b[1:-1], np.full(a[1:-1].shape, round(price * unit))), (a[most:], b[:-most], np.full(a[most:].shape, big))]
    a, b, c = (np.concatenate([np.ravel(e[i]) for e in edges]).astype(np.int32) for i in range(3))
    graph = coo_matrix((c, (a, b)), shape=(node.size + 2,) * 2).tocsr()
    return maximum_flow(graph, source, sink).flow_value / unit


@pytest.mark.parametrize("seed", range(4))
def test_grid_comes_close_to_a_minimum_cut(seed):
    r = np.random.default_rng(seed)
    cost = gaussian_filter(r.random((8, 26, 31)), (0.5, 1, 1)) * 4
    step = 0.25
    least = cut(cost, step)
    for rounds, more in ((40, 1.05), (800, 1.005)):
        picked = cheapest(cost, step, rounds=rounds)
        assert np.abs(np.diff(picked, axis=0)).max() <= 3 and np.abs(np.diff(picked, axis=1)).max() <= 3
        assert least * 0.9999 <= total(cost, picked, step) <= least * more
