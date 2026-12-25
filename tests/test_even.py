"""Laying a surface flat: lengths and angles must come out as they are on the papyrus."""
import numpy as np

from sheetstack.even import even, lay_flat


def bent(rows, columns, radius=300.0):
    """A piece of a cylinder with an uneven grid: columns crowd together on one side, rows run askew."""
    r, c = np.meshgrid(np.arange(rows) * 4.0, np.arange(columns) * 4.0, indexing="ij")
    along = c + 60 * np.sin(c / 250) + 0.15 * r
    return np.stack([1000 + r, 2000 + radius * np.cos(along / radius), 2000 + radius * np.sin(along / radius)], -1)


def test_lengths_and_angles():
    points = bent(120, 240)
    mask = np.zeros(points.shape[:2], bool)
    mask[8:-8, 8:-8] = True
    out, inside = even(points, mask)
    down, along = np.diff(out, axis=0)[:, :-1], np.diff(out, axis=1)[:-1]
    here = inside[:-1, :-1] & inside[1:, :-1] & inside[:-1, 1:]
    for steps in (down, along):
        length = np.linalg.norm(steps, axis=-1)[here]
        assert np.abs(length / 4 - 1).max() < 0.06 and abs(np.median(length) - 4) < 0.02
    lean = (down * along).sum(-1)[here] / 16
    assert np.abs(lean).max() < 0.06
    # still the same surface, and all of it
    assert np.abs(np.hypot(out[..., 1] - 2000, out[..., 2] - 2000)[inside] - 300).max() < 0.1
    area = np.linalg.norm(np.cross(np.gradient(points, axis=0), np.gradient(points, axis=1)), axis=-1)[mask].sum() / 16
    assert abs(inside.sum() / area - 1) < 0.02


def test_an_even_surface_stays_as_it_is():
    r, c = np.meshgrid(np.arange(60) * 4.0, np.arange(100) * 4.0, indexing="ij")
    points = np.stack([500 + r, 700 + c, np.full(r.shape, 900.0)], -1)
    out, inside = even(points, np.ones(r.shape, bool))
    length = np.linalg.norm(np.diff(out, axis=1), axis=-1)[inside[:, 1:] & inside[:, :-1]]
    assert np.abs(length - 4).max() < 0.02
    assert abs(inside.sum() / r.size - 1) < 0.05


def test_a_hole_does_not_tear_the_rest():
    points = bent(96, 160)
    mask = np.ones(points.shape[:2], bool)
    mask[40:56, 60:100] = False
    wild = points.copy()
    wild[44:52, 66:94] += 500  # what lies in a hole is not to be trusted
    out, inside = even(wild, mask)
    length = np.linalg.norm(np.diff(out, axis=1), axis=-1)[inside[:, 1:] & inside[:, :-1]]
    assert np.percentile(np.abs(length / 4 - 1), 99) < 0.08
