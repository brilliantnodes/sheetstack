"""Laying a surface flat: lengths and angles must come out as they are on the papyrus."""
import numpy as np

from sheetstack.even import even, set_out_again
from sheetstack.surface import without_leaps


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


def test_a_leap_neither_grows_nor_eats_the_papyrus_beside_it():
    r, c = np.meshgrid(np.arange(96) * 4.0, np.arange(160) * 4.0, indexing="ij")
    second = c + 0.3 * r > 360  # from here on the surface runs on another sheet
    for leap in (30, 60, 150):
        points, mask = np.stack([500 + r, 700 + c, np.where(second, 900.0 + leap, 900.0)], -1), np.ones(r.shape, bool)
        for _ in range(5):
            points, mask = even(points, mask)
        assert abs(mask.sum() / r.size - 1) < 0.03
        clean = without_leaps(points, mask)
        assert 0.9 < clean.sum() / r.size < 1
        on = np.minimum(np.abs(points[..., 2] - 900), np.abs(points[..., 2] - 900 - leap))[clean]
        assert np.percentile(on, 99) < 4  # what is left lies on one of the two sheets


def test_a_flap_folded_over_the_sheet_is_left_out():
    row, column = np.meshgrid(np.arange(30.0), np.arange(60.0), indexing="ij")
    papyrus = np.ones(row.shape)
    flat = column.copy()
    flat[8:22, 28:40] = 27.3 - 0.8 * np.arange(12)  # these blocks came to lie on the ones before them
    back, near = set_out_again(row + 0.13 * np.sin(column), flat, papyrus)
    assert np.abs(np.diff(back, axis=0))[near[1:] & near[:-1]].max() < 2
    assert np.abs(np.diff(back, axis=1))[near[:, 1:] & near[:, :-1]].max() < 2
    assert near.sum() > 0.85 * row.size
    back, near = set_out_again(row, column, papyrus)
    assert np.abs(np.diff(back, axis=1) - [0, 1]).max() < 0.01 and near[1:-1, 1:-1].all()
