"""Two surfaces that overlap, on a made-up scroll in which the right answer is known."""
import json

import numpy as np
import tifffile
from made_up import VOXEL_UM, number, rough_surface

from sheetstack.join import Sheet, group, pages, read, save
from sheetstack.opendata import Addresses
from sheetstack.pipeline import Maps, run
from sheetstack.surface import normals, write_tifxyz


def test_sheets_of_two_surfaces_become_pages(scroll, tmp_path):
    points, mask, spacing = rough_surface()
    maps = Maps.open(Addresses(scroll["prediction"], VOXEL_UM, **{k: scroll[k] for k in ("scan", "phase", "density")}))
    for name, columns, further in (("left", slice(0, 14), 0), ("right", slice(7, None), 12)):  # the right one starts a sheet further
        write_tifxyz(str(tmp_path / "rough" / name), points[:, columns] + [0, further, 0], mask[:, columns], (spacing, spacing))
        run(str(tmp_path / "rough" / name), maps, str(tmp_path / "sheets"), log=None)
    found = list(pages(read(str(tmp_path / "sheets")), least=20))
    assert len(found) >= 4
    numbers = set()
    for page in found:
        assert {s.surface for s in page.pieces} == {"left", "right"}
        n = np.round(number(page.points[page.certain])).astype(int)
        assert (n == np.median(n)).mean() > 0.99
        numbers.add(int(np.median(n)))
        columns = page.points[page.certain][:, 2]
        assert columns.min() < 100 and columns.max() > 340  # it reaches over both
        for axis in (0, 1):  # and is even, also where they meet
            there = page.certain.take(range(1, page.certain.shape[axis]), axis) & page.certain.take(range(page.certain.shape[axis] - 1), axis)
            assert np.abs(np.linalg.norm(np.diff(page.points, axis=axis), axis=-1)[there] / 20 - 1).max() < 0.15
    assert len(numbers) == len(found)  # every page is another sheet

    save(found[0], str(tmp_path / "page"), VOXEL_UM, maps)
    meta = json.loads((tmp_path / "page" / "meta.json").read_text())
    assert meta["format"] == "tifxyz" and 0 < meta["certain_cm2"] < meta["area_cm2"] and len(meta["pieces"]) >= 2
    assert ((tifffile.imread(tmp_path / "page" / "mask.tif") > 0) == found[0].certain).all() and (tmp_path / "page" / "flat.jpg").exists()


class Fake:
    def __init__(self, surface, number, *parts):
        """parts: number of a part, how many grid points it has, ..."""
        self.surface, self.number, self.parts = surface, number, np.repeat(parts[::2], parts[1::2])


def test_no_page_holds_two_sheets_that_cover_the_same_place():
    sheets = [Fake("a", 0, 1, 50), Fake("a", 1, 2, 50), Fake("b", 0, 3, 50), Fake("b", 1, 4, 20, 5, 30)]
    # 1 and 2 lie above each other. 3 lies on both, but better on 1. 5 lies on 2; 4 is in one sheet with it, which is not enough.
    page, places = group(sheets, {(1, 2): (50, 0), (1, 3): (40, 40), (2, 3): (30, 28), (2, 5): (30, 30), (3, 5): (20, 0), (1, 4): (15, 7)})
    assert page[1] == page[3] != page[2] == page[5] and page[4] not in (page[1], page[2])
    assert places == dict(joined=70, refused=28, unclear=7)


def test_a_gap_is_crossed_only_if_two_surfaces_agree():
    def across(*right):  # parts 1 and 3 left of the gap are one sheet, parts 2 and 4 on its right another or the same
        sheets = [Fake("a", 0, 1, 500), Fake("a", 0, 2, 500), Fake("b", 1, 3, 500), *right]
        page, _ = group(sheets, {(1, 3): (100, 100), (2, 4): (100, 100)})
        assert page[1] == page[3] and page[2] == page[4]
        return page[1] == page[2]

    assert across(Fake("b", 1, 4, 500))
    assert not across(Fake("b", 2, 4, 500))  # the second surface counts one sheet more on the right
    assert not across(Fake("b", 1, 4, 50))  # too small to say anything
    assert not across(Fake("c", 1, 4, 500))  # only the first surface is on both sides


def test_a_page_runs_on_for_more_than_a_turn():
    """Of the stack "a", one sheet is on one turn of a spiral in the beginning and, after a gap, on the turn before it. Both
    ends belong to one page, and "b" ties them together. On the page the end of the sheet lies before its beginning."""
    way = np.linspace(0, 6 * np.pi, 20001)
    radius = 200 + 14 * way / (2 * np.pi)
    length = np.concatenate([[0], np.cumsum(np.hypot(np.diff(radius), radius[1:] * np.diff(way)))])
    turn = np.interp(4 * np.pi, way, length) - np.interp(2 * np.pi, way, length)

    def sheet(surface, first, rows, along, *parts):
        """along: places along the spiral; parts: number and columns of a part, ..."""
        angle, z = np.interp(along, length, way), 20.0 * (first + np.arange(rows))
        r = np.interp(angle, way, radius)
        points = np.stack(np.broadcast_arrays(z[:, None], 500 + r * np.sin(angle), 500 + r * np.cos(angle)), -1)
        certain = np.zeros(points.shape[:2], int)
        for part, columns in zip(parts[::2], parts[1::2]):
            certain[:, columns] = part
        return Sheet(surface, 0, points, np.ones(certain.shape, bool), normals(points, 0.7), certain, np.ones(certain.shape), (20.0, 20.0))

    start, columns = np.interp(2 * np.pi, way, length), 20.0 * np.arange(round(turn / 20))
    slipped = start + columns - np.where(columns > turn / 2, turn, 0)
    a = sheet("a", 0, 20, slipped, 1, slice(0, 25), 2, slice(40, None))
    b = sheet("b", 14, 20, start - turn / 2 + columns, 3, slice(None))
    (page,) = pages([a, b], least=20)
    assert [s.surface for s in page.pieces] == ["a", "a", "b"]
    both = (a.parts[14:] > 0).sum()  # the last six rows of "a" lie on the first ones of "b"
    assert 0.9 < page.certain.sum() / ((a.parts > 0).sum() + (b.parts > 0).sum() - both) <= 1
    for axis in (0, 1):
        there = page.mask.take(range(1, page.mask.shape[axis]), axis) & page.mask.take(range(page.mask.shape[axis] - 1), axis)
        assert np.abs(np.linalg.norm(np.diff(page.points, axis=axis), axis=-1)[there] / 20 - 1).max() < 0.1
    angle = np.arctan2(page.points[..., 1] - 500, page.points[..., 2] - 500)
    row = np.unwrap(angle[28][page.mask[28]])  # below the overlap: "b" alone, from one end to the other without a fold
    assert (np.diff(row) > 0).all() or (np.diff(row) < 0).all()
