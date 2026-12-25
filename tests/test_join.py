"""Two surfaces that overlap, on a made-up scroll in which the right answer is known."""
import json

import numpy as np
import tifffile
from made_up import VOXEL_UM, number, rough_surface

from sheetstack.join import Meeting, Sheet, group, pages, read, save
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
        self.surface, self.number, self.parts = surface, number, np.repeat(parts[::2], parts[1::2])[None]


def meet(a, b, places, on, column_a=0, column_b=0):
    return Meeting(a, b, places, on, np.array([0.0, column_a]), np.array([0.0, column_b]), np.eye(2))


def test_no_page_holds_two_sheets_in_one_place():
    sheets = [Fake("a", 0, 1, 50), Fake("a", 1, 2, 50), Fake("b", 0, 3, 50), Fake("b", 1, 4, 20, 5, 30)]
    # 1 and 2 lie above each other. 3 lies on both, but better on 1. 5 lies on 2; 4 is in one sheet with it, which is not enough.
    found, places = group(sheets, [meet(1, 2, 50, 0), meet(1, 3, 40, 40), meet(2, 3, 30, 28), meet(2, 5, 30, 30), meet(3, 5, 20, 0), meet(1, 4, 15, 7)])
    page = found.page
    assert page[1] == page[3] != page[2] == page[5] and page[4] not in (page[1], page[2])
    assert places == dict(joined=70, refused=28, unclear=7)


def test_a_page_may_hold_two_sheets_a_turn_apart():
    sheets = [Fake("a", 0, 1, 100), Fake("a", 1, 2, 100), Fake("b", 0, 3, 100)]
    for column, together in ((60, True), (5, False)):  # 3 lies on the beginning of 1, and on 2 so many columns further on
        found, places = group(sheets, [meet(1, 2, 90, 0, 50, 50), meet(1, 3, 40, 40), meet(2, 3, 30, 30, 0, column)])
        assert found.page[1] == found.page[3] and (found.page[1] == found.page[2]) == together
        assert places == dict(joined=70 if together else 40, refused=0 if together else 30, unclear=0)
    assert np.allclose(found.place(3, [0.0, 7.0]), found.place(1, [0.0, 7.0]))


def test_a_gap_is_crossed_only_if_two_surfaces_agree():
    def across(*right):  # parts 1 and 3 left of the gap are one sheet, parts 2 and 4 on its right another or the same
        sheets = [Fake("a", 0, 1, 500, 2, 500), Fake("b", 1, 3, 500), *right]
        middle = {k: np.argwhere(s.parts == k).mean(0)[1] for s in sheets for k in np.unique(s.parts)}
        page = group(sheets, [meet(a, b, 100, 100, middle[a], middle[b]) for a, b in ((1, 3), (2, 4))])[0].page
        assert page[1] == page[3] and page[2] == page[4]
        return page[1] == page[2]

    assert across(Fake("b", 1, 0, 500, 4, 500))
    assert not across(Fake("b", 2, 0, 500, 4, 500))  # the second surface counts one sheet more on the right
    assert not across(Fake("b", 1, 0, 500, 4, 50))  # too small to say anything
    assert not across(Fake("c", 1, 0, 500, 4, 500))  # only the first surface is on both sides


class Spiral:
    """A sheet that winds round an upright axis, 14 voxels further out with every turn."""

    way = np.linspace(0, 8 * np.pi, 20001)
    radius = 200 + 14 * way / (2 * np.pi)
    length = np.concatenate([[0], np.cumsum(np.hypot(np.diff(radius), radius[1:] * np.diff(way)))])

    def sheet(self, surface, number, first, angle, *parts):
        """angle: of every column; parts: number of a part, its columns, ..."""
        z, r = 20.0 * (first + np.arange(20)), np.interp(angle, self.way, self.radius)
        points = np.stack(np.broadcast_arrays(z[:, None], 500 + r * np.sin(angle), 500 + r * np.cos(angle)), -1)
        certain = np.zeros(points.shape[:2], int)
        for part, columns in zip(parts[::2], parts[1::2]):
            certain[:, columns] = part
        return Sheet(surface, number, points, np.ones(certain.shape, bool), normals(points, 0.7), certain, np.ones(certain.shape), (20.0, 20.0))

    def turns(self, page, row):
        """How often a row of a page goes round the axis; it must not go back on the way."""
        angle = np.arctan2(page.points[..., 1] - 500, page.points[..., 2] - 500)
        steps = np.diff(np.unwrap(angle[row][page.mask[row]]))
        assert (steps > 0).all() or (steps < 0).all()
        return abs(steps.sum()) / (2 * np.pi)


def even(page, most=0.05):
    for axis in (0, 1):
        there = page.mask.take(range(1, page.mask.shape[axis]), axis) & page.mask.take(range(page.mask.shape[axis] - 1), axis)
        assert np.abs(np.linalg.norm(np.diff(page.points, axis=axis), axis=-1)[there] / 20 - 1).max() < most


def test_a_page_follows_the_scroll_for_several_turns():
    """Three sheets of each of two stacks that go once round the scroll: the end of a sheet meets the beginning of the next."""
    spiral, sheets = Spiral(), []
    angle = 2 * np.pi * np.arange(-2, 72) / 70
    for first, surface in ((0, "a"), (14, "b")):
        for k in range(3):
            sheets.append(spiral.sheet(surface, k, first, 2 * np.pi * (k + 0.5) + angle, len(sheets) + 1, slice(None)))
    (page,) = pages(sheets, least=20)
    assert len(page.pieces) == 6
    even(page)
    assert 3 < spiral.turns(page, 8) < 3.1 and 3 < spiral.turns(page, 28) < 3.1


def test_a_sheet_that_slipped_is_cut_in_two():
    """Of the stack "a", one sheet is on one turn in the beginning and, after a gap, on the turn before it. Both ends belong
    to one page, and "b" ties them together. On the page the end of the sheet lies before its beginning."""
    spiral, angle = Spiral(), 2 * np.pi * np.arange(68) / 68
    a = spiral.sheet("a", 0, 0, 2 * np.pi + angle - np.where(angle > np.pi, 2 * np.pi, 0), 1, slice(0, 25), 2, slice(40, None))
    b = spiral.sheet("b", 0, 14, np.pi + angle, 3, slice(None))
    (page,) = pages([a, b], least=20)
    assert [s.surface for s in page.pieces] == ["a", "a", "b"]
    both = (a.parts[14:] > 0).sum()  # the last six rows of "a" lie on the first ones of "b"
    assert 0.9 < page.certain.sum() / ((a.parts > 0).sum() + (b.parts > 0).sum() - both) <= 1
    even(page)
    assert 0.9 < spiral.turns(page, 28) < 1
