"""Two surfaces that overlap, on a made-up scroll in which the right answer is known."""
import json
import sys

import numpy as np
import pytest
import tifffile
from made_up import VOXEL_UM, number, rough_surface
from test_turns import CLOSE, Spiral, stacks

from sheetstack import join, opendata
from sheetstack.join import cuts, laid_out, pages, read, save
from sheetstack.opendata import BUCKET, Addresses
from sheetstack.pipeline import Maps, run
from sheetstack.surface import write_tifxyz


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


def even(page, most=0.05):
    """Neighbouring points of a page are as far apart as the grid says."""
    for axis in (0, 1):
        there = page.mask.take(range(1, page.mask.shape[axis]), axis) & page.mask.take(range(page.mask.shape[axis] - 1), axis)
        assert np.abs(np.linalg.norm(np.diff(page.points, axis=axis), axis=-1)[there] / 20 - 1).max() < most


def in_order(page, spiral):
    """Every certain place lies on the turn that the page says, and the turns go on along every row without a leap."""
    away = (page.turn - spiral.turn(page.points))[page.certain]
    assert np.ptp(away) < CLOSE
    for turn, mask in zip(page.turn, page.mask):
        assert (np.diff(turn[mask]) < 0).all()  # from the outside of the scroll to its middle


@pytest.mark.parametrize("way", (1, -1))
def test_a_page_follows_the_scroll_for_several_turns(way):
    """Three sheets of each of two stacks that go once round the scroll: the end of a sheet meets the beginning of the next.
    The page begins on the outside, whichever way the scroll winds, and it is not mirrored: seen from the middle of the
    scroll, its rows go down where its columns go to the right."""
    spiral = Spiral(way)
    (page,) = pages(stacks(spiral, ("a", 0, 0.5, slice(None)), ("b", 14, 0.5, slice(None))), least=20)
    assert len(page.pieces) == 6 and page.strip == 1
    even(page)
    in_order(page, spiral)
    assert 3 < np.ptp(page.turn[page.mask]) < 3.1
    down, right = (np.gradient(page.points, axis=k)[17, 100, ::-1] for k in (0, 1))  # x, y, z
    inward = [500, 500, 0] - page.points[17, 100, ::-1] * [1, 1, 0]
    assert np.dot(np.cross(right, down), inward) < 0  # right x down points away from who looks at a page, that is outwards


def test_a_long_strip_is_cut_into_pages():
    spiral, longest = Spiral(), 1500
    found = list(pages(stacks(spiral, ("a", 0, 0.5, slice(None)), ("b", 14, 0.5, slice(None))), least=20, longest=longest))
    assert len(found) == 3  # three turns of 2 pi x 200 voxels and more
    for page in found:
        even(page)
        in_order(page, spiral)
        assert page.certain.any(0).sum() * 20 < longest + 60
    first, second, third = (page.turn[page.certain] for page in found)
    assert first.min() > second.max() - CLOSE and second.min() > third.max() - CLOSE


def test_pieces_that_do_not_meet_keep_their_distance():
    """One sheet of a stack is certain all along, the others only at their beginning, which meets nothing."""
    spiral = Spiral(-1)
    sheets = stacks(spiral, ("a", 0, 0.5, slice(None)))
    for s in sheets[:-1]:
        s.parts[:, 24:] = 0
    (page,) = pages(sheets, least=20)
    in_order(page, spiral)
    way, turn = np.argwhere(page.certain)[:, 1] * 20, page.turn[page.certain]
    slope, start = np.polyfit(turn, way, 1)  # three turns of nearly the same length: the way along the page goes with the turns
    assert np.abs(way - slope * turn - start).max() < 80 and -1.05 < slope / (2 * np.pi * 172) < -0.95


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
    in_order(page, spiral)


def test_a_sheet_that_leaps_leaves_a_gap():
    """The grid of "a" leaps over a quarter of the scroll in one step, and is not certain there. "b", further up on the same
    sheet, knows how much papyrus is missing. The page must not draw the one step over the whole gap."""
    spiral, columns = Spiral(), np.arange(88)
    a = spiral.sheet("a", 0, 0, 2 * np.pi * np.delete(columns, np.s_[34:51]) / 70, 1, slice(0, 28), 2, slice(40, None))
    b = spiral.sheet("b", 0, 14, 2 * np.pi * columns / 70, 3, slice(None))
    (page,) = pages([a, b], least=20)
    even(page)
    in_order(page, spiral)
    long = np.r_[0, np.linalg.norm(np.diff(b.points[0], axis=0), axis=1).cumsum()] / 20
    assert abs(page.certain.any(0).sum() - long[-1]) < 2
    gap = np.diff(np.flatnonzero(page.mask[-6])).max()  # the lower half of the page shows "a" alone
    assert -1 < gap - (long[51] - long[33]) < 5  # its normals are off beside the leap, so there it is not drawn


def test_shreds_are_left_out():
    """Where a page is torn between nearly all its points nothing is shown. Its edges stay, and so does a narrow tear."""
    page = np.zeros((60, 80), bool)
    page[5:55, 5:75] = True
    page[30, 5:50] = False
    shreds = np.s_[10:25, 50:70]
    page[shreds] = np.random.default_rng(0).random((15, 20)) < 0.3
    left = join.no_shreds(page)
    assert not left[12:23, 52:68].any()
    page[shreds] = left[shreds] = False
    assert not (left & ~page).any() and (page & ~left).sum() < 60


def test_sheets_without_a_certain_place():
    sheets = stacks(Spiral(), ("a", 0, 0.5, slice(None)))
    for s in sheets:
        s.parts[:] = 0
    assert not list(pages(sheets))


def test_a_strip_stretched_out():
    """A strip on which a turn is 1000 voxels long at one end and 2000 at the other."""
    turn = np.random.default_rng(0).uniform(0, 4, 20_000)
    turns, way = laid_out(turn, 1000 + 250 * turn)
    assert abs(np.interp(4, turns, way) - np.interp(0, turns, way) - 6000) < 10
    assert abs(np.interp(1, turns, way) - np.interp(0, turns, way) - 1125) < 10


def test_cuts():
    assert cuts(np.arange(0, 1000.0), 2000)[0][0] == 0 and len(cuts(np.arange(0, 1000.0), 2000)) == 1
    way = np.r_[np.arange(0, 1000.0), np.arange(1600, 1900.0)]
    found = cuts(way, 600)
    assert [round(b - a) for a, b in found] == [500, 500, 299]  # one half after the other, and what lies behind the gap
    assert sum(((way >= a) & (way < b)).sum() for a, b in found) == len(way)


ONE_SIDE = "a", 0, 0.5, slice(10, 40)  # sheets that do not tell which way the scroll winds


@pytest.mark.parametrize("catalogue, option, way", [
    ((True, True), None, 1), ((True, False), None, -1), ((True, False), "CW", 1), ((True, None), None, 0), ((None, None), "ACW", -1), (None, None, 0),
])
def test_the_catalogue_is_asked_which_way_the_scroll_winds(tmp_path, monkeypatch, catalogue, option, way):
    def facts(scroll, scan):
        return dict(zip(("z_direction_is_top_to_bottom", "left_handed_coordinates"), {("PHerc0001", "20260101000000"): catalogue}[scroll, scan]))

    given = []
    (tmp_path / "a.json").write_text(json.dumps({"voxel_um": VOXEL_UM, "maps": {"scan": f"{BUCKET}PHerc0001/volumes/20260101000000-{VOXEL_UM}um-masked.zarr/0"}}))
    monkeypatch.setattr(opendata, "facts", facts if catalogue else lambda *_: {}["not in there"])
    monkeypatch.setattr(join, "read", lambda *_: stacks(Spiral(), ONE_SIDE))
    monkeypatch.setattr(join, "pages", lambda *a: given.append(a[-1]) or [])
    monkeypatch.setattr(sys, "argv", ["", str(tmp_path), str(tmp_path / "pages"), "--no-flat", *(("--outwards", option) if option else ())])
    join.main()
    assert given == [way]


@pytest.mark.parametrize("way", (1, -1))
def test_pages_are_the_right_way_up_if_it_is_known_how_the_scroll_winds(way):
    """The writing is on the inner side, and seen from there the turns of a page go from the outside of the scroll to its
    middle, from left to right. So its rows run down the scan or up, as the scroll winds."""
    said = []

    def down(outward, columns):
        found = list(pages(stacks(Spiral(way), ("a", 0, 0.5, columns)), least=20, log=said.append, outward=outward))
        return {np.sign(np.diff(p.points[..., 0], axis=0)[p.mask[1:] & p.mask[:-1]].mean()) for p in found}

    assert down(way, slice(10, 40)) == {-way} and down(-way, slice(10, 40)) == {way}
    down(0, slice(10, 40))
    down(-way, slice(None))
    known, wrong, guessed, denied = said[::2]
    assert known == f"the scroll winds outwards {'CW' if way == 1 else 'ACW'}" != wrong and "see who is right" not in wrong
    assert "is a guess" in guessed and "see who is right" in denied
