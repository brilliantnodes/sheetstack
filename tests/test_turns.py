"""One count of turns for many stacks, on a made-up scroll in which the right answer is known."""
import numpy as np
import pytest

from sheetstack.surface import normals
from sheetstack.turns import MUCH, SMALL, Sheet, around, count_turns, join_tiles, middle_line


class Spiral:
    """A sheet that winds round an upright axis, 14 voxels further out with every turn. way: 1 if it winds outwards as the angle
    grows, -1 if the other way."""

    def __init__(self, way=1):
        self.way = way

    def sheet(self, surface, number, first, angle, *parts):
        """angle: of every column, going on from turn to turn; parts: number of a part, its columns, ..."""
        z, r = 20.0 * (first + np.arange(20)), 200 + self.way * 14 * angle / (2 * np.pi)
        points = np.stack(np.broadcast_arrays(z[:, None], 500 + r * np.sin(angle), 500 + r * np.cos(angle)), -1)
        certain = np.zeros(points.shape[:2], int)
        for part, columns in zip(parts[::2], parts[1::2]):
            certain[:, columns] = part
        return Sheet(surface, number, points, np.ones(certain.shape, bool), normals(points, 0.7), certain, np.ones(certain.shape), (20.0, 20.0))

    def turn(self, points):
        """Which turn of the sheet a point lies on, with the angle as a fraction; the turns are counted outwards."""
        y, x = points[..., 1] - 500, points[..., 2] - 500
        angle = np.arctan2(y, x) / (2 * np.pi)
        return self.way * angle + np.round((np.hypot(y, x) - 200) / 14 - self.way * angle)


CLOSE = 0.02  # turns: the middle of the smallest ring of a spiral is not quite its middle
ROUND = 2 * np.pi * np.arange(-2, 72) / 70  # once round the scroll, and a little further


def stacks(spiral, *surfaces):
    """Stacks of three sheets that go once round the scroll: name, first row, first turn, columns that are certain."""
    sheets = []
    for surface, first, turn, columns in surfaces:
        for k in range(3):
            sheets.append(spiral.sheet(surface, k - 1, first, 2 * np.pi * (turn + k) + ROUND, len(sheets) + 1, columns))
    return sheets


def places(sheets, count):
    """Of all certain grid points: their group, how far they lie along the strip, and the points."""
    at = [t >= 0 for t in count.tiles]
    return (np.concatenate(k) for k in zip(*((count.group[t[a]], count.number[t[a]] + s.angle[a], s.points[a]) for s, t, a in zip(sheets, count.tiles, at))))


@pytest.mark.parametrize("way", (1, -1))
def test_all_stacks_get_one_count(way):
    """The second stack lies above the first one and three turns further, and has nothing in common with it but one end."""
    spiral = Spiral(way)
    sheets, meet, count = count_turns(stacks(spiral, ("a", 0, 0.5, slice(None)), ("b", 14, 2.5, slice(None))))
    group, turn, points = places(sheets, count)
    assert len(np.unique(group)) == 1 and count.outward == way
    away = count.outward * turn - spiral.turn(points)
    assert np.ptp(away) < CLOSE and np.ptp(turn) > 4.9
    assert all(other == 0 for _, other, _ in count.links.values())


@pytest.mark.parametrize("way", (1, -1))
def test_one_may_say_which_way_the_scroll_winds(way):
    """Sheets that lie on one side of the scroll only do not tell it."""
    spiral = Spiral(way)
    sheets, _, count = count_turns(stacks(spiral, ("a", 0, 0.5, slice(10, 40))), way)
    group, turn, points = places(sheets, count)
    assert len(np.unique(group)) == 1 and count.outward == way and count.lead == 0
    assert np.ptp(way * turn - spiral.turn(points)) < CLOSE


def test_the_sheets_above_and_below_know_the_way_across_a_gap():
    """Of the middle sheet, a wide stretch is not certain. Nothing but its neighbours says that both sides are on one turn."""
    sheets = stacks(Spiral(), ("a", 0, 0.5, slice(None)))
    sheets[1].parts[:, 20:50] = 0
    sheets[1].parts[:, 50:] *= 10
    sheets, _, count = count_turns(sheets)
    group, turn, points = places(sheets, count)
    assert len(np.unique(group)) == 1 and np.ptp(turn - Spiral().turn(points)) < CLOSE


def test_grids_may_lie_any_way():
    """The second surface is drawn upside down, the third one with rows and columns exchanged."""
    spiral = Spiral()
    sheets = stacks(spiral, ("a", 0, 0.5, slice(None)), ("b", 14, 1.5, slice(None)), ("c", 28, 0.5, slice(None)))
    for s in sheets[3:]:
        for k in ("points", "mask", "normal", "parts", "chance"):
            a = getattr(s, k)
            setattr(s, k, a[::-1, ::-1] if s.surface == "b" else a.swapaxes(0, 1))
    sheets, _, count = count_turns(sheets)
    group, turn, points = places(sheets, count)
    assert len(np.unique(group)) == 1 and np.ptp(turn - spiral.turn(points)) < CLOSE
    for s in sheets:
        assert (np.diff(s.points[..., 0], axis=0) > 0).all() and (np.diff(s.angle, axis=1) > 0).all()


def test_the_middle_of_the_scroll():
    heights, middle = middle_line(stacks(Spiral(), ("a", 0, 0.5, slice(None))))
    assert np.abs(middle - 500).max() < 8 and heights[0] == 0
    sheet = Spiral().sheet("a", 0, 0, np.linspace(0, 1, 30), 1, slice(None))  # it does not go round
    angle, distance = around(sheet.points, middle_line([sheet]))
    assert np.ptp(angle) < 1e-3 and distance.min() > 1e5


def chain(n, weight=6.0):
    """The links of n tiles in a row on one turn: first, second, turns, weight."""
    return np.stack([np.arange(n - 1), np.arange(1, n), np.zeros(n - 1), np.full(n - 1, weight)], 1)


def joined(count, *links):
    a, b, turns, weight = np.concatenate(links).T
    return join_tiles(count, a.astype(int), b.astype(int), turns.astype(int), weight)


def test_large_groups_are_joined_only_if_much_speaks_for_it():
    n = 2 * SMALL
    both = [chain(n), chain(n) + [n, n, 0, 0]]
    across = lambda turns, weight, k=20: np.stack([n // k * np.arange(k), n + n // k * np.arange(k), np.full(k, turns), np.full(k, weight / k)], 1)
    for links, together in (([across(2, 1.2 * MUCH)], True), ([across(2, 0.8 * MUCH)], False), ([across(2, 4 * MUCH), across(3, 2.5 * MUCH)], False), ([across(2, 4 * MUCH), across(3, MUCH)], True)):
        group, number = joined(2 * n, *both, *links)
        assert len(np.unique(group[:n])) == len(np.unique(group[n:])) == 1
        assert (group[0] == group[n]) == together
        if together:
            assert (number[n:] - number[0] == 2).all() and np.ptp(number[:n]) == 0


def test_a_small_group_needs_less():
    """Five tiles join a large group for a tenth of what two large ones need."""
    link = np.array([[0, 100, -1, 2 * MUCH / 10]])
    group, number = joined(105, chain(100), chain(5) + [100, 100, 0, 0], link)
    assert len(np.unique(group)) == 1 and (number[100:] - number[0] == -1).all()


def test_the_surest_links_win():
    """Three groups in a ring that does not close: the weakest link gives way, and the others hold."""
    n = SMALL
    links = [chain(n) + [k * n, k * n, 0, 0] for k in range(3)]
    ring = np.array([[0, n, 1, 5 * MUCH], [n, 2 * n, 1, 4 * MUCH], [0, 2 * n, 3, 1.2 * MUCH]])
    group, number = joined(3 * n, *links, ring)
    assert len(np.unique(group)) == 1 and number[n] - number[0] == 1 and number[2 * n] - number[n] == 1
