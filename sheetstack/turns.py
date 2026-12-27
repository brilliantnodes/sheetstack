"""Which turn of the scroll every certain place lies on: one count for all stacks together.

A scroll is one long strip of papyrus, wound up. Where a place lies on that strip is told by how often it has gone round
the middle of the scroll there: a whole number of turns, and the angle around the middle line. The angle can be read off.
The whole number cannot, but certain parts say by how much it differs from place to place:

- it stays the same within a part;
- it is the same where the sheets of two stacks lie on each other, and where the end of a sheet lies on the beginning of
  another one, because the stack has gone once round the scroll;
- it differs by one between two sheets of a stack that lie above each other.

None of this is right everywhere. So all parts are cut into small tiles, and the tiles are joined to groups, the surest
first. What speaks for or against joining two groups is added up over all pairs of their tiles, and large groups are
joined only if much speaks for one way to do it and little for all others. In the end every tile has its number of turns
within its group, also across places where a sheet is torn or cannot be made out: the sheets above and below know the way.
A join that came too early may have carried a whole region along with it, so all links are asked once more, together: as
long as there is a region that fits them better one turn further in or out, it is moved.
"""
from __future__ import annotations

import heapq
import json
import os
from collections import defaultdict
from dataclasses import dataclass, replace
from functools import cached_property
from itertools import groupby

import numpy as np
import tifffile
from scipy.ndimage import distance_transform_edt, gaussian_filter1d, label, median_filter, uniform_filter
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import breadth_first_order, connected_components, maximum_flow
from scipy.spatial import cKDTree

from .surface import normals, unit

ON = 4.5  # voxels: nearer than that, two surfaces are on the same sheet; the next sheet is more than twice as far away
NEAR = 45.0  # voxels: how far around a place other sheets are looked for
TILE = 32  # grid points along each side of a tile
HOLLOW = 0.005  # a ring encloses more than this share of its squared length; a circle encloses 0.08, a flat line nothing
GAP = np.pi / 3  # and seen from its middle, no gap in it is wider than this angle
FAR = 1e6  # voxels: so far away is the middle line of sheets that do not go round one
ROOM = 40.0  # voxels: how far the middle line stays away from the innermost sheets, if it can
BACK = 0.1, 500  # turns and grid points: a surface that goes the other way round the scroll for longer than that is no dent, it has turned back
SURE = {  # logarithm of the odds that a link is right, and the number of grid points that takes
    "part": (6.0, 8),  # tiles of one part, side by side
    "on": (6.0, 60),  # tiles that lie on each other
    "next": (4.5, 60),  # tiles of neighbouring sheets, one above the other
    "beyond": (2.5, 60),  # the same with a sheet in between that is not certain there
}
FURTHER = 0.9  # so much less for every other sheet in between
WAYS = {"CW": 1, "ACW": -1}  # how a scroll may wind outwards: as atan2(y, x) grows, or the other way round
CLEAR = 10.0  # so much more must the links weigh that fit one way for a scroll to wind than those that fit the other: two of the surest kind
THIN = 8  # grid points between the places that stand for a whole strip
MUCH, MOST, SMALL = 100.0, 0.7, 50  # two groups of at least SMALL tiles are joined if the links that agree weigh MUCH more than all others, and make up MOST


@dataclass
class Sheet:
    surface: str  # the rough surface it was found around
    number: int  # its place in the stack
    points: np.ndarray  # carried on outside the papyrus
    mask: np.ndarray
    normal: np.ndarray
    parts: np.ndarray  # 0 = not certain, otherwise a number that no part of another sheet has
    chance: np.ndarray
    spacing: tuple[float, float]
    angle: np.ndarray | None = None  # around the middle line, in turns; it goes on over the whole grid without a leap


@dataclass
class Count:
    """The number of turns of every tile. The place of a grid point on the strip is `number` of its tile + `angle` there."""

    tiles: list[np.ndarray]  # for every sheet the tile at every grid point, -1 where nothing is certain
    group: np.ndarray  # of every tile; only numbers of one group can be compared
    number: np.ndarray
    outward: int  # 1 if the scroll winds outwards as the angle grows, -1 if the other way
    agree: tuple[float, float]  # what the links weigh that say the same as the count, and as the best count for a scroll that winds the other way
    middle: bool  # whether some sheet goes round the middle of the scroll, so that it is known which side of a sheet is outside
    links: dict  # kind of link -> grid points that say the same as the count, that say something else, that link two groups
    stacks: list[tuple[int, int]]  # for every sheet the number of its stack, and 1 if the sheets with the higher numbers lie further out there, otherwise -1

    @property
    def lead(self) -> float:
        """How much better the links fit the way the scroll winds by this count than the other way. From CLEAR on they tell it."""
        return self.agree[0] - self.agree[1]


def nearest_inside(points: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """Points outside the papyrus take the place of the nearest one inside."""
    return points[tuple(distance_transform_edt(~mask, return_distances=False, return_indices=True))]


def between(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """The direction halfway between two normals, whichever side of the papyrus either of them points to."""
    return unit(a + np.where((a * b).sum(-1, keepdims=True) < 0, -b, b))


def read(folder: str, names: list[str] | None = None) -> list[Sheet]:
    """All stacks that sheetstack wrote to a folder, or those around the surfaces with these names."""
    sheets, count = [], 0
    for name in names or sorted(f[: -len(".json")] for f in os.listdir(folder) if f.endswith(".json")):
        with open(os.path.join(folder, f"{name}.json")) as f:
            report = json.load(f)
        finer = report.get("finer", 1)  # voxels the sheets are drawn on along one voxel of the prediction
        for number in map(int, report["sheets"]):
            at = os.path.join(folder, f"{name}_{'pm'[number < 0] if number else ''}{abs(number)}")
            x, y, z, parts, chance = (tifffile.imread(os.path.join(at, f"{k}.tif")) for k in ("x", "y", "z", "parts", "chance"))
            points = np.stack([z, y, x], -1).astype(np.float64)
            mask = (points > 0).all(-1)
            if not mask.any() or min(mask.shape) < 2:
                continue
            with open(os.path.join(at, "meta.json")) as f:
                scale = json.load(f)["scale"]
            points = nearest_inside((points + 0.5) / finer - 0.5, mask)
            parts = np.where(parts > 0, parts.astype(np.int32) + count, 0)
            count = max(count, int(parts.max()))
            points, normal, chance = (a.astype(np.float32) for a in (points, normals(points, 0.7), chance / 255))  # all sheets of a scroll have to fit into the memory
            sheets.append(Sheet(name, number, points, mask, normal, parts, chance, (1 / scale[0] / finer, 1 / scale[1] / finer)))
    return sheets


# ------------------------------------------------------------------------------------------------ where sheets lie on each other


class Cloud:
    """Certain grid points of a sheet, or of one end of it, ready to be looked up."""

    def __init__(self, sheet: int, points: np.ndarray, index: np.ndarray | None = None):
        self.sheet, self.index, self.points = sheet, np.arange(len(points)) if index is None else index, points if index is None else points[index]

    @cached_property
    def tree(self) -> cKDTree:
        return cKDTree(self.points)


def meetings(sheets: list[Sheet], stacks: list[tuple[int, int]]) -> dict[tuple[int, int], np.ndarray]:
    """Where certain parts of two sheets lie on each other: {(sheet, sheet): [row, column, row, column]}, the grid points that
    meet. They may be sheets of two stacks, or of one stack that has gone once round the scroll. stacks: as in `links`."""
    found = defaultdict(list)
    where = [np.argwhere(s.parts > 0).astype(np.int32) for s in sheets]
    points = [s.points[tuple(w.T)] for s, w in zip(sheets, where)]
    normal = [s.normal[tuple(w.T)] for s, w in zip(sheets, where)]
    low, high = (np.array([f(p, axis=0, initial=start) for p in points]) for f, start in ((np.min, np.inf), (np.max, -np.inf)))

    def compare(a: Cloud, b: Cloud, reach: float = 0.8):
        """reach: how far beside each other two grid points may be, in steps of the grid."""
        if not len(a.points) or not len(b.points):
            return
        lower, upper = np.maximum(a.points.min(0), b.points.min(0)) - NEAR, np.minimum(a.points.max(0), b.points.max(0)) + NEAR
        inside = np.flatnonzero(((a.points > lower) & (a.points < upper)).all(-1))
        if not len(inside):
            return
        _, near = b.tree.query(a.points[inside], distance_upper_bound=NEAR)
        inside, near = inside[near < len(b.points)], near[near < len(b.points)]
        here, there = a.index[inside], b.index[near]
        step = b.points[near] - a.points[inside]
        # in a bend, the chord between two points of one sheet is upright to the mean of the normals at its ends
        up = between(normal[a.sheet][here], normal[b.sheet][there])
        apart = (step * up).sum(-1)
        on = (np.abs(apart) < ON) & (np.linalg.norm(step - apart[:, None] * up, axis=-1) < reach * max(sheets[b.sheet].spacing))
        if on.any():
            found[a.sheet, b.sheet].append(np.concatenate([where[a.sheet][here[on]], where[b.sheet][there[on]]], 1))

    def ends(i: int) -> list[list[Cloud]]:
        """Its beginning and its end, along the rows and along the columns."""
        return [[Cloud(i, points[i], np.flatnonzero(end)) for end in (where[i][:, axis] < n / 3, where[i][:, axis] >= 2 * n / 3)] for axis, n in enumerate(sheets[i].parts.shape)]

    for j, sheet in enumerate(sheets):  # what makes the points of sheet j ready to be looked up is needed for this one round only
        whole, its_ends = Cloud(j, points[j]), None
        for i in np.flatnonzero(((low[j] - NEAR < high[: j + 1]) & (high[j] + NEAR > low[: j + 1])).all(-1)).tolist():
            if stacks[i][0] != stacks[j][0]:
                compare(Cloud(i, points[i]), whole)
                continue
            its_ends = its_ends or ends(j)
            for (first, last), (begin, end) in zip(ends(i) if i != j else its_ends, its_ends):
                compare(last, begin, 2)
                if i != j:
                    compare(first, end, 2)
    return {k: np.concatenate(found[k]) for k in sorted(found)}


# --------------------------------------------------------------------------------------------------- the angle around the middle


def middle_line(sheets: list[Sheet]) -> tuple[np.ndarray, np.ndarray]:
    """The middle of the scroll: heights, and y and x at each of them. There it lies in the middle of the smallest rings that
    sheets form. If no sheet goes all the way round, there is no need to know it, and it is put far away on one side."""
    rings = []
    for s in sheets:
        for points, mask in ((s.points, s.mask), (s.points.swapaxes(0, 1), s.mask.T)) if s.number == 0 else ():
            for p, m in zip(points[::2], mask[::2]):
                if m.mean() > 0.3:
                    q = p[m, 1:]
                    middle = (q.min(0) + q.max(0)) / 2
                    angle, step = np.unwrap(np.arctan2(*(q - middle).T)), np.roll(q, -1, 0) - q
                    area = abs((q[:, 0] * step[:, 1] - q[:, 1] * step[:, 0]).sum()) / 2
                    level = np.ptp(p[m, 0]) < np.ptp(q, axis=0).max()  # not a line that goes up the scroll
                    round_ = abs(angle[-1] - angle[0]) > 0.95 * 2 * np.pi and np.abs(np.diff(angle)).max() < GAP
                    if level and round_ and area > HOLLOW * np.linalg.norm(step, axis=1).sum() ** 2:
                        rings.append((p[m, 0].mean(), *middle, np.linalg.norm(q - middle, axis=-1).mean()))
    if not rings:
        away = unit((sheets[0].normal * [0, 1, 1])[sheets[0].mask].sum(0))
        return np.zeros(1), (sheets[0].points[sheets[0].mask].mean(0) - FAR * away)[None, 1:]
    rings = np.array(rings)
    heights, middle = np.arange(rings[:, 0].min(), rings[:, 0].max() + 1, 50.0), []
    for z in heights:
        near = rings[np.abs(rings[:, 0] - z) < 60]
        middle.append(near[np.argsort(near[:, 3])[:3], 1:3].mean(0) if len(near) else (np.nan, np.nan))
    middle = np.array(middle)
    known = np.isfinite(middle[:, 0])
    middle = np.stack([np.interp(heights, heights[known], m[known]) for m in middle.T], -1)
    return heights, gaussian_filter1d(median_filter(middle, (9, 1), mode="nearest"), 3, axis=0, mode="nearest")


def inwards(sheet: Sheet, line: tuple[np.ndarray, np.ndarray], at: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """For some points of a sheet: how far it is from their plane to the middle line, positive if the normals point there; the
    way to the middle line; and the normals, both across the scroll."""
    points, normal = sheet.points[at], unit(sheet.normal[at][:, 1:])
    way = np.stack([np.interp(points[:, 0], line[0], m) for m in line[1].T], -1) - points[:, 1:]
    return (way * normal).sum(-1), way, normal


def aside(line: tuple[np.ndarray, np.ndarray], sheets: list[Sheet]) -> tuple[np.ndarray, np.ndarray]:
    """The middle line moved to the inner side of the innermost sheets, as little as possible. The rings of a crushed scroll
    are not round, and round a line that pierces a sheet the turns cannot be counted. Which side of a stack is the inner one is
    told by all its places together, and the less they agree on it, the less they count."""
    near = []
    for _, stack in groupby(sheets, key=lambda s: s.surface):
        found = [(s.points[at][:, 0], *inwards(s, line, at)) for s in stack if (at := s.parts > 0).any()]
        if found:
            z, far, way, normal = (np.concatenate(k) for k in zip(*found))
            side, close = np.sign(far).mean(), np.linalg.norm(way, axis=-1) < 8 * ROOM
            near.append(np.c_[z, way, normal * np.sign(side), np.full(len(z), abs(side))][close])
    near = np.concatenate(near) if near else np.zeros((0, 6))
    near = near[np.argsort(near[:, 0])]
    steps = np.arange(-4, 4.1, 0.5) * ROOM
    moves = np.stack(np.meshgrid(steps, steps, indexing="ij"), -1).reshape(-1, 2)
    moves = moves[np.argsort(np.linalg.norm(moves, axis=-1), kind="stable")]
    middle = line[1].copy()
    for k, z in enumerate(line[0]):
        some = near[slice(*np.searchsorted(near[:, 0], (z - 60, z + 60)))]
        if len(some):
            _, *way, up, along, agree = some[:: len(some) // 3000 + 1].T
            room = way[0] * up + way[1] * along + moves @ [up, along]  # from every place's plane to the line, for every move
            lost = np.clip(1 - room / ROOM, 0, 2) @ agree
            middle[k] += moves[np.argmax(lost <= lost.min() + 0.01 * agree.sum())]
    return line[0], gaussian_filter1d(median_filter(middle, (5, 1), mode="nearest"), 2, axis=0, mode="nearest")


def one_way(stack: list[Sheet], line: tuple[np.ndarray, np.ndarray], first: int) -> list[list[Sheet]]:
    """The stack; or two, if its rough surface turns back somewhere and goes the other way round the scroll along another
    sheet, as lines of the same number of windings do where a scroll is broken off. There one sees the stack from its other
    side. first: a number from which on parts can be numbered anew."""
    all_ = np.ones(stack[0].mask.shape, bool)
    side = [inwards(s, line, all_) for s in stack]
    side = [(far / np.maximum(np.linalg.norm(way, axis=-1), 1e-9)).reshape(all_.shape) for far, way, _ in side]
    most = np.sign(sum(a[s.parts > 0].sum() for s, a in zip(stack, side))) or 1
    turned, count = label(uniform_filter(sum(a * (0.1 + (s.parts > 0)) for s, a in zip(stack, side)), 15) * most < 0)
    certain, angle = sum((s.parts > 0).astype(int) for s in stack), around(min(stack, key=lambda s: abs(s.number)).points, line)[0]
    if max(abs(np.median(a[-1] - a[0])) for a in (angle, angle.T)) > 0.9:  # it goes all the way round the middle line
        return [stack]
    back = np.zeros(all_.shape, bool)
    for k in range(1, count + 1):
        at = (turned == k) & (certain > 0)
        if certain[at].sum() >= BACK[1] and np.ptp(np.percentile(angle[at], (2, 98))) > BACK[0]:
            back |= turned == k
    if not back.any():
        return [stack]
    return [
        [replace(s, mask=s.mask & ~back, parts=np.where(back, 0, s.parts)) for s in stack],
        [replace(s, mask=s.mask & back, parts=np.where(back & (s.parts > 0), s.parts + first, 0)) for s in stack],
    ]


def around(points: np.ndarray, line: tuple[np.ndarray, np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    """The angle around the middle line at every point of a grid, in turns and without a leap, and the distance from it."""
    y, x = (points[..., k + 1] - np.interp(points[..., 0], line[0], line[1][:, k]) for k in (0, 1))
    angle = np.unwrap(np.arctan2(y, x) / (2 * np.pi), axis=1, period=1)
    leaps = np.round(np.median(angle[:-1] - angle[1:], axis=1))
    return angle + np.r_[0, np.cumsum(leaps)][:, None], np.hypot(y, x)


def mended(angle: np.ndarray, certain: np.ndarray) -> np.ndarray:
    """The same angles without a leap between certain neighbours. Where a sheet that is only guessed runs across the middle
    line, one row goes round it on one side and the next one on the other, and beyond that place they are a turn apart."""
    index = np.arange(angle.size).reshape(angle.shape)
    a, b = (np.concatenate(k) for k in zip(*((i[c & d], j[c & d]) for i, j, c, d in ((index[:-1], index[1:], certain[:-1], certain[1:]), (index[:, :-1], index[:, 1:], certain[:, :-1], certain[:, 1:])))))
    leap = np.round(angle.ravel()[a] - angle.ravel()[b]).astype(int)
    if not leap.any():
        return angle
    smooth = leap == 0
    region = connected_components(coo_matrix((np.ones(smooth.sum()), (a[smooth], b[smooth])), (angle.size,) * 2))[1]
    size, beside, add = np.bincount(region[certain.ravel()], minlength=region.max() + 1), defaultdict(list), {}
    for i, j, turns in zip(region[a[~smooth]].tolist(), region[b[~smooth]].tolist(), leap[~smooth].tolist()):
        beside[i].append((j, turns))
        beside[j].append((i, -turns))
    for start in sorted(beside, key=lambda k: -size[k]):
        reached = [] if start in add else [start]
        add.setdefault(start, 0)
        for i in reached:
            for j, turns in beside[i]:
                if j not in add:
                    add[j] = add[i] + turns
                    reached.append(j)
    more = np.zeros(region.max() + 1, int)
    more[list(add)] = list(add.values())
    return angle + nearest_inside(more[region].reshape(angle.shape), certain)


def upright(stack: list[Sheet], line: tuple[np.ndarray, np.ndarray]) -> tuple[list[Sheet], int]:
    """The sheets of one stack with their angles, on a grid whose rows go up the scroll and whose columns go round it with the
    angle. And 1 if the sheets with the higher numbers lie further out, otherwise -1."""
    middle = min(stack, key=lambda s: abs(s.number))
    z, angle, here = middle.points[..., 0], around(middle.points, line)[0], middle.mask
    steps = lambda a, k: np.diff(a, axis=k)[(here[1:] & here[:-1]) if k == 0 else (here[:, 1:] & here[:, :-1])]
    across = abs(np.median(steps(z, 1))) > abs(np.median(steps(z, 0)))
    if across:
        z, angle, here = z.T, angle.T, here.T
    down, along = (-1 if np.median(steps(a, k)) < 0 else 1 for k, a in enumerate((z, angle)))
    turned = lambda a: (a.swapaxes(0, 1) if across else a)[::down, ::along]
    out, angle = [], angle[::down, ::along]
    for s in stack:
        s = replace(s, **{k: turned(getattr(s, k)) for k in ("points", "mask", "normal", "parts", "chance")}, spacing=s.spacing[::-1] if across else s.spacing)
        own = mended(around(s.points, line)[0], s.parts > 0)
        out.append(replace(s, angle=(own + np.round(np.median((angle - own)[s.mask] if s.mask.any() else angle - own))).astype(np.float32)))
    first, last = out[0], out[-1]
    further = around(last.points, line)[1] - around(first.points, line)[1]
    return out, -1 if np.median(further[first.mask & last.mask] if (first.mask & last.mask).any() else further) < 0 else 1


# -------------------------------------------------------------------------------------------------------------- the count


def cut_in_tiles(sheets: list[Sheet]) -> list[np.ndarray]:
    """For every sheet the number of the tile at every grid point, -1 where nothing is certain."""
    out, count = [], 0
    for s in sheets:
        tile, at = np.full(s.parts.shape, -1, np.int32), np.nonzero(s.parts)
        if len(at[0]):
            key = np.ravel_multi_index((s.parts[at], at[0] // TILE, at[1] // TILE), (s.parts.max() + 1, *(n // TILE + 1 for n in s.parts.shape)))
            found, k = np.unique(key, return_inverse=True)
            tile[at] = count + k
            count += len(found)
        out.append(tile)
    return out


def links(sheets: list[Sheet], tiles: list[np.ndarray], meet: dict, stacks: list[tuple[int, int]]) -> list[tuple]:
    """What is known about pairs of tiles: (kind, first tile, second tile, turns from the first to the second, sheets that the
    second lies further out, grid points). stacks: for every sheet, the number of its stack and whether higher numbers lie outside there."""
    count, found = max((int(t.max()) for t in tiles), default=-1) + 1, []

    def add(kind, a, b, turns, further):
        a, b, turns, further = (np.broadcast_to(np.asarray(v, np.int64), a.shape) for v in (a, b, turns, further))
        flip = np.where(a < b, 1, -1)
        key = ((np.minimum(a, b) * count + np.maximum(a, b)) * 1024 + flip * turns + 512) * 64 + flip * further + 32
        key, places = np.unique(key, return_counts=True)
        found.append((np.full(len(key), kind), key // 65536 // count, key // 65536 % count, key // 64 % 1024 - 512, key % 64 - 32, places))

    for tile in tiles:
        for a, b in ((tile[:-1], tile[1:]), (tile[:, :-1], tile[:, 1:])):
            side = (a >= 0) & (b >= 0) & (a != b)
            add("part", a[side], b[side], 0, 0)
    pairs = [(tiles[i][tuple(at[:, :2].T)], tiles[j][tuple(at[:, 2:].T)], np.round(sheets[i].angle[tuple(at[:, :2].T)] - sheets[j].angle[tuple(at[:, 2:].T)]).astype(int)) for (i, j), at in meet.items()]
    if pairs:
        a, b, turns = map(np.concatenate, zip(*pairs))
        add("on", a[a != b], b[a != b], turns[a != b], 0)
    for (_, outside), stack in groupby(range(len(sheets)), key=lambda i: stacks[i]):
        stack = sorted(stack, key=lambda i: sheets[i].number)
        for k, i in enumerate(stack):
            free = tiles[i] >= 0  # nothing certain in between
            for j in stack[k + 1 :]:
                here, further = free & (tiles[j] >= 0), sheets[j].number - sheets[i].number
                add("next" if further == 1 else "beyond", tiles[i][here], tiles[j][here], 0, outside * further)
                free &= ~here
    return [np.concatenate(v) for v in zip(*found)]


def join_tiles(count: int, first, second, turns, weight) -> tuple[np.ndarray, np.ndarray]:
    """The group of every tile and its number of turns there, so that number[second] - number[first] is `turns` for the links
    that weigh most. The surest joins come first; those that would need more than one answer are left out."""
    votes = [defaultdict(dict) for _ in range(count)]  # tile, or group of tiles -> its neighbours -> turns to them -> weight
    for a, b, d, w in zip(first.tolist(), second.tolist(), turns.tolist(), weight.tolist()):
        for x, y, z in ((a, b, d), (b, a, -d)):
            votes[x][y][z] = votes[x][y].get(z, 0) + w

    def surplus(v: dict) -> float:
        best, total = max(v.values()), sum(v.values())
        return 2 * best - total if best >= MOST * total else -1.0

    members, group, number = [[k] for k in range(count)], np.arange(count), np.zeros(count, int)
    queue = [(-surplus(v), a, b) for a in range(count) for b, v in votes[a].items() if a < b]
    heapq.heapify(queue)
    while queue:
        worth, a, b = heapq.heappop(queue)
        if b not in votes[a] or abs(surplus(votes[a][b]) + worth) > 1e-9:
            continue  # it has changed since
        if -worth < max(1, MUCH * min(1, len(members[a]) / SMALL, len(members[b]) / SMALL)):
            continue
        if len(members[a]) < len(members[b]):
            a, b = b, a
        d = max(votes[a][b], key=votes[a][b].get)
        number[members[b]] += d
        group[members[b]] = a
        members[a] += members[b]
        members[b] = []
        del votes[a][b], votes[b][a]
        for c, v in votes[b].items():
            for z, w in v.items():
                votes[a][c][z + d] = votes[a][c].get(z + d, 0) + w
                votes[c][a][-z - d] = votes[c][a].get(-z - d, 0) + w
            del votes[c][b]
            heapq.heappush(queue, (-surplus(votes[a][c]), min(a, c), max(a, c)))
        votes[b].clear()
    return group, number


def settled(number: np.ndarray, first: np.ndarray, second: np.ndarray, turns: np.ndarray, weight: np.ndarray) -> np.ndarray:
    """The numbers of turns after all regions have been moved by one turn that fit the links better there. Which tiles make up the
    best such region is told by a minimum cut. A link that a move could mend counts for it as if only one of its ends moved."""
    n, weight, idle, step = len(number), np.round(weight * 100).astype(np.int64), 0, 1
    fit = weight[number[second] - number[first] == turns].sum()
    while idle < 2:
        off = number[second] - number[first] - turns
        kept, short, long = off == 0, off == -step, off == step
        gain = np.zeros(n, np.int64)  # of moving a tile
        for at, sign in ((short, 1), (long, -1)):
            np.add.at(gain, second[at], sign * weight[at])
            np.add.at(gain, first[at], -sign * weight[at])
        rise, fall = np.flatnonzero(gain > 0), np.flatnonzero(gain < 0)
        a = np.r_[first[kept], second[kept], np.full(len(rise), n), fall]
        b = np.r_[second[kept], first[kept], rise, np.full(len(fall), n + 1)]
        ways = coo_matrix((np.r_[weight[kept], weight[kept], gain[rise], -gain[fall]], (a, b)), (n + 2, n + 2)).tocsr().astype(np.int32)
        left = ways - maximum_flow(ways, n, n + 1).flow
        left.data = np.maximum(left.data, 0)
        left.eliminate_zeros()
        region = breadth_first_order(left, n, return_predecessors=False)
        moved = number.copy()
        moved[region[region < n]] += step
        better = weight[moved[second] - moved[first] == turns].sum()
        if better > fit:
            number, fit, idle = moved, better, 0
        else:
            idle += 1
        step = -step
    return number


def count_turns(sheets: list[Sheet], outward: int = 0) -> tuple[list[Sheet], dict, Count]:
    """One count of turns for all sheets -> the sheets with their angles, on upright grids; where they lie on each other; and
    the count. outward: which way the scroll winds, as in `Count`, if that is known. If it is not, it winds the way that fits
    more of what the links say; if they do not tell, the way on which the strip gets further away from the middle, which is
    little more than a guess."""
    line, turned, stacks, first = aside(middle_line(sheets), sheets), [], [], max((int(s.parts.max()) for s in sheets), default=0)
    for _, stack in groupby(sheets, key=lambda s: s.surface):
        for stack in one_way(sorted(stack, key=lambda s: s.number), line, first):
            stack, side = upright(stack, line)
            stacks += [(len(turned), side)] * len(stack)
            turned += stack
    sheets, meet, middle = turned, meetings(turned, stacks), bool(np.abs(line[1]).max() < FAR / 2)
    tiles = cut_in_tiles(sheets)
    count = max((int(t.max()) for t in tiles), default=-1) + 1
    if not count:
        return sheets, meet, Count(tiles, np.zeros(0, int), np.zeros(0, int), outward or 1, (0.0, 0.0), middle, {name: (0, 0, 0) for name in SURE}, stacks)
    kind, first, second, turns, further, places = links(sheets, tiles, meet, stacks)
    weight = np.zeros(len(places))
    for name, (sure, enough) in SURE.items():
        weight[kind == name] = np.maximum(sure - FURTHER * np.maximum(np.abs(further[kind == name]) - 2, 0), 0) * np.minimum(1, places[kind == name] / enough)
    certain = [t >= 0 for t in tiles]
    tile, angle, distance = (np.concatenate(k) for k in zip(*((t[c], s.angle[c], around(s.points, line)[1][c]) for s, t, c in zip(sheets, tiles, certain))))
    found = {}
    for way in (-1, 1):
        group, number = join_tiles(count, first, second, turns + way * further, weight)
        one = group[first] == group[second]
        number = settled(number, first[one], second[one], (turns + way * further)[one], weight[one])
        same = one & (number[second] - number[first] == turns + way * further)
        largest = group[tile] == np.bincount(group[tile]).argmax()
        further_out = np.cov(way * (number[tile] + angle)[largest], distance[largest])[0, 1]
        found[way] = round(float(weight[same].sum()), 3), further_out, group, number, one, same
    outward = outward or max(found, key=lambda way: found[way][:2])
    (this, _, group, number, one, same), (other, *_) = found[outward], found[-outward]
    told = {name: tuple(int(places[(kind == name) & k].sum()) for k in (same, one & ~same, ~one)) for name in SURE}
    return sheets, meet, Count(tiles, group, number, outward, (this, other), middle, told, stacks)


def longest_strip(sheets: list[Sheet], count: Count) -> np.ndarray:
    """Certain places on the longest strip, one of every THIN x THIN grid points: z, y, x and the turn, counted outwards from
    its inner end [n, 4]."""
    thin = (slice(None, None, THIN),) * 2
    tile = np.concatenate([t[thin].ravel() for t in count.tiles])
    places = np.concatenate([np.c_[s.points[thin].reshape(-1, 3), s.angle[thin].ravel()] for s in sheets])[tile >= 0]
    tile = tile[tile >= 0]
    if not len(tile):
        return places
    places[:, 3] = count.outward * (count.number[tile] + places[:, 3])
    places = places[count.group[tile] == np.bincount(count.group[tile]).argmax()]
    return places - [0, 0, 0, np.floor(places[:, 3].min())]
