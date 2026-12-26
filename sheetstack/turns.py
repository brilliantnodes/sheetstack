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
from scipy.ndimage import distance_transform_edt, gaussian_filter1d, median_filter
from scipy.spatial import cKDTree

from .surface import normals, unit

ON = 4.5  # voxels: nearer than that, two surfaces are on the same sheet; the next sheet is more than twice as far away
NEAR = 45.0  # voxels: how far around a place other sheets are looked for
TILE = 32  # grid points along each side of a tile
HOLLOW = 0.005  # a ring encloses more than this share of its squared length; a circle encloses 0.08, a flat line nothing
FAR = 1e6  # voxels: so far away is the middle line of sheets that do not go round one
SURE = {  # logarithm of the odds that a link is right, and the number of grid points that takes
    "part": (6.0, 8),  # tiles of one part, side by side
    "on": (6.0, 60),  # tiles that lie on each other
    "next": (4.5, 60),  # tiles of neighbouring sheets, one above the other
    "beyond": (2.5, 60),  # the same with sheets in between that are not certain there
}
CLEAR = 10.0  # so much more must the links weigh that fit one way for a scroll to wind than those that fit the other: two of the surest kind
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
    links: dict  # kind of link -> grid points that say the same as the count, that say something else, that link two groups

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
            if not mask.any():
                continue
            with open(os.path.join(at, "meta.json")) as f:
                scale = json.load(f)["scale"]
            points = nearest_inside((points + 0.5) / finer - 0.5, mask)
            parts = np.where(parts > 0, parts.astype(np.int64) + count, 0)
            count = max(count, int(parts.max()))
            sheets.append(Sheet(name, number, points, mask, normals(points, 0.7), parts, chance / 255, (1 / scale[0] / finer, 1 / scale[1] / finer)))
    return sheets


# ------------------------------------------------------------------------------------------------ where sheets lie on each other


class Cloud:
    """Certain grid points of a sheet, or of one end of it, ready to be looked up."""

    def __init__(self, sheet: int, index: np.ndarray, points: np.ndarray):
        self.sheet, self.index, self.points = sheet, index, points[index]
        self.low, self.high = (self.points.min(0), self.points.max(0)) if len(index) else (np.full(3, np.inf), np.full(3, -np.inf))

    @cached_property
    def tree(self) -> cKDTree:
        return cKDTree(self.points)


def meetings(sheets: list[Sheet]) -> dict[tuple[int, int], np.ndarray]:
    """Where certain parts of two sheets lie on each other: {(sheet, sheet): [row, column, row, column]}, the grid points that
    meet. They may be sheets of two stacks, or of one stack that has gone once round the scroll."""
    found = defaultdict(list)
    where = [np.argwhere(s.parts > 0) for s in sheets]
    points = [s.points[tuple(w.T)] for s, w in zip(sheets, where)]
    normal = [s.normal[tuple(w.T)] for s, w in zip(sheets, where)]

    def compare(a: Cloud, b: Cloud, reach: float = 0.8):
        """reach: how far beside each other two grid points may be, in steps of the grid."""
        low, high = np.maximum(a.low, b.low) - NEAR, np.minimum(a.high, b.high) + NEAR
        if (low >= high).any():
            return
        inside = np.flatnonzero(((a.points > low) & (a.points < high)).all(-1))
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

    clouds = [Cloud(i, np.arange(len(p)), p) for i, p in enumerate(points)]
    ends = [[[Cloud(i, np.flatnonzero(end), p) for end in (w[:, axis] < n / 3, w[:, axis] >= 2 * n / 3)] for axis, n in enumerate(s.parts.shape)] for i, (s, w, p) in enumerate(zip(sheets, where, points))]
    low, high = (np.array([getattr(c, k) for c in clouds]) for k in ("low", "high"))
    for i, a in enumerate(sheets):
        for j in i + np.flatnonzero(((low[i:] - NEAR < high[i]) & (high[i:] + NEAR > low[i])).all(-1)):
            if a.surface != sheets[j].surface:
                compare(clouds[i], clouds[j])
                continue
            for (first, last), (begin, end) in zip(ends[i], ends[j]):
                compare(last, begin, 2)
                if i != j:
                    compare(first, end, 2)
    return {k: np.concatenate(v) for k, v in found.items()}


# --------------------------------------------------------------------------------------------------- the angle around the middle


def middle_line(sheets: list[Sheet]) -> tuple[np.ndarray, np.ndarray]:
    """The middle of the scroll: heights, and y and x at each of them. There it lies in the middle of the smallest rings that
    sheets form. If no sheet goes all the way round, there is no need to know it, and it is put far away on one side."""
    rings = []
    for s in sheets:
        for points, mask in ((s.points, s.mask), (s.points.swapaxes(0, 1), s.mask.T)) if s.number == 0 else ():
            for p, m in zip(points[::2], mask[::2]):
                if m.mean() > 0.9:
                    q = p[m, 1:]
                    middle = (q.min(0) + q.max(0)) / 2
                    angle, step = np.unwrap(np.arctan2(*(q - middle).T)), np.roll(q, -1, 0) - q
                    area = abs((q[:, 0] * step[:, 1] - q[:, 1] * step[:, 0]).sum()) / 2
                    level = np.ptp(p[m, 0]) < np.ptp(q, axis=0).max()  # not a line that goes up the scroll
                    if level and abs(angle[-1] - angle[0]) > 0.95 * 2 * np.pi and area > HOLLOW * np.linalg.norm(step, axis=1).sum() ** 2:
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


def around(points: np.ndarray, line: tuple[np.ndarray, np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    """The angle around the middle line at every point of a grid, in turns and without a leap, and the distance from it."""
    y, x = (points[..., k + 1] - np.interp(points[..., 0], line[0], line[1][:, k]) for k in (0, 1))
    angle = np.unwrap(np.arctan2(y, x) / (2 * np.pi), axis=1, period=1)
    leaps = np.round(np.median(angle[:-1] - angle[1:], axis=1))
    return angle + np.r_[0, np.cumsum(leaps)][:, None], np.hypot(y, x)


def upright(stack: list[Sheet], line: tuple[np.ndarray, np.ndarray]) -> tuple[list[Sheet], int]:
    """The sheets of one stack with their angles, on a grid whose rows go up the scroll and whose columns go round it with the
    angle. And 1 if the sheets with the higher numbers lie further out, otherwise -1."""
    middle = min(stack, key=lambda s: abs(s.number))
    z, angle = middle.points[..., 0], around(middle.points, line)[0]
    across = abs(np.median(np.diff(z, axis=1))) > abs(np.median(np.diff(z, axis=0)))
    if across:
        z, angle = z.T, angle.T
    down, along = (-1 if np.median(np.diff(a, axis=k)) < 0 else 1 for k, a in enumerate((z, angle)))
    turned = lambda a: (a.swapaxes(0, 1) if across else a)[::down, ::along]
    out, angle = [], angle[::down, ::along]
    for s in stack:
        s = replace(s, **{k: turned(getattr(s, k)) for k in ("points", "mask", "normal", "parts", "chance")}, spacing=s.spacing[::-1] if across else s.spacing)
        own = around(s.points, line)[0]
        out.append(replace(s, angle=own + np.round(np.median(angle - own))))
    first, last = out[0], out[-1]
    further = around(last.points, line)[1] - around(first.points, line)[1]
    return out, -1 if np.median(further[first.mask & last.mask] if (first.mask & last.mask).any() else further) < 0 else 1


# -------------------------------------------------------------------------------------------------------------- the count


def cut_in_tiles(sheets: list[Sheet]) -> list[np.ndarray]:
    """For every sheet the number of the tile at every grid point, -1 where nothing is certain."""
    out, count = [], 0
    for s in sheets:
        tile, at = np.full(s.parts.shape, -1), np.nonzero(s.parts)
        if len(at[0]):
            key = np.ravel_multi_index((s.parts[at], at[0] // TILE, at[1] // TILE), (s.parts.max() + 1, *(n // TILE + 1 for n in s.parts.shape)))
            found, k = np.unique(key, return_inverse=True)
            tile[at] = count + k
            count += len(found)
        out.append(tile)
    return out


def links(sheets: list[Sheet], tiles: list[np.ndarray], meet: dict, outside: list[int]) -> list[tuple]:
    """What is known about pairs of tiles: (kind, first tile, second tile, turns from the first to the second, sheets that the
    second lies further out, grid points). outside: for every sheet, whether the higher numbers of its stack lie outside."""
    count, found = max((int(t.max()) for t in tiles), default=-1) + 1, []

    def add(kind, a, b, turns, further):
        a, b, turns, further = (np.broadcast_to(v, a.shape) for v in (a, b, turns, further))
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
    for _, stack in groupby(range(len(sheets)), key=lambda i: sheets[i].surface):
        stack = sorted(stack, key=lambda i: sheets[i].number)
        for k, i in enumerate(stack):
            free = tiles[i] >= 0  # nothing certain in between
            for j in stack[k + 1 :]:
                here, further = free & (tiles[j] >= 0), sheets[j].number - sheets[i].number
                add("next" if further == 1 else "beyond", tiles[i][here], tiles[j][here], 0, outside[i] * further)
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


def count_turns(sheets: list[Sheet], outward: int = 0) -> tuple[list[Sheet], dict, Count]:
    """One count of turns for all sheets -> the sheets with their angles, on upright grids; where they lie on each other; and
    the count. outward: which way the scroll winds, as in `Count`, if that is known. If it is not, it winds the way that fits
    more of what the links say; if they do not tell, the way on which the strip gets further away from the middle, which is
    little more than a guess."""
    line, turned, outside = middle_line(sheets), [], []
    for _, stack in groupby(sheets, key=lambda s: s.surface):
        stack, side = upright(sorted(stack, key=lambda s: s.number), line)
        turned += stack
        outside += [side] * len(stack)
    sheets, meet = turned, meetings(turned)
    tiles = cut_in_tiles(sheets)
    count = max((int(t.max()) for t in tiles), default=-1) + 1
    if not count:
        return sheets, meet, Count(tiles, np.zeros(0, int), np.zeros(0, int), outward or 1, (0.0, 0.0), {name: (0, 0, 0) for name in SURE})
    kind, first, second, turns, further, places = links(sheets, tiles, meet, outside)
    weight = np.zeros(len(places))
    for name, (sure, enough) in SURE.items():
        weight[kind == name] = sure * np.minimum(1, places[kind == name] / enough)
    certain = [t >= 0 for t in tiles]
    tile, angle, distance = (np.concatenate(k) for k in zip(*((t[c], s.angle[c], around(s.points, line)[1][c]) for s, t, c in zip(sheets, tiles, certain))))
    found = {}
    for way in (-1, 1):
        group, number = join_tiles(count, first, second, turns + way * further, weight)
        one = group[first] == group[second]
        same = one & (number[second] - number[first] == turns + way * further)
        largest = group[tile] == np.bincount(group[tile]).argmax()
        further_out = np.cov(way * (number[tile] + angle)[largest], distance[largest])[0, 1]
        found[way] = round(float(weight[same].sum()), 3), further_out, group, number, one, same
    outward = outward or max(found, key=lambda way: found[way][:2])
    (this, _, group, number, one, same), (other, *_) = found[outward], found[-outward]
    told = {name: tuple(int(places[(kind == name) & k].sum()) for k in (same, one & ~same, ~one)) for name in SURE}
    return sheets, meet, Count(tiles, group, number, outward, (this, other), told)
