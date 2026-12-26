"""The sheets of many surfaces of one scroll, put together to pages.

Every rough surface covers one turn of the scroll over a part of its height, and neighbours overlap. The stacks found
around two of them know nothing of each other. Where a certain part of one lies on a certain part of the other, both are
the same sheet, and from there on they belong to one page. A scroll is one long sheet, so a page may follow it for
several turns: where one turn ends, it goes on with the next sheet of the stack. Every part has its place on the page.
Two parts that cover the same stretch of the scroll and do not lie on each other are different turns, and no page may
hold both in one place, whatever way leads from one to the other. Parts that a gap divides belong together only if two
surfaces, each on its own, say so. All pieces of a page are then laid flat together, so that they meet without a seam.

    sheetstack-join sheets/PHerc0800 pages/PHerc0800
"""
from __future__ import annotations

import argparse
import json
import os
from collections import defaultdict
from dataclasses import dataclass, replace
from functools import cached_property

import numpy as np
import tifffile
from scipy.interpolate import LinearNDInterpolator
from scipy.ndimage import distance_transform_edt, gaussian_filter, label, map_coordinates
from scipy.spatial import Delaunay, cKDTree

from .even import TORN, directions, lay_flat_graph
from .follow import pairs
from .surface import at_places, normals, quad_areas, refine, unit, write_tifxyz

ON = 4.5  # voxels: nearer than that, two surfaces are on the same sheet; the next sheet is more than twice as far away
NEAR = 45.0  # voxels: how far around a place other sheets are looked for
SHARED = 12  # grid points two parts must share before they say anything about each other
ENOUGH = 100  # grid points a surface must have on both sides of a gap before it says that they are on one sheet
AROUND = 15  # grid points: so far around its certain places a sheet is shown on a page
SLACK, DRIFT = 20, 0.05  # grid points, and share of the way: so far off the rough places on a page may be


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


@dataclass
class Meeting:
    """Two parts that cover the same stretch of the scroll."""

    a: int
    b: int
    places: int  # grid points they share
    on: int  # at so many of them they lie on each other
    at_a: np.ndarray  # the middle of these grid points, row and column on the sheet of either
    at_b: np.ndarray
    turn: np.ndarray  # [2, 2]: how the grid of b is turned against that of a


@dataclass
class Page:
    points: np.ndarray
    mask: np.ndarray
    certain: np.ndarray
    chance: np.ndarray  # chance that a certain place is on the right sheet
    source: np.ndarray  # the piece that counts most at a place: 1 = the first of `pieces`
    pieces: list[Sheet]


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


def one_turn(offset: np.ndarray) -> np.ndarray:
    """Places of two sheets that meet, by how far their grids are off against each other [n, 2] -> a number for each. Where
    a sheet meets another in two turns of the scroll, the offset differs by the length of a turn."""
    number = np.zeros(len(offset), int)
    for v in offset.T:
        order = np.argsort(v)
        step = np.empty(len(v), int)
        step[order] = np.r_[0, np.cumsum(np.diff(v[order]) > SLACK)]
        number = np.unique(np.stack([number, step], -1), axis=0, return_inverse=True)[1].ravel()
    return number


class Cloud:
    """Certain grid points of a sheet, or of one end of it, ready to be looked up."""

    def __init__(self, sheet: int, index: np.ndarray, points: np.ndarray):
        self.sheet, self.index, self.points = sheet, index, points[index]
        self.low, self.high = (self.points.min(0), self.points.max(0)) if len(index) else (np.full(3, np.inf), np.full(3, -np.inf))

    @cached_property
    def tree(self) -> cKDTree:
        return cKDTree(self.points)


def relations(sheets: list[Sheet]) -> tuple[list[Meeting], dict]:
    """All meetings of two certain parts, one for every turn of the scroll in which they meet. And for sheets that lie on
    each other the grid points that meet: {(sheet, sheet): [row, column, row, column]}."""
    meetings, meet = [], defaultdict(list)
    where = [np.argwhere(s.parts > 0) for s in sheets]
    points = [s.points[tuple(w.T)] for s, w in zip(sheets, where)]
    parts = [s.parts[tuple(w.T)] for s, w in zip(sheets, where)]
    frames = [np.stack(directions(s.points / s.spacing[0]), 1).reshape(*s.mask.shape, 2, 3)[tuple(w.T)] for s, w in zip(sheets, where)]

    def add(i, j, here, there, on, step=np.zeros(3)):
        """The certain grid points `here` of sheet i and `there` of sheet j are the same places of the scroll, but for a small
        step from one to the other."""
        at_a = where[i][here] + (frames[i][here] @ (step / sheets[i].spacing[0])[..., None])[..., 0]
        at_b = where[j][there].astype(float)
        turned = np.einsum("nik,njk->nij", frames[i][here], frames[j][there])
        kinds = np.stack([parts[i][here], parts[j][there], one_turn(at_a - at_b @ nearest_turn(turned.sum(0)).T)], -1)
        found, kind = np.unique(kinds, axis=0, return_inverse=True)
        order = np.argsort(kind.ravel(), kind="stable")
        for (a, b, _), k in zip(found.tolist(), np.split(order, np.cumsum(np.bincount(kind.ravel()))[:-1])):
            if a != b:
                x, y = at_a[k].mean(0), at_b[k].mean(0)
                # their directions tell how one grid is turned against the other, and the places do, if they lie far apart
                turn = nearest_turn(100 * turned[k].sum(0) + (at_a[k] - x).T @ (at_b[k] - y))
                meetings.append(Meeting(a, b, len(k), int(on[k].sum()), x, y, turn))
        if on.any():
            meet[i, j].append(np.concatenate([where[i][here], where[j][there]], 1)[on])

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
        normal = between(*(sheets[c.sheet].normal[tuple(where[c.sheet][k].T)] for c, k in ((a, here), (b, there))))
        apart = (step * normal).sum(-1)
        beside = np.linalg.norm(step - apart[:, None] * normal, axis=-1) < reach * max(sheets[b.sheet].spacing)
        if beside.any():
            add(a.sheet, b.sheet, here[beside], there[beside], np.abs(apart[beside]) < ON, step[beside])

    clouds = [Cloud(i, np.arange(len(p)), p) for i, p in enumerate(points)]
    ends = [[[Cloud(i, np.flatnonzero(end), p) for end in (w[:, axis] < n / 3, w[:, axis] >= 2 * n / 3)] for axis, n in enumerate(s.parts.shape)] for i, (s, w, p) in enumerate(zip(sheets, where, points))]
    for i, a in enumerate(sheets):
        number = np.zeros(a.parts.shape, int)
        number[tuple(where[i].T)] = clouds[i].index
        for j, b in enumerate(sheets[i:], i):
            if a.surface != b.surface:
                compare(clouds[i], clouds[j])
                continue
            if i != j:  # one stack, one grid: the same grid point is the same place on another sheet
                there = np.flatnonzero(a.parts[tuple(where[j].T)] > 0)
                if len(there):
                    add(i, j, number[tuple(where[j][there].T)], there, np.zeros(len(there), bool))
            for (first, last), (begin, end) in zip(ends[i], ends[j]):  # where a stack has gone once round the scroll, its ends meet
                compare(last, begin, 2)
                if i != j:
                    compare(first, end, 2)
    return meetings, {k: np.concatenate(v) for k, v in meet.items()}


def nearest_turn(a: np.ndarray) -> np.ndarray:
    """The matrix that only turns (and mirrors) and is nearest to a given one [2, 2]."""
    left, _, right = np.linalg.svd(a)
    return left @ right


def off(one: np.ndarray, two: np.ndarray, way: float | np.ndarray) -> np.ndarray:
    """Are two places on a page not the same, as far as the rough places tell after such a way?"""
    return np.linalg.norm(one - two, axis=-1) > SLACK + DRIFT * way


class Grouping:
    """Which page every part belongs to, and where on that page it lies, roughly: `turn` and `shift` take the rows and
    columns of its sheet to those of the page."""

    def __init__(self, count: int, meetings: list[Meeting]):
        self.page = np.arange(count)
        self.members = [[k] for k in range(count)]
        self.turn = np.repeat(np.eye(2)[None], count, 0)
        self.shift = np.zeros((count, 2))
        self.against: list[list[Meeting]] = [[] for _ in range(count)]  # for every page: where its parts meet other sheets
        for m in meetings:
            if m.places >= SHARED and m.on <= 0.2 * m.places:
                self.against[m.a].append(m)
                self.against[m.b].append(m)

    def place(self, part, at) -> np.ndarray:
        return (self.turn[part] @ np.asarray(at)[..., None])[..., 0] + self.shift[part]

    def fits(self, m: Meeting) -> bool:
        """Do two parts of one page lie on each other there as they do in the scroll?"""
        return not off(self.place(m.a, m.at_a), self.place(m.b, m.at_b), 0)

    def merge(self, a: int, b: int, turn: np.ndarray, at_a: np.ndarray, at_b: np.ndarray) -> bool:
        """Put the page of part b on that of part a, its place `at_b` on `at_a`. Not if two sheets would lie in one place."""
        p, q = self.page[a], self.page[b]
        if len(self.members[p]) < len(self.members[q]):
            return self.merge(b, a, turn.T, at_b, at_a)
        here = self.place(a, at_a)
        turn = self.turn[a] @ turn @ self.turn[b].T
        shift = here - turn @ self.place(b, at_b)
        for m in min(self.against[p], self.against[q], key=len):
            if self.page[m.a] == p and self.page[m.b] == q:
                one, two = self.place(m.a, m.at_a), self.place(m.b, m.at_b)
            elif self.page[m.a] == q and self.page[m.b] == p:
                one, two = self.place(m.b, m.at_b), self.place(m.a, m.at_a)
            else:
                continue
            two = turn @ two + shift
            if not off(one, two, np.linalg.norm(one - here) + np.linalg.norm(two - here)):
                return False
        k = self.members[q]
        self.turn[k] = turn @ self.turn[k]
        self.shift[k] = self.shift[k] @ turn.T + shift
        self.page[k] = p
        self.members[p] += k
        self.against[p] += [m for m in self.against[q] if self.page[m.a] != self.page[m.b]]
        self.members[q], self.against[q] = [], []
        return True


def group(sheets: list[Sheet], meetings: list[Meeting]) -> tuple[Grouping, dict]:
    """The page of every part and its place there. And at how many places parts that lie on each other were joined, could
    not be joined because stronger evidence is against it, or remained unclear."""
    pages = Grouping(max((int(s.parts.max()) for s in sheets), default=0) + 1, meetings)
    places = dict(joined=0, refused=0, unclear=0)
    for m in sorted(meetings, key=lambda m: -m.on):
        if m.places >= SHARED and m.on >= 0.8 * m.places:
            joined = pages.fits(m) if pages.page[m.a] == pages.page[m.b] else pages.merge(m.a, m.b, m.turn, m.at_a, m.at_b)
            places["joined" if joined else "refused"] += m.on
        elif m.places < SHARED or m.on > 0.2 * m.places:
            places["unclear"] += m.on

    # Parts of one sheet of a stack that are not connected: across a place where nothing can be seen the count of the
    # sheets may have slipped. They belong together where two surfaces, each on its own, have them on one sheet, and none
    # has them on two.
    names = sorted({s.surface for s in sheets})
    known = [(names.index(s.surface), s.number, k, n, *np.argwhere(s.parts == k).mean(0)) for s in sheets for k, n in zip(*(a.tolist() for a in np.unique(s.parts[s.parts > 0], return_counts=True)))]
    if not known:
        return pages, places
    surface, number, part, size = np.array([k[:4] for k in known], int).T
    middle = np.array([k[4:] for k in known])
    first = np.r_[np.flatnonzero(np.diff(surface, prepend=-1)), len(surface)]  # all pairs of parts of one stack
    i, j = np.concatenate([a + np.stack(np.triu_indices(b - a, 1)) for a, b in zip(first, first[1:])], 1)
    changed = True
    while changed:
        changed, found = False, []
        a, b = pages.page[part[i]], pages.page[part[j]]
        swap = a > b
        one, two = np.where(swap, j, i), np.where(swap, i, j)  # the part on the page with the lower number comes first
        a, b = np.minimum(a, b), np.maximum(a, b)
        same = number[one] == number[two]
        k = np.flatnonzero((a != b) & same)
        votes = np.unique(np.stack([a[k], b[k], surface[one[k]]], -1), axis=0)
        both, times = np.unique(votes[:, :2], axis=0, return_counts=True)
        wanted = {tuple(p) for p in both[times > 1].tolist()}
        order = np.lexsort((b, a))
        starts = np.flatnonzero(np.r_[True, (np.diff(a[order]) != 0) | (np.diff(b[order]) != 0)]) if len(order) else np.zeros(0, int)
        for first, last in zip(starts, np.r_[starts[1:], len(order)]):
            k = order[first:last]
            if (int(a[k[0]]), int(b[k[0]])) in wanted:
                vote = agreed(pages, *(q[k] for q in (surface[one], part[one], part[two], size[one], size[two], same, (middle[one] + middle[two]) / 2)))
                if vote:
                    found.append((*vote[:2], int(a[k[0]]), int(b[k[0]]), vote[2]))
        touched = set()
        for *_, p, q, (one_, two_, at) in sorted(found, key=lambda f: f[:4], reverse=True):
            if p not in touched and q not in touched and pages.merge(one_, two_, np.eye(2), at, at):
                touched |= {p, q}
                changed = True
    return pages, places


def agreed(pages: Grouping, surface, one, two, size_one, size_two, same, middle):
    """Pairs of parts, each pair on one grid; the first parts are on one page, the second ones on another. How do the two
    pages lie to each other, if two surfaces say the same and none denies it? -> how many surfaces, grid points, and the
    pair to go by"""
    here, there = pages.place(one, middle), pages.place(two, middle)
    for k in sorted(np.flatnonzero(same), key=lambda k: -min(size_one[k], size_two[k]))[:3]:
        turn = pages.turn[one[k]] @ pages.turn[two[k]].T
        moved = (there - there[k]) @ turn.T + here[k]
        fit = ~off(here, moved, np.linalg.norm(here - here[k], axis=-1))
        votes = []
        for s in np.unique(surface[fit]):
            mine = fit & (surface == s)
            if same[mine].all():
                votes.append(min(sum(dict(zip(p[mine].tolist(), n[mine].tolist())).values()) for p, n in ((one, size_one), (two, size_two))))
            elif not same[mine].any():
                votes.append(-1)
        if votes and min(votes) >= 0 and sum(n >= ENOUGH for n in votes) >= 2:
            return len(votes), sum(votes), (int(one[k]), int(two[k]), middle[k])
    return None


def cut_out(sheets: list[Sheet], pages: Grouping, page: int, meet: dict) -> tuple[list[Sheet], list[np.ndarray], list]:
    """The pieces of a page: what its sheets show around their certain places; for every piece the certain grid points that
    belong to the page; and the links between the pieces. Two parts of one sheet that lie in different turns of the page,
    because the count of the stack slipped between them, become two pieces."""
    pieces, own, links = [], [], []
    number, corner = np.full(len(pages.page), -1), []
    used = {}
    for i, s in enumerate(sheets):
        parts, sizes = np.unique(s.parts[pages.page[s.parts] == page], return_counts=True)
        parts, sizes = parts[parts > 0], sizes[parts > 0]
        if not len(parts):
            continue
        used[i] = True
        middle = {k: np.argwhere(s.parts == k).mean(0) for k in parts.tolist()}
        groups = []
        for k in parts[np.argsort(-sizes)].tolist():
            for g in groups:
                if any(not off(pages.place(q, middle[k]), pages.place(k, middle[k]), np.linalg.norm(middle[q] - middle[k])) for q in g):
                    g.append(k)
                    break
            else:
                groups.append([k])
        far, at = distance_transform_edt(s.parts == 0, return_indices=True)
        nearest = s.parts[tuple(at)]
        for g in groups:
            shown = s.mask & (far <= AROUND) & np.isin(nearest, g)
            window = tuple(slice(k.min(), k.max() + 1) for k in np.nonzero(shown))
            number[g] = len(pieces)
            corner.append([w.start for w in window])
            own.append(np.isin(s.parts, g)[window])
            pieces.append(replace(s, mask=shown[window], **{k: getattr(s, k)[window] for k in ("points", "normal", "parts", "chance")}))
    for (i, j), at in meet.items():
        if i in used and j in used:
            a, b = sheets[i].parts[tuple(at[:, :2].T)], sheets[j].parts[tuple(at[:, 2:].T)]
            k = (number[a] >= 0) & (number[b] >= 0)
            k[k] = ~off(pages.place(a[k], at[k, :2]), pages.place(b[k], at[k, 2:]), 0)
            for p, q in np.unique(np.stack([number[a[k]], number[b[k]]], -1), axis=0).tolist():
                links.append((p, q, at[k][(number[a[k]] == p) & (number[b[k]] == q)] - (corner[p] + corner[q])))
    return pieces, own, links


def lay_together(sheets: list[Sheet], links: list[tuple[int, int, np.ndarray]], every: int) -> list[tuple[np.ndarray, np.ndarray]]:
    """Every `every`-th grid point of all sheets on one flat page -> row and column of each. links: sheet, sheet, and the
    grid points that meet."""
    size = [s.mask[::every, ::every].shape for s in sheets]
    first = np.cumsum([0] + [h * w for h, w in size])
    points, down, along, a, b, trust, link = [], [], [], [], [], [], []
    for s, n, (h, w) in zip(sheets, first, size):
        p = s.points[::every, ::every] / (every * np.array(s.spacing[0]))
        for k, q in zip((points, down, along), (p.reshape(-1, 3), *directions(p))):
            k.append(q)
        k, l = pairs(h, w)
        sound = s.mask[::every, ::every].ravel() + 1e-3
        a.append(n + k), b.append(n + l), trust.append(np.minimum(sound[k], sound[l])), link.append(np.zeros(len(k), bool))
    for i, j, meet in links:
        k = np.minimum(np.round(meet / every).astype(int), np.array(size[i] + size[j]) - 1)
        k = np.unique(np.stack([first[i] + k[:, 0] * size[i][1] + k[:, 1], first[j] + k[:, 2] * size[j][1] + k[:, 3]], -1), axis=0)
        a.append(k[:, 0]), b.append(k[:, 1]), trust.append(np.ones(len(k))), link.append(np.ones(len(k), bool))
    row, column = lay_flat_graph(*(np.concatenate(q) for q in (points, down, along, a, b, trust, link)))
    return [(every * row[n : n + h * w].reshape(h, w), every * column[n : n + h * w].reshape(h, w)) for n, (h, w) in zip(first, size)]


def put_together(sheets: list[Sheet], mine: list[np.ndarray], links: list) -> Page:
    """The pieces of a page laid flat, on one grid. mine: for every piece the certain grid points that belong to the page."""
    every = int(np.ceil((sum(s.mask.size for s in sheets) / 300_000) ** 0.5))
    flat = lay_together(sheets, links, every)
    inside = [s.mask[::every, ::every] for s in sheets]
    low = [min(q[k][m].min() for q, m in zip(flat, inside)) for k in (0, 1)]
    flat = [[q[k] - low[k] + 1 for k in (0, 1)] for q in flat]
    shape = tuple(int(max(q[k][m].max() for q, m in zip(flat, inside))) + 3 for k in (0, 1))
    points, strongest, normal, total, most = (np.zeros((*shape, *k)) for k in ((3,), (3,), (3,), (), ()))
    certain, chance, source = np.zeros(shape, bool), np.zeros(shape), np.zeros(shape, int)
    laid = []
    for number, (s, own, q, m) in enumerate(zip(sheets, mine, flat, inside), 1):
        at = np.stack([q[0][m], q[1][m]], -1)
        window = tuple(slice(int(a), int(b) + 2) for a, b in zip(at.min(0), at.max(0)))
        grid = np.stack(np.meshgrid(*(np.arange(w.start, w.stop, dtype=float) for w in window), indexing="ij"), -1)
        some, triangles = np.argwhere(m), Delaunay(at)
        which = triangles.find_simplex(grid)
        outside = (which < 0) | (np.ptp(some[triangles.simplices], axis=1).max(-1) > 2)[which]  # or between places that are no neighbours
        r, c = np.moveaxis(np.where(outside[..., None], -9, LinearNDInterpolator(triangles, every * some.astype(float))(grid)), -1, 0)
        look = lambda a: map_coordinates(a.astype(np.float32), [r, c], order=1, cval=0)
        here = look(s.mask) > 0.99
        p = at_places(s.points, r, c)
        # near its certain places a piece counts most, near those that belong to another page and at its edge least
        near, foreign = (gaussian_filter(a.astype(np.float32), 2) for a in (own, (s.parts > 0) & ~own))
        edge = np.minimum(distance_transform_edt(np.pad(s.mask, 1))[1:-1, 1:-1] / 6, 1)
        weight = here * look((0.02 + near) * np.maximum(1 - 2 * foreign, 0.01) * edge)
        points[window] += weight[..., None] * p
        total[window] += weight
        more = weight > most[window]
        strongest[window][more], source[window][more], most[window][more] = p[more], number, weight[more]
        normal[window][more] = at_places(s.normal, r[more], c[more])
        sure = here & (map_coordinates(own.astype(np.uint8), [np.round(r), np.round(c)], order=0, cval=0) > 0)
        laid.append((window, p, sure, look(s.chance)))
    mask = total > 0
    points /= np.maximum(total, 1e-12)[..., None]
    apart = mask & (np.linalg.norm(points - strongest, axis=-1) > ON)  # pieces that are not on the same sheet here
    points[apart] = strongest[apart]
    for window, p, sure, right in laid:
        sure &= mask[window] & (np.linalg.norm(p - points[window], axis=-1) < ON)
        certain[window] |= sure
        chance[window] = np.maximum(chance[window], np.where(sure, right, 0))
    worth, open_ = certain + most / max(most.max(), 1e-12), np.zeros(shape, bool)
    for axis in (0, 1):  # where two pieces do not go on in each other, the page stays open
        a, b = (tuple(k if axis == q else slice(None) for q in (0, 1)) for k in (slice(None, -1), slice(1, None)))
        step = points[b] - points[a]
        leap = np.abs((step * between(normal[a], normal[b])).sum(-1)) > ON
        leap = mask[a] & mask[b] & (leap | (np.linalg.norm(step, axis=-1) > TORN * sheets[0].spacing[axis]))
        open_[a] |= leap & (worth[a] < worth[b])
        open_[b] |= leap & (worth[a] >= worth[b])
    mask &= ~open_
    islands, _ = label(mask, np.ones((3, 3)))
    mask &= np.isin(islands, islands[certain & mask])
    certain &= mask
    return Page(points, mask, certain, np.where(certain, chance, 0), source, sheets)


def pages(sheets: list[Sheet], least: int = 300, log=None):
    """All pages made of at least two sheets, with at least so many certain grid points, the largest first."""
    meetings, meet = relations(sheets)
    found, places = group(sheets, meetings)
    if log:
        log("certain parts of two surfaces lie on each other at {joined} grid points that were joined, {refused} that were not because stronger evidence is against it, {unclear} that remain unclear".format(**places))
    size, pieces = defaultdict(int), defaultdict(int)
    for s in sheets:
        for k, n in zip(*(a.tolist() for a in np.unique(found.page[s.parts[s.parts > 0]], return_counts=True))):
            size[k] += n
            pieces[k] += 1
    for k in sorted(size, key=size.get, reverse=True):
        if size[k] >= least and pieces[k] > 1:
            yield put_together(*cut_out(sheets, found, k, meet))


def save(page: Page, folder: str, voxel_um: float, maps=None, finer: int = 1) -> dict:
    """The page as a tifxyz folder, like the sheets; source.tif tells which piece a place was taken from. maps: for a
    flat picture of the page. finer: as in `Maps`."""
    spacing, cm2 = page.pieces[0].spacing, (voxel_um * 1e-4) ** 2
    pieces = [f"{s.surface} {s.number:+d}" for s in page.pieces]
    meta = write_tifxyz(folder, page.points, page.mask, spacing, voxel_um, finer, pieces=pieces, certain_cm2=float(quad_areas(page.points, page.certain).sum() * cm2))
    for name, a in (("mask", 255 * page.certain), ("chance", 255 * page.chance), ("source", page.source)):
        tifffile.imwrite(os.path.join(folder, f"{name}.tif"), a.astype(np.uint16 if a.max() > 255 else np.uint8), compression="zlib")
    if maps is not None:
        from .pipeline import picture, seen_flat

        corner = np.argwhere(page.mask).min(0)
        points, mask = refine(page.points, page.mask, spacing)
        rows, columns = np.meshgrid(*(k + 4 * np.arange(n) / s for k, n, s in zip(corner, mask.shape, spacing)), indexing="ij")
        sure = map_coordinates(page.certain.astype(np.uint8), [rows, columns], order=0, mode="nearest") > 0
        picture(seen_flat(maps.scan, maps.coarser(maps.scan), points, mask), sure).save(os.path.join(folder, "flat.jpg"), quality=80)
    return meta


def main():
    p = argparse.ArgumentParser(prog="sheetstack-join", description="Put the sheets of many surfaces of one scroll together to pages.")
    p.add_argument("sheets", help="folder with the stacks of one scroll, as sheetstack wrote them")
    p.add_argument("out", help="folder for the pages")
    p.add_argument("--only", nargs="*", help="names of surfaces (default: all)")
    p.add_argument("--least", type=float, default=1.0, help="certain papyrus a page must have, in cm2 (default 1)")
    p.add_argument("--no-flat", action="store_true", help="no flat picture of the pages, for which the scan is read once more")
    a = p.parse_args()
    sheets = read(a.sheets, a.only)
    if not sheets:
        p.error(f"no sheets in {a.sheets}")
    with open(os.path.join(a.sheets, f"{sheets[0].surface}.json")) as f:
        report = json.load(f)
    um, maps = report["voxel_um"], None
    if "scan" in report.get("maps", {}) and not a.no_flat:
        from .opendata import Addresses
        from .pipeline import Maps

        maps = Maps.open(Addresses(voxel_um=um, **report["maps"]))
    least = a.least / (um * 1e-4) ** 2 / np.prod(sheets[0].spacing)
    for number, page in enumerate(pages(sheets, least, print), 1):
        meta = save(page, os.path.join(a.out, f"page{number:03d}"), um, maps, report.get("finer", 1))
        if maps:
            maps.forget()
        high, wide = (n * s * um / 1e4 for n, s in zip(page.mask.shape, page.pieces[0].spacing))
        print(f"{meta['name']}: {high:.1f} x {wide:.1f} cm, {meta['certain_cm2']:.2f} of {meta['area_cm2']:.2f} cm2 certain, from {', '.join(meta['pieces'])}", flush=True)


if __name__ == "__main__":
    main()
