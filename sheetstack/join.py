"""The sheets of many surfaces of one scroll, put together to pages.

Every rough surface covers one turn of the scroll over a part of its height, and neighbours overlap. The stacks found
around two of them know nothing of each other. Where a certain part of one lies on a certain part of the other, both are
the same sheet, and from there on they belong to one page. Two parts that cover the same place and do not lie on each
other are different sheets, and no page may hold both, whatever way leads from one to the other. Parts that a gap
divides belong together only if two surfaces, each on its own, say so. All pieces of a page are then laid flat
together, so that they meet without a seam.

    sheetstack-join sheets/PHerc0800 pages/PHerc0800
"""
from __future__ import annotations

import argparse
import json
import os
from collections import defaultdict
from dataclasses import dataclass, replace
from heapq import heappop, heappush
from itertools import combinations

import numpy as np
import tifffile
from scipy.interpolate import LinearNDInterpolator
from scipy.ndimage import distance_transform_edt, gaussian_filter, label, map_coordinates
from scipy.spatial import cKDTree

from .even import TORN, directions, lay_flat_graph
from .follow import pairs
from .surface import at_places, normals, quad_areas, refine, unit, write_tifxyz

ON = 4.5  # voxels: nearer than that, two surfaces are on the same sheet; the next sheet is more than twice as far away
NEAR = 45.0  # voxels: how far around a place other sheets are looked for
SHARED = 12  # grid points two parts must share before they say anything about each other
ENOUGH = 100  # grid points a surface must have on both sides of a gap before it says that they are on one sheet
AROUND = 15  # grid points: so far around its certain places a sheet is shown on a page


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


def relations(sheets: list[Sheet]) -> tuple[dict, dict]:
    """How the certain parts lie to each other: {(part, part): (places they share, places where they lie on each
    other)}. And for sheets of different surfaces that lie on each other the grid points that meet: {(sheet, sheet):
    [row, column, row, column]}."""
    shared, meet = defaultdict(lambda: np.zeros(2, int)), {}
    where = [np.argwhere(s.parts > 0) for s in sheets]
    points = [s.points[tuple(w.T)] for s, w in zip(sheets, where)]
    trees = [cKDTree(p) for p in points]
    boxes = [(p.min(0) - NEAR, p.max(0) + NEAR) if len(p) else (np.full(3, np.inf), np.full(3, -np.inf)) for p in points]

    def add(a, b, on):
        found, at = np.unique(np.stack([a, b], -1), axis=0, return_inverse=True)
        for k, n, m in zip(found.tolist(), np.bincount(at.ravel()), np.bincount(at.ravel(), on)):
            shared[tuple(k)] += (n, int(m))

    for i, a in enumerate(sheets):
        for j, b in enumerate(sheets[i + 1 :], i + 1):
            if a.surface == b.surface:  # one stack, one grid: the same grid point is the same place on another sheet
                both = (a.parts > 0) & (b.parts > 0)
                if both.any():
                    add(a.parts[both], b.parts[both], np.zeros(both.sum()))
                continue
            low, high = np.maximum(boxes[i][0], boxes[j][0]), np.minimum(boxes[i][1], boxes[j][1])
            if (low >= high).any():
                continue
            here = np.flatnonzero(((points[i] > low) & (points[i] < high)).all(-1))
            _, there = trees[j].query(points[i][here], distance_upper_bound=NEAR)
            here, there = here[there < len(points[j])], there[there < len(points[j])]
            if not len(here):
                continue
            at_a, at_b = where[i][here], where[j][there]
            step = points[j][there] - points[i][here]
            # in a bend, the chord between two points of one sheet is upright to the mean of the normals at its ends
            normal = between(a.normal[tuple(at_a.T)], b.normal[tuple(at_b.T)])
            off = (step * normal).sum(-1)
            beside = np.linalg.norm(step - off[:, None] * normal, axis=-1) < 0.8 * max(b.spacing)
            on = beside & (np.abs(off) < ON)
            if beside.any():
                add(a.parts[tuple(at_a[beside].T)], b.parts[tuple(at_b[beside].T)], on[beside])
            if on.any():
                meet[i, j] = np.concatenate([at_a, at_b], 1)[on]
    return dict(shared), meet


def group(sheets: list[Sheet], shared: dict) -> tuple[np.ndarray, dict]:
    """The page every part belongs to (a number per part), and at how many places parts of two surfaces that lie on each
    other were joined, could not be joined because stronger evidence is against it, or remained unclear."""
    count = max((int(s.parts.max()) for s in sheets), default=0) + 1
    names = sorted({s.surface for s in sheets})
    sizes = [(names.index(s.surface), s.number, *np.unique(s.parts[s.parts > 0], return_counts=True)) for s in sheets]
    surface = np.zeros(count, int)
    for of, _, parts, _ in sizes:
        surface[parts] = of
    up = list(range(count))
    against: list[set[int]] = [set() for _ in up]  # parts that are on other sheets

    def page(k):
        while up[k] != k:
            up[k] = k = up[up[k]]
        return k

    def merge(a, b):
        a, b = page(a), page(b)
        if len(against[a]) > len(against[b]):
            a, b = b, a
        if a != b and any(page(k) == b for k in against[a]):
            return False
        up[a] = b
        if a != b:
            against[b] |= against[a]
        return True

    links, places = [], dict(joined=0, refused=0, unclear=0)
    for (a, b), (n, m) in shared.items():
        if n >= SHARED and m >= 0.8 * n:
            links.append((int(m), a, b))
        elif n >= SHARED and m <= 0.2 * n:
            against[a].add(b)
            against[b].add(a)
        elif surface[a] != surface[b]:
            places["unclear"] += int(m)
    for m, a, b in sorted(links, reverse=True):
        places["joined" if merge(a, b) else "refused"] += m

    # Parts of one sheet of a stack that are not connected: across a place where nothing can be seen the count of the
    # sheets may have slipped. They belong together where two surfaces, each on its own, have them on one sheet, and
    # none has them on two.
    changed = True
    while changed:
        changed, votes = False, defaultdict(list)
        has = [defaultdict(lambda: defaultdict(int)) for _ in names]  # for every surface: page -> number of the sheet -> places
        for of, number, parts, areas in sizes:
            for k, n in zip(parts.tolist(), areas.tolist()):
                has[of][page(k)][number] += n
        for here in has:
            for a, b in combinations(sorted(here), 2):
                one, two = here[a], here[b]
                if not one.keys() & two.keys():
                    votes[a, b].append(-1)
                elif len(one) == len(two) == 1:
                    votes[a, b].append(min(*one.values(), *two.values()))
        found = [(len(v), sum(v), a, b) for (a, b), v in votes.items() if min(v) >= 0 and sum(n >= ENOUGH for n in v) >= 2]
        touched = set()
        for *_, a, b in sorted(found, reverse=True):
            if a not in touched and b not in touched and merge(a, b):
                touched |= {a, b}
                changed = True
    return np.array([page(k) for k in up]), places


def rough_places(sheets: list[Sheet], mine: list[np.ndarray], meet: dict) -> dict:
    """Where every part of a page lies on it: {part: (turn, shift)}, for the rows and columns of its sheet. The way goes
    from part to part where they lie on each other, over most places first; the grid of its own sheet tells the place of a
    part only if it lies on no other."""
    ways, tie = defaultdict(list), 0
    frames = [np.stack(directions(s.points / s.spacing[0]), 1).reshape(*s.mask.shape, 2, 3) for s in sheets]
    size = {k: n for s, m in zip(sheets, mine) for k, n in zip(*(a.tolist() for a in np.unique(s.parts[m], return_counts=True)))}

    def way(sure, a, b, turn, shift):
        ways[a].append((sure, b, turn, shift))
        ways[b].append((sure, a, turn.T, -turn.T @ shift))

    for (i, j), at in meet.items():
        parts = np.stack([sheets[i].parts[at[:, 0], at[:, 1]], sheets[j].parts[at[:, 2], at[:, 3]]], -1)
        for a, b in np.unique(parts, axis=0).tolist():
            if a in size and b in size:
                r, c, y, x = at[(parts == (a, b)).all(-1)].T
                left, _, right = np.linalg.svd(np.einsum("nik,njk->ij", frames[i][r, c], frames[j][y, x]))
                turn = left @ right
                way(len(r), a, b, turn, np.array([r.mean(), c.mean()]) - turn @ [y.mean(), x.mean()])
    for s, m in zip(sheets, mine):
        for a, b in combinations(np.unique(s.parts[m]).tolist(), 2):
            way(min(size[a], size[b]) / m.size, a, b, np.eye(2), np.zeros(2))
    first = max(size, key=size.get)
    place, front = {}, [(0, 0, first, np.eye(2), np.zeros(2))]
    while front:
        _, _, a, turn, shift = heappop(front)
        if a in place:
            continue
        place[a] = turn, shift
        for sure, b, t, s in ways[a]:
            if b not in place:
                tie += 1
                heappush(front, (-sure, tie, b, turn @ t, turn @ s + shift))
    return place


def cut_out(sheets: list[Sheet], mine: list[np.ndarray], meet: dict) -> tuple[list[Sheet], list[np.ndarray], list]:
    """The pieces of a page: what its sheets show around their certain places; for every piece the certain grid points
    that belong to the page; and the links between the pieces.

    A page can run on for more than one turn of the scroll. Then it may hold two parts of one sheet of a stack that lie a
    whole turn apart, if the count slipped on the way from one to the other. These become two pieces."""
    used = [i for i, m in enumerate(mine) if m.any()]
    meet = {(used.index(i), used.index(j)): at for (i, j), at in meet.items() if i in used and j in used}
    sheets, mine = [sheets[i] for i in used], [mine[i] for i in used]
    place, number, corner = rough_places(sheets, mine, meet), {}, []
    pieces, own, links = [], [], []

    def lost(a, b, at_a, at_b, far):
        """Do two parts put one point at two places of the page, more than a rough guess may be wrong?"""
        return np.linalg.norm(place[a][0] @ at_a + place[a][1] - place[b][0] @ at_b - place[b][1]) > 20 + 0.1 * far

    for s, m in zip(sheets, mine):
        parts, sizes = np.unique(s.parts[m], return_counts=True)
        middle = {k: np.argwhere(s.parts == k).mean(0) for k in parts.tolist()}
        groups = []
        for k in parts[np.argsort(-sizes)].tolist():
            for g in groups:
                if any(not lost(q, k, middle[k], middle[k], np.linalg.norm(middle[q] - middle[k])) for q in g):
                    g.append(k)
                    break
            else:
                groups.append([k])
        far, at = distance_transform_edt(s.parts == 0, return_indices=True)
        nearest = s.parts[tuple(at)]
        for g in groups:
            shown = s.mask & (far <= AROUND) & np.isin(nearest, g)
            window = tuple(slice(k.min(), k.max() + 1) for k in np.nonzero(shown))
            number.update(dict.fromkeys(g, len(pieces)))
            corner.append([w.start for w in window])
            own.append(np.isin(s.parts, g)[window])
            pieces.append(replace(s, mask=shown[window], **{k: getattr(s, k)[window] for k in ("points", "normal", "parts", "chance")}))
    for (i, j), at in meet.items():
        a, b = (sheets[k].parts[tuple(at[:, q].T)] for k, q in ((i, slice(0, 2)), (j, slice(2, 4))))
        for p, q in np.unique(np.stack([a, b], -1), axis=0).tolist():
            if p in number and q in number:
                here = at[(a == p) & (b == q)]
                if not lost(p, q, here[:, :2].mean(0), here[:, 2:].mean(0), 0):
                    links.append((number[p], number[q], here - (corner[number[p]] + corner[number[q]])))
    return pieces, own, links


def lay_together(sheets: list[Sheet], links: list[tuple[int, int, np.ndarray]], every: int) -> list[tuple[np.ndarray, np.ndarray]]:
    """Every `every`-th grid point of all sheets on one flat page -> row and column of each. links: sheet, sheet, and the
    grid points that meet."""
    size = [s.mask[::every, ::every].shape for s in sheets]
    first = np.cumsum([0] + [h * w for h, w in size])
    points, down, along, a, b, trust = [], [], [], [], [], []
    for s, n, (h, w) in zip(sheets, first, size):
        p = s.points[::every, ::every] / (every * np.array(s.spacing[0]))
        for k, q in zip((points, down, along), (p.reshape(-1, 3), *directions(p))):
            k.append(q)
        k, l = pairs(h, w)
        sound = s.mask[::every, ::every].ravel() + 1e-3
        a.append(n + k), b.append(n + l), trust.append(np.minimum(sound[k], sound[l]))
    for i, j, meet in links:
        k = np.minimum(np.round(meet / every).astype(int), np.array(size[i] + size[j]) - 1)
        k = np.unique(np.stack([first[i] + k[:, 0] * size[i][1] + k[:, 1], first[j] + k[:, 2] * size[j][1] + k[:, 3]], -1), axis=0)
        a.append(k[:, 0]), b.append(k[:, 1]), trust.append(np.ones(len(k)))
    row, column = lay_flat_graph(*(np.concatenate(q) for q in (points, down, along, a, b, trust)))
    return [(every * row[n : n + h * w].reshape(h, w), every * column[n : n + h * w].reshape(h, w)) for n, (h, w) in zip(first, size)]


def put_together(sheets: list[Sheet], mine: list[np.ndarray], meet: dict) -> Page:
    """mine: for every sheet the certain grid points that belong to the page."""
    sheets, mine, links = cut_out(sheets, mine, meet)
    every = 1 if sum(s.mask.size for s in sheets) < 300_000 else 2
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
        r, c = np.meshgrid(*(np.arange(w.start, w.stop, dtype=float) for w in window), indexing="ij")
        r, c = np.moveaxis(np.nan_to_num(LinearNDInterpolator(at, every * np.argwhere(m).astype(float))(r, c), nan=-9), -1, 0)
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
    """All pages with pieces of at least two surfaces and at least so many certain grid points, the largest first."""
    shared, meet = relations(sheets)
    page, places = group(sheets, shared)
    if log:
        log("certain parts of two surfaces lie on each other at {joined} grid points that were joined, {refused} that were not because stronger evidence is against it, {unclear} that remain unclear".format(**places))
    size, surfaces = defaultdict(int), defaultdict(set)
    for s in sheets:
        for k, n in zip(*np.unique(page[s.parts[s.parts > 0]], return_counts=True)):
            size[k] += n
            surfaces[k].add(s.surface)
    for k in sorted(size, key=size.get, reverse=True):
        if size[k] >= least and len(surfaces[k]) > 1:
            yield put_together(sheets, [(s.parts > 0) & (page[s.parts] == k) for s in sheets], meet)


def save(page: Page, folder: str, voxel_um: float, maps=None, finer: int = 1) -> dict:
    """The page as a tifxyz folder, like the sheets; source.tif tells which piece a place was taken from. maps: for a
    flat picture of the page. finer: as in `Maps`."""
    spacing, cm2 = page.pieces[0].spacing, (voxel_um * 1e-4) ** 2
    pieces = [f"{s.surface} {s.number:+d}" for s in page.pieces]
    meta = write_tifxyz(folder, page.points, page.mask, spacing, voxel_um, finer, pieces=pieces, certain_cm2=float(quad_areas(page.points, page.certain).sum() * cm2))
    for name, a in (("mask", 255 * page.certain), ("chance", 255 * page.chance), ("source", page.source)):
        tifffile.imwrite(os.path.join(folder, f"{name}.tif"), a.astype(np.uint8), compression="zlib")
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
    if "scan" in report["maps"] and not a.no_flat:
        from .opendata import Addresses
        from .pipeline import Maps

        maps = Maps.open(Addresses(voxel_um=um, **report["maps"]))
    least = a.least / (um * 1e-4) ** 2 / np.prod(sheets[0].spacing)
    for number, page in enumerate(pages(sheets, least, print), 1):
        meta = save(page, os.path.join(a.out, f"page{number:03d}"), um, maps, report.get("finer", 1))
        high, wide = (n * s * um / 1e4 for n, s in zip(page.mask.shape, page.pieces[0].spacing))
        print(f"{meta['name']}: {high:.1f} x {wide:.1f} cm, {meta['certain_cm2']:.2f} of {meta['area_cm2']:.2f} cm2 certain, from {', '.join(meta['pieces'])}", flush=True)


if __name__ == "__main__":
    main()
