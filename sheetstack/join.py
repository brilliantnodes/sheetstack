"""The sheets of many surfaces of one scroll, put together to pages.

Every rough surface covers one turn of the scroll over a part of its height, and the stacks found around two of them know
nothing of each other. But a scroll is one long strip of papyrus, and `turns.py` tells for every certain place how often
the strip has gone round the scroll there. So all certain parts can be put in their places on the strip, wherever they
were found, and what is torn or cannot be made out remains an empty place of the right size. The strip is cut into pages,
from the outside of the scroll to its middle, as it was read. All pieces of a page are laid flat together, so that they
meet without a seam.

    sheetstack-join sheets/PHerc0800 pages/PHerc0800
"""
from __future__ import annotations

import argparse
import json
import os
from dataclasses import dataclass, replace

import numpy as np
import tifffile
from scipy.interpolate import LinearNDInterpolator
from scipy.ndimage import distance_transform_edt, gaussian_filter, label, map_coordinates, maximum_filter, uniform_filter
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import Delaunay

from .even import TORN, directions, lay_flat_graph
from .opendata import Addresses, told
from .surface import STEP, at_places, quad_areas, refine, write_tifxyz
from .turns import CLEAR, ON, WAYS, Count, Sheet, between, count_turns, read

AROUND = 15  # grid points: so far around its certain places a sheet is shown on a page
WIDE = 256  # columns of a page that are drawn at a time


@dataclass
class Page:
    points: np.ndarray
    mask: np.ndarray
    certain: np.ndarray
    chance: np.ndarray  # chance that a certain place is on the right sheet
    source: np.ndarray  # the piece that counts most at a place: 1 = the first of `pieces`
    turn: np.ndarray  # turns of the strip between a place and the middle of the scroll, from the innermost one that was found
    pieces: list[Sheet]
    strip: int  # pages of one strip have one count of turns; what cannot be linked to the largest one is a strip by itself


def laid_out(turn: np.ndarray, long: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Where the turns of a strip lie when it is stretched out: turns, and voxels from the first one. turn: of many places;
    long: how long a whole turn would be if it went on like there."""
    order = np.argsort(turn)
    at = np.linspace(0, len(turn) - 1, int(np.clip(len(turn) // 500, 1, 4000)) + 1).astype(int)
    turns, longs = turn[order][at], np.array([np.median(long[order[a : b + 1]]) for a, b in zip(at, at[1:])])
    turns, longs = np.r_[turns[0] - 1, turns, turns[-1] + 1], np.r_[longs[0], longs, longs[-1]]
    return turns, np.r_[0, np.cumsum(longs * np.diff(turns))]


def cuts(way: np.ndarray, longest: float) -> list[tuple[float, float]]:
    """Beginning and end of every page of a strip on which certain places lie so far from its beginning. No page is longer than
    `longest`, and where nothing is certain for a quarter of that length the next one begins."""
    way = np.sort(way)
    open_ = np.flatnonzero(np.diff(way) > longest / 4)
    found = []
    for a, b in zip(way[np.r_[0, open_ + 1]], way[np.r_[open_, len(way) - 1]]):
        edges = np.linspace(a, np.nextafter(b, np.inf), max(int(np.ceil((b - a) / longest)), 1) + 1)
        found += zip(edges, edges[1:])
    return found


def cut_out(sheets: list[Sheet], number: list[np.ndarray], mine: list[np.ndarray], meet: dict) -> tuple[list[Sheet], list[np.ndarray], list, int]:
    """The pieces of a page: what its sheets show around their certain places; for every piece the certain grid points that
    belong to the page; the links between the pieces; and which grid points are enough to lay them flat: every such-and-such
    one. number: turns of every certain grid point; mine: does it belong to the page? Parts of one sheet that lie in different
    turns, because the count of the stack slipped between them, become two pieces."""
    found = []
    for i, (s, n, m) in enumerate(zip(sheets, number, mine)):
        if m.any():
            far, at = distance_transform_edt(s.parts == 0, return_indices=True)
            shown = s.mask & (far <= AROUND) & m[tuple(at)]
            nearest = n[tuple(at)]
            found += [(i, k, shown & (nearest == k), m & (n == k)) for k in np.unique(n[m]).tolist()]
    every = int(np.ceil((sum(shown.sum() for _, _, shown, _ in found) / 200_000) ** 0.5)) if found else 1
    pieces, own, links, index, corner = [], [], [], {}, []
    for i, k, shown, sure in found:
        window = tuple(slice(q.min(), q.max() + 1) for q in np.nonzero(shown))
        some = np.argwhere(shown[window][::every, ::every])
        if len(some) and np.ptp(some, axis=0).min() > 1:  # otherwise it is a thin strip left by a cut
            index.setdefault(i, np.full(shown.shape, -1, np.int32))[sure] = len(pieces)
            corner.append([w.start for w in window])
            own.append(sure[window])
            pieces.append(replace(sheets[i], mask=shown[window], angle=sheets[i].angle[window] + k, **{q: getattr(sheets[i], q)[window] for q in ("points", "normal", "parts", "chance")}))
    for (i, j), at in meet.items():
        if i in index and j in index:
            p, q = index[i][tuple(at[:, :2].T)], index[j][tuple(at[:, 2:].T)]
            turn = [(number[k] + sheets[k].angle)[tuple(a.T)] for k, a in ((i, at[:, :2]), (j, at[:, 2:]))]
            on = (p >= 0) & (q >= 0) & (np.abs(turn[0] - turn[1]) < 0.5)
            for a, b in np.unique(np.stack([p[on], q[on]], -1), axis=0).tolist():
                links.append((a, b, at[on & (p == a) & (q == b)] - (corner[a] + corner[b])))
    return pieces, own, links, every


def across_gaps(place: np.ndarray, sure: np.ndarray, island: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Pairs of certain points that face each other across a gap: neighbours on the strip, but on different islands of
    papyrus. place: of every point on the strip, row + 1j * column."""
    at = np.flatnonzero(sure)
    if len(np.unique(island[at])) < 2:
        return np.zeros((2, 0), int)
    corners = at[Delaunay(np.stack([place[at].real, place[at].imag], -1), qhull_options="QJ").simplices]
    both = np.concatenate([corners[:, k] for k in ([0, 1], [1, 2], [2, 0])])
    return np.unique(np.sort(both[island[both[:, 0]] != island[both[:, 1]]], axis=1), axis=0).T


def lay_together(sheets: list[Sheet], own: list[np.ndarray], links: list[tuple[int, int, np.ndarray]], every: int, strip: tuple[np.ndarray, np.ndarray]) -> list[tuple[np.ndarray, np.ndarray]]:
    """Every `every`-th grid point of all pieces on one flat page -> for every piece which of them hold papyrus, and row and
    column of these. links: piece, piece, and the grid points that meet. What does not hang together, because papyrus is
    missing or a sheet leaps, keeps the distance that it has on the strip; strip: see `laid_out`. What does not hang together
    with anything certain is left out."""
    step, count = every * sheets[0].spacing[0], 0
    index, points, down, along, place, lean, sure, turn, pairs_ = [], [], [], [], [], [], [], [], []
    for s, o in zip(sheets, own):
        m = s.mask[::every, ::every]
        p = s.points[::every, ::every].astype(np.float64) / step
        way = p[..., 0] + 1j * np.interp(s.angle[::every, ::every], *strip) / step
        ahead = [np.gradient(way, axis=k) * v for k, v in ((0, 1), (1, -1j))]  # how the grid leans on the strip
        ahead = sum(q / np.maximum(np.abs(q), 1e-9) for q in ahead)
        first, second = (q.reshape(p.shape) for q in directions(p))
        for k, q in zip((points, down, along, place, lean, sure, turn), (p, first, second, way, ahead / np.maximum(np.abs(ahead), 1e-9), maximum_filter(o, every)[::every, ::every], s.angle[::every, ::every])):
            k.append(q[m])
        index.append(np.full(m.shape, -1))
        index[-1][m] = count + np.arange(m.sum())
        count += m.sum()
        for a, b in ((index[-1][:-1], index[-1][1:]), (index[-1][:, :-1], index[-1][:, 1:])):
            pairs_.append(np.stack([a, b], -1)[(a >= 0) & (b >= 0)])
    steps = sum(len(q) for q in pairs_)
    for i, j, meet in links:
        k = np.minimum(np.round(meet / every).astype(int), np.array(index[i].shape + index[j].shape) - 1)
        k = np.stack([index[i][k[:, 0], k[:, 1]], index[j][k[:, 2], k[:, 3]]], -1)
        pairs_.append(np.unique(k[(k >= 0).all(1)], axis=0))
    points, down, along, place, lean, sure, turn, pairs_ = (np.concatenate(q) for q in (points, down, along, place, lean, sure, turn, pairs_))
    meets = np.arange(len(pairs_)) >= steps
    a, b = pairs_.T
    whole = meets | (np.linalg.norm(points[b] - points[a], axis=-1) < TORN)  # no leap to another sheet
    whole &= np.abs(turn[b] - turn[a]) < 0.5  # nor past the middle line
    (a, b), meets = pairs_[whole].T, meets[whole]
    island = connected_components(coo_matrix((np.ones(len(a)), (a, b)), (count, count)))[1]
    p, q = across_gaps(place, sure, island)
    step = place[q] - place[p]
    row, column = lay_flat_graph(points, down, along, a, b, np.ones(len(a)), meets, (p, q, step * lean[p].conj(), step * lean[q].conj(), 0.01 / np.maximum(np.abs(step), 1) ** 2), 1e-13)
    tied = np.append(np.isin(island, island[sure]), False)
    return [(tied[k], every * row[k[tied[k]]], every * column[k[tied[k]]]) for k in index]


def put_together(sheets: list[Sheet], mine: list[np.ndarray], links: list, every: int, strip: tuple[np.ndarray, np.ndarray]) -> Page:
    """The pieces of a page laid flat, on one grid. mine: for every piece the certain grid points that belong to the page."""
    inside, *flat = zip(*lay_together(sheets, mine, links, every, strip))
    low, high = (np.array([f(np.concatenate(q)) for q in flat]) for f in (np.min, np.max))
    shape = tuple(int(k) + 3 for k in high - low + 1)
    points, strongest, normal, total, most, turn = (np.zeros((*shape, *k)) for k in ((3,), (3,), (3,), (), (), ()))
    certain, chance, source = np.zeros(shape, bool), np.zeros(shape), np.zeros(shape, int)
    laid = []
    for number, (s, own, m, *at) in enumerate(zip(sheets, mine, inside, *flat), 1):
        if not (m[1:, 1:] & m[1:, :-1] & m[:-1, 1:] & m[:-1, :-1]).any():
            continue  # crumbs
        at = np.stack(at, -1) - low + 1
        window = tuple(slice(int(a), int(b) + 2) for a, b in zip(at.min(0), at.max(0)))
        grid = np.stack(np.meshgrid(*(np.arange(w.start, w.stop, dtype=float) for w in window), indexing="ij"), -1)
        some, triangles = np.argwhere(m), Delaunay(at)
        which = triangles.find_simplex(grid)
        size, laid_size = (np.ptp(k[triangles.simplices], axis=1).max(-1) for k in (some, at))
        outside = (which < 0) | ((size > 2) | (laid_size > TORN * every * size))[which]  # or between places that are no neighbours, or were torn apart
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
        normal[window][more], turn[window][more] = at_places(s.normal, r[more], c[more]), at_places(s.angle, r[more], c[more])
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
        leap = mask[a] & mask[b] & (leap | (np.linalg.norm(step, axis=-1) > TORN * sheets[0].spacing[0]))
        open_[a] |= leap & (worth[a] < worth[b])
        open_[b] |= leap & (worth[a] >= worth[b])
    mask = no_shreds(mask & ~open_)
    islands, _ = label(mask, np.ones((3, 3)))
    mask &= np.isin(islands, islands[certain & mask])
    certain &= mask
    return Page(points, mask, certain, np.where(certain, chance, 0), source, turn, sheets, 0)


def no_shreds(mask: np.ndarray) -> np.ndarray:
    """A place stays only if nearly half of the 7 x 7 around it are there. Where pieces of several turns were given the same
    place, a page is torn between nearly all its points, and what remains of it is not worth showing."""
    return mask & (uniform_filter(mask.astype(np.float32), 7, mode="constant") > 0.45)


def which_way(count: Count, known: bool) -> str:
    """What to say of the way a scroll winds. known: whether it was told, by the public catalogue or with --outwards."""
    way, other = ("CW", "ACW")[:: count.outward]
    if known:
        return f"the scroll winds outwards {way}" + (f", but the links between the sheets fit better if it is {other}: see who is right" if count.lead <= -CLEAR else "")
    if count.lead >= CLEAR:
        return f"the scroll winds outwards {way}: links between sheets that weigh {count.lead:.0f} fit a count of turns that way and not one the other way"
    return (f"nobody says which way the scroll winds outwards, and the links between the sheets do not tell it: {way} is a guess. If it is wrong, "
            f"the pages stand on their head, and what lies on the two sides of a gap may be in the wrong order. Then use --outwards {other}")


def pages(sheets: list[Sheet], least: int = 300, longest: float = 40_000, log=None, outward: int = 0):
    """All pages, in the order in which the scroll was read: first those of the longest strip, then those of smaller ones that
    cannot be linked to it. least: certain grid points a page must have; longest: length of a page, in voxels; outward: which way
    the scroll winds, as for `count_turns`."""
    sheets, meet, count = count_turns(sheets, outward)
    if log:
        log(which_way(count, bool(outward)))
        same, other, apart = count.links["on"]
        log(f"certain parts of two surfaces lie on each other at {same + other + apart} grid points; at {same} the count of turns says the same, at {other} it does not, and {apart} link strips that are not joined")
    group, number = (np.append(a, -1).astype(np.int32) for a in (count.group, count.number))  # the last one for places that are not certain
    group, number = [group[t] for t in count.tiles], [number[t] for t in count.tiles]
    size = np.bincount(np.concatenate([g[g >= 0] for g in group]))
    turn = [(n + s.angle).astype(np.float32) for n, s in zip(number, sheets)]
    long = [np.linalg.norm(np.gradient(s.points, axis=1), axis=-1) / np.maximum(np.abs(np.gradient(s.angle, axis=1)), 1e-12) for s in sheets]
    for order, k in enumerate((k for k in np.argsort(-size, kind="stable") if size[k] >= least), 1):
        mine = [g == k for g in group]
        strip = laid_out(*(np.concatenate([a[m] for a, m in zip(q, mine)]) for q in (turn, long)))
        way = [np.where(m, np.interp(t, *strip), -1).astype(np.float32) for t, m in zip(turn, mine)]
        innermost = np.floor(min((count.outward * t[m]).min() for t, m in zip(turn, mine) if m.any()))
        for begin, end in cuts(np.concatenate([w[m] for w, m in zip(way, mine)]), longest)[:: -count.outward]:
            here = [m & (w >= begin) & (w < end) for w, m in zip(way, mine)]
            if sum(m.sum() for m in here) >= least:
                pieces, *rest = cut_out(sheets, number, here, meet)
                if len(pieces) > 1:
                    page = put_together(pieces, *rest, strip)
                    page.turn, page.strip = count.outward * page.turn - innermost, order
                    if page.certain.sum() >= least:
                        yield turned(page) if count.outward == 1 else page


def turned(page: Page) -> Page:
    """The page the other way up. The inner side of a scroll was written on, from its outer end to its middle. So if it winds
    outwards with the angle, the writing is on its head on a grid that goes up the scroll and round it with the angle."""
    return replace(page, **{k: getattr(page, k)[::-1, ::-1] for k in ("points", "mask", "certain", "chance", "source", "turn")})


def seen_from_inside(page: Page, maps):
    """The scan along a page as a picture, a pixel every four voxels, darker where it is not certain. A page may be long, so it
    is drawn strip by strip."""
    from .pipeline import picture, seen_flat

    spacing, margin = page.pieces[0].spacing[0], 8
    fine, corner, end = spacing / STEP, *(f(np.argwhere(page.mask), 0) for f in (np.min, np.max))
    flat = np.zeros([-(-int(n * fine + 1) // 4) * 4 for n in end - corner], np.uint8)
    for first in range(corner[1], end[1] + 1, WIDE):
        left = max(first - margin, 0)
        window = slice(None), slice(left, first + WIDE + margin)
        if not page.mask[window].any():
            continue
        points, mask = refine(page.points[window], page.mask[window], (spacing, spacing))
        seen = seen_flat(maps.scan, maps.coarser(maps.scan), points, mask)
        maps.forget()
        row, column = np.round((np.argwhere(page.mask[window]).min(0) + (0, left) - corner) * fine).astype(int)
        a, b = (int(np.clip(round((k - corner[1]) * fine), column, min(column + seen.shape[1], flat.shape[1]))) for k in (first, first + WIDE))
        part = flat[row : row + seen.shape[0], a:b]
        part[:] = seen[: part.shape[0], a - column : b - column]
    rows, columns = (np.minimum(np.round(k + np.arange(n) / fine).astype(int), m) for k, n, m in zip(corner, flat.shape, end))
    return picture(flat, page.certain[np.ix_(rows, columns)])


def save(page: Page, folder: str, voxel_um: float, maps=None, finer: int = 1) -> dict:
    """The page as a tifxyz folder, like the sheets; source.tif tells which piece a place was taken from, winding.tif in which
    turn of the scroll it lies. maps: for a flat picture of the page. finer: as in `Maps`."""
    spacing, cm2 = (page.pieces[0].spacing[0],) * 2, (voxel_um * 1e-4) ** 2
    pieces = [f"{s.surface} {s.number:+d}" for s in page.pieces]
    turns = [round(float(f(page.turn[page.certain])), 2) for f in (np.min, np.max)]
    meta = write_tifxyz(folder, page.points, page.mask, spacing, voxel_um, finer, pieces=pieces, certain_cm2=float(quad_areas(page.points, page.certain).sum() * cm2), strip=page.strip, turns=turns)
    for name, a in (("mask", 255 * page.certain), ("chance", 255 * page.chance), ("source", page.source)):
        tifffile.imwrite(os.path.join(folder, f"{name}.tif"), a.astype(np.uint16 if a.max() > 255 else np.uint8), compression="zlib")
    tifffile.imwrite(os.path.join(folder, "winding.tif"), np.where(page.mask, page.turn, -1).astype(np.float32), compression="zlib", predictor=3)
    if maps is not None:
        seen_from_inside(page, maps).save(os.path.join(folder, "flat.jpg"), quality=80)
    return meta


def main():
    p = argparse.ArgumentParser(prog="sheetstack-join", description="Put the sheets of many surfaces of one scroll in their places on its long strip of papyrus, and cut it into pages.")
    p.add_argument("sheets", help="folder with the stacks of one scroll, as sheetstack wrote them")
    p.add_argument("out", help="folder for the pages")
    p.add_argument("--only", nargs="*", help="names of surfaces (default: all)")
    p.add_argument("--longest", type=float, default=40.0, help="length of a page, in cm (default 40)")
    p.add_argument("--least", type=float, default=1.0, help="certain papyrus a page must have, in cm2 (default 1)")
    p.add_argument("--outwards", choices=("CW", "ACW"), help="which way the scroll winds outwards: CW if its turns get further out as atan2(y, x) grows, ACW if the other way round (default: as the public catalogue says, or else as the sheets tell)")
    p.add_argument("--no-flat", action="store_true", help="no flat picture of the pages, for which the scan is read once more")
    a = p.parse_args()
    sheets = read(a.sheets, a.only)
    if not sheets:
        p.error(f"no sheets in {a.sheets}")
    with open(os.path.join(a.sheets, f"{sheets[0].surface}.json")) as f:
        report = json.load(f)
    um, maps, scan = report["voxel_um"], None, report.get("maps", {}).get("scan")
    if scan and not a.no_flat:
        from .pipeline import Maps

        maps = Maps.open(Addresses(voxel_um=um, **report["maps"]))
    outward = WAYS.get(a.outwards or told(scan), 0)
    least, number = a.least / (um * 1e-4) ** 2 / np.prod(sheets[0].spacing), 0
    for number, page in enumerate(pages(sheets, least, a.longest * 1e4 / um, print, outward), 1):
        meta = save(page, os.path.join(a.out, f"page{number:03d}"), um, maps, report.get("finer", 1))
        high, wide = (n * page.pieces[0].spacing[0] * um / 1e4 for n in page.mask.shape)
        print(f"{meta['name']}: strip {page.strip}, turns {meta['turns'][0]:.1f} to {meta['turns'][1]:.1f}, {high:.1f} x {wide:.1f} cm, {meta['certain_cm2']:.2f} of {meta['area_cm2']:.2f} cm2 certain, from {len(page.pieces)} pieces", flush=True)
    if not number:
        print(f"no page: nowhere does {a.least:g} cm2 of certain papyrus hang together")


if __name__ == "__main__":
    main()
