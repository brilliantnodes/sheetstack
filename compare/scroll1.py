"""Scroll 1 (PHerc. Paris 4): sheets, and the organisers' own inputs for the spiral fit, against papyrus checked by hand.

The organisers published what they unroll Scroll 1 with. Part of it are surfaces that people checked; the largest is one
piece of 454 cm2 that goes round the scroll 48 times. It tells which turn a place near it is on, and so one can ask of
everything else that was found in that part of the scroll:

  surfaces         two points of one surface, some way apart: are they on the same turn?
  stacks           two neighbouring sheets at the same grid point: are they one turn apart?
  patches, notes   what sheetstack-spiral wrote: the same two questions
  pages            what sheetstack-join wrote: is the count of turns on a strip right, up to where it begins?
  fibre traces     two points of one trace, some way apart: are they on the same turn?
  winding model    it numbers the sheets along rays: do the numbers of two crossings differ by the turns between them?

The last two are the inputs the organisers have made for their fit so far, by their tracer and their winding inference.

    python compare/scroll1.py data rough=rough nearest=nearest sheets=sheets spiral=spiral

`data` is a folder for the organisers' files; what is missing there is fetched, about 250 MB. All coordinates are voxels
of 9.6 micrometres, as in these files. Needs `pip install apsw` for the fibre traces.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import requests
import tifffile
from density import shown
from scipy.ndimage import distance_transform_edt
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import breadth_first_order, connected_components
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from sheetstack.opendata import find
from sheetstack.surface import normals, read_tifxyz, unit

FOLDER = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHercParis4/representations/spiral/20260411134726-spiral-dataset-20261019084150/"
UM = 9.6
ON = 4.0  # voxels: nearer than that, a place is on the checked surface; its next turn is 21 voxels away on average
ASIDE = 3.6  # voxels: and it must be right above one of the points looked at, which are 5 voxels apart, not beside an edge
NEAR = 15.0  # voxels: a crossing of the winding model that near to a certain sheet is compared with it
MM = (2, 5, 10, 20, 30)
STACK = ("m2", "m1", "0", "p1", "p2")


def fetched(data: str, name: str) -> str:
    """A file of the organisers' dataset, from the folder or from the web."""
    to = os.path.join(data, name)
    if not os.path.exists(to):
        os.makedirs(os.path.dirname(to), exist_ok=True)
        with requests.get(FOLDER + name, stream=True, timeout=60) as r, open(to + ".part", "wb") as f:
            r.raise_for_status()
            for piece in r.iter_content(1 << 20):
                f.write(piece)
        os.rename(to + ".part", to)
    return to


class Checked:
    """The largest connected piece of a surface that people checked."""

    finer = 1  # voxels of the grid on which the surfaces to be compared are drawn, along one of 9.6 micrometres

    def __init__(self, data: str, name: str):
        with open(fetched(data, "umbilicus.json")) as f:
            middle = np.array([[p[k] for k in "zyx"] for p in json.load(f)["control_points"]], float)
        self.middle, self.out = middle[np.argsort(middle[:, 0])], 1
        points = np.stack([tifffile.imread(fetched(data, f"verified_patches/{name}/{a}.tif")).astype(float) for a in "zyx"], -1)
        turn = self.continued(points, (points > 0).all(-1))
        found = np.isfinite(turn)
        radius = np.linalg.norm(points[found][:, 1:] - self.centre(points[found]), axis=-1)
        self.out = int(np.sign(np.polyfit(turn[found], radius, 1)[0]))  # from here on turns count outwards
        self.points, self.turn = points, turn * self.out
        self.low, self.high = points[found][:, 0].min(), points[found][:, 0].max()
        print(f"{name}: {np.ptp(self.turn[found]):.0f} turns, {radius.min():.0f} to {radius.max():.0f} voxels from the middle, height {self.low:.0f} to {self.high:.0f}")

    def centre(self, p):
        return np.stack([np.interp(p[..., 0], self.middle[:, 0], self.middle[:, k]) for k in (1, 2)], -1)

    def angle(self, p: np.ndarray) -> np.ndarray:
        """The angle around the middle of the scroll, in turns."""
        y, x = np.moveaxis(p[..., 1:] - self.centre(p), -1, 0)
        return self.out * np.arctan2(y, x) / (2 * np.pi)

    def continued(self, points, mask):
        """The angle, carried on from grid point to grid point, over the largest connected piece; nan elsewhere."""
        h, w = mask.shape
        at = np.arange(h * w).reshape(h, w)
        down, along = mask[:-1] & mask[1:], mask[:, :-1] & mask[:, 1:]
        a, b = np.r_[at[:-1][down], at[:, :-1][along]], np.r_[at[1:][down], at[:, 1:][along]]
        graph = coo_matrix((np.ones(len(a)), (a, b)), shape=(h * w, h * w)).tocsr()
        piece = connected_components(graph, False)[1]
        first = np.flatnonzero(piece == np.bincount(piece[mask.ravel()]).argmax())[0]
        order, before = breadth_first_order(graph, first, False)
        angle, turn = self.angle(points).ravel(), np.full(h * w, np.nan)
        step = angle[order[1:]] - angle[before[order[1:]]]
        turn[first] = angle[first]
        for k, l, s in zip(order[1:].tolist(), before[order[1:]].tolist(), (step - np.round(step)).tolist()):
            turn[k] = turn[l] + s
        open_ = np.abs(turn[a] - turn[b]) > 0.5
        print(f"{open_[np.isfinite(turn[a])].sum()} of {np.isfinite(turn[a]).sum()} steps do not close")
        return turn.reshape(h, w)

    def turns(self, places: np.ndarray, slab: int = 600) -> np.ndarray:
        """The turn of the checked surface at every place that is on it, nan elsewhere [n, 3] -> [n]."""
        p, t = self.points, self.turn
        whole = np.isfinite(t[:-1, :-1] + t[1:, :-1] + t[:-1, 1:] + t[1:, 1:])
        z = p[:-1, :-1, 0]
        out = np.full(len(places), np.nan)
        for low in np.arange(self.low, self.high, slab):
            here = np.flatnonzero((places[:, 0] >= low) & (places[:, 0] < low + slab))
            r, c = np.nonzero(whole & (z > low - 60) & (z < low + slab + 60))
            if not len(here) or not len(r):
                continue
            corner = [(p[r + i, c + j], t[r + i, c + j]) for i in (0, 1) for j in (0, 1)]
            normal = unit(np.cross(corner[1][0] - corner[0][0], corner[2][0] - corner[0][0]) + np.cross(corner[1][0] - corner[3][0], corner[2][0] - corner[3][0]))
            fine, turn = [], []  # a point every five voxels
            for u in np.arange(0.125, 1, 0.25):
                for v in np.arange(0.125, 1, 0.25):
                    share = (1 - u) * (1 - v), (1 - u) * v, u * (1 - v), u * v
                    fine.append(sum(s * q for s, (q, _) in zip(share, corner)))
                    turn.append(sum(s * q for s, (_, q) in zip(share, corner)))
            fine, turn = np.concatenate(fine), np.concatenate(turn)
            far, k = cKDTree(fine, balanced_tree=False, compact_nodes=False).query(places[here], distance_upper_bound=12, workers=-1)
            some = np.isfinite(far)
            here, far, k = here[some], far[some], k[some]
            above = np.abs(((places[here] - fine[k]) * normal[k % len(r)]).sum(-1))
            on = (above < ON) & (far**2 - above**2 < ASIDE**2)
            out[here[on]] = turn[k[on]]
        return out


def share(found) -> str:
    these, every = found
    return f"{these / every:.3f} ({every})" if every else "-"


class Table:
    def __init__(self):
        self.rows: dict[str, dict[str, np.ndarray]] = {}

    def add(self, row: str, column: str, right: np.ndarray):
        cell = self.rows.setdefault(row, {})
        cell[column] = cell.get(column, np.zeros(2, int)) + [np.sum(right), len(right)]

    def show(self, columns, title):
        rows = {k: v for k, v in self.rows.items() if any(c in v for c in columns)}
        print(f"\n| {title} | {' | '.join(columns)} |\n|{'---|' * (len(columns) + 1)}")
        for name, cells in rows.items():
            print(f"| {name} | {' | '.join(share(cells[c]) if c in cells else '-' for c in columns)} |")


def surface(folder: str, finer: int):
    """-> points, carried on over holes, papyrus, numbers of the certain parts if there are any, and the spacing."""
    points = np.stack([tifffile.imread(os.path.join(folder, f"{a}.tif")).astype(float) for a in "zyx"], -1)
    whole = (points > 0).all(-1)
    points = (points[tuple(distance_transform_edt(~whole, return_distances=False, return_indices=True))] + 0.5) / finer - 0.5
    file = os.path.join(folder, "parts.tif")
    return points, whole, tifffile.imread(file).astype(int) if os.path.exists(file) else None, read_tifxyz(folder, finer)[2]


def on_grid(angle):
    """The angle of every grid point, without leaps from one point to the next."""
    angle = np.unwrap(angle, axis=1, period=1)
    middle = angle[:, angle.shape[1] // 2]
    return angle + (np.unwrap(middle, period=1) - middle)[:, None]


def turns_between(turn0, angle0, turn1, angle1):
    """How many turns lie between two places above each other. The turn grows along a sheet too, by the angle between them."""
    beside = angle1 - angle0
    return np.round(turn1 - turn0 - (beside - np.round(beside)))


def pairs(table, row, winding, part, spacing):
    """Two points of one part, so many millimetres apart along a row or a column: on the same winding?"""
    for mm in MM:
        for axis in (0, 1):
            k = round(mm * 1000 / UM / spacing[axis])
            a, b = (tuple(slice(*s) if i == axis else slice(None) for i in (0, 1)) for s in ((k, None), (None, -k)))
            if k < winding.shape[axis]:
                both = np.isfinite(winding[a] + winding[b]) & (part[a] > 0) & (part[a] == part[b])
                table.add(row, f"{mm} mm", (winding[a] == winding[b])[both])


def surfaces(checked: Checked, kinds: dict[str, str], table: Table) -> np.ndarray:
    """kinds: name -> folder of surfaces; "sheets" holds stacks, "spiral" what sheetstack-spiral wrote. -> all points of
    certain parts."""
    jobs = []
    for kind, folder in kinds.items():
        if kind == "sheets":
            jobs += [("sheets", n[:-2], [os.path.join(folder, f"{n[:-2]}_{s}") for s in STACK]) for n in sorted(os.listdir(folder)) if n.endswith("_0")]
        elif kind == "spiral":
            jobs += [("patches", n, [os.path.join(folder, "patches", n)]) for n in sorted(os.listdir(os.path.join(folder, "patches")))]
        else:
            jobs += [(kind, n, [os.path.join(folder, n)]) for n in sorted(os.listdir(folder))]
    read = [[surface(f, checked.finer) for f in folders] for *_, folders in jobs]
    every = [points.reshape(-1, 3) for stack in read for points, *_ in stack]
    turns = iter(np.split(checked.turns(np.concatenate(every)), np.cumsum([len(q) for q in every])[:-1]))
    for (kind, name, _), stack in zip(jobs, read):
        places = []
        for points, whole, parts, spacing in stack:
            turn, angle = np.where(whole, next(turns).reshape(whole.shape), np.nan), checked.angle(points)
            places.append((turn, angle))
            winding = np.round(turn - on_grid(angle))
            pairs(table, kind if kind != "sheets" else "sheets, everywhere", winding, whole.astype(int), spacing)
            if kind == "sheets":
                pairs(table, "sheets, certain", winding, parts, spacing)
        apart = [turns_between(*a, *b) for a, b in zip(places, places[1:])]
        seen = np.concatenate([a[np.isfinite(a)] for a in apart]) if apart else np.zeros(0)
        if len(seen):
            way = 1 if np.median(seen) > 0 else -1  # which side faces the outside
            for a, (_, w0, p0, _), (_, w1, p1, _) in zip(apart, stack, stack[1:]):
                table.add("sheets, everywhere", "neighbours", (a == way)[np.isfinite(a) & w0 & w1])
                table.add("sheets, certain", "neighbours", (a == way)[np.isfinite(a) & (p0 > 0) & (p1 > 0)])
    sure = [points[parts > 0] for (kind, *_), stack in zip(jobs, read) if kind == "sheets" for points, _, parts, _ in stack]
    return np.concatenate(sure) if sure else np.zeros((0, 3))


def numbered(checked: Checked, table: Table, row: str, points: np.ndarray, number: np.ndarray, group: np.ndarray, most: int = 4):
    """Places above each other, with a number that rises by one from turn to turn outwards, in groups that count from
    their own start: how often is the difference right?"""
    turn, angle = checked.turns(points), checked.angle(points)
    for k in range(1, 3 * most):
        a, b = np.arange(len(points) - k), np.arange(k, len(points))
        use = (group[a] == group[b]) & np.isfinite(turn[a] + turn[b])
        a, b = a[use], b[use]
        found, said = turns_between(turn[a], angle[a], turn[b], angle[b]), number[b] - number[a]
        for far in range(1, most + 1):
            table.add(row, f"{far} apart", (found == said)[np.abs(said) == far])
        table.add(row, "all of them", (found == said)[(np.abs(said) >= 1) & (np.abs(said) <= most)])


def notes(file: str):
    """The points of VC3D collections -> points, winding numbers, collection."""
    with open(file) as f:
        found = [(p["p"][::-1], p["wind_a"], i) for i, c in enumerate(json.load(f)["collections"].values()) for p in c["points"].values()]
    return tuple(np.array(q) for q in zip(*found))


def winding_model(data: str, checked: Checked, count: int, seed: int = 0):
    """Crossings of so many rays of the organisers' winding inference, drawn at random -> points, numbers, ray."""
    names = ("ray_origin_zyx", "ray_step_zyx", "crossing_t", "crossing_level", "crossing_offsets")
    points, numbers, ray, r = [], [], [], np.random.default_rng(seed)
    with open(fetched(data, "winding_inference/manifest.json")) as f:
        shards = [s["name"] for s in json.load(f)["shards"]]
    for shard in shards:
        origin, step, t, level, first = (np.load(fetched(data, f"winding_inference/{shard}/{n}.npy"), mmap_mode="r") for n in names)
        some = np.flatnonzero((origin[:, 0] > checked.low) & (origin[:, 0] < checked.high))
        for k in r.choice(some, min(count // len(shards), len(some)), replace=False):
            here = slice(first[k], first[k + 1])
            points.append(origin[k] + np.asarray(t[here])[:, None] * step[k])
            numbers.append(np.asarray(level[here]).astype(int))
            ray.append(np.full(len(numbers[-1]), len(ray)))
    return np.concatenate(points).astype(float), np.concatenate(numbers), np.concatenate(ray)


def density_map(points: np.ndarray, numbers: np.ndarray, ray: np.ndarray, bands: int = 4, tall: int = 256) -> dict:
    """How many windings does the public density map show for every one of the winding model? Asked along the rays, at a few
    heights only, as the map is large: of the map as it is, and as sheetstack reads it (see density.py)."""
    first = np.flatnonzero(np.r_[True, np.diff(ray) > 0])
    last = np.r_[first[1:], len(ray)] - 1
    a, b, count = points[first], points[last], np.abs(numbers[last] - numbers[first])
    low, high = np.minimum(a[:, 0], b[:, 0]), np.maximum(a[:, 0], b[:, 0])
    band = (high.max() - low.min()) / bands
    use = (count >= 5) & ((low - low.min()) % band < tall) & (high - low < tall)
    *both, whole = shown(find("PHercParis4"), a[use], b[use])
    count = count[use][whole]
    print(f"\nthe density map along {len(count)} rays of the winding model, {count.sum():.0f} windings:")
    found = {name: round(windings[whole].sum() / count.sum(), 3) for name, windings in zip(("as it is", "as sheetstack reads it"), both)}
    print("; ".join(f"{name}: {share:.2f} windings for one" for name, share in found.items()))
    return found


def traces(checked: Checked, count: int, seed: int = 0) -> list[np.ndarray]:
    """So many of the organisers' automatic fibre traces, drawn at random; those within the height of the checked surface.
    Their file has 11 GB and is an SQLite database: only the pages that are needed are read, over the web."""
    import apsw

    size = int(requests.head(FOLDER + "fibers.afv", timeout=60).headers["Content-Length"])
    web, pages, page = requests.Session(), {}, 1 << 14
    web.mount("https://", requests.adapters.HTTPAdapter(pool_maxsize=32))

    def read(k):
        for attempt in range(6):
            if k in pages:
                break
            try:
                r = web.get(FOLDER + "fibers.afv", headers={"Range": f"bytes={k * page}-{min((k + 1) * page, size) - 1}"}, timeout=60)
                r.raise_for_status()
                pages[k] = r.content
            except requests.RequestException:
                time.sleep(0.3 * 2**attempt)
        return pages[k]

    class File:
        def __init__(self, *_): pass
        def xRead(self, n, at): return b"".join(read(k) for k in range(at // page, (at + n - 1) // page + 1))[at % page :][:n]
        def xFileSize(self): return size
        def xClose(self): pass
        def xLock(self, _): pass
        def xUnlock(self, _): pass
        def xCheckReservedLock(self): return False
        def xFileControl(self, *_): return False
        def xSectorSize(self): return 4096
        def xDeviceCharacteristics(self): return apsw.SQLITE_IOCAP_IMMUTABLE

    class Web(apsw.VFS):
        def __init__(self): super().__init__("web", "")
        def xOpen(self, name, flags):
            flags[1] = flags[0]
            return File()
        def xAccess(self, *_): return False
        def xFullPathname(self, name): return name

    vfs, own = Web(), threading.local()

    def trace(k):
        if not hasattr(own, "base"):
            own.base = apsw.Connection("file:fibers.afv?immutable=1&mode=ro", flags=apsw.SQLITE_OPEN_READONLY | apsw.SQLITE_OPEN_URI, vfs="web")
        for low, high in own.base.execute("select min_z, max_z from fibers where id = ?", (int(k),)):
            if high / 4 > checked.low and low / 4 < checked.high:  # their voxels are four times finer
                blocks = own.base.execute("select points from blocks where fiber_id = ? order by first_segment", (int(k),))
                return (np.concatenate([np.frombuffer(b, "<f8").reshape(-1, 3) for b, in blocks])[:, ::-1] + 0.5) / 4 - 0.5

    last = next(apsw.Connection("file:fibers.afv?immutable=1&mode=ro", flags=apsw.SQLITE_OPEN_READONLY | apsw.SQLITE_OPEN_URI, vfs="web").execute("select max(id) from fibers"))[0]
    with ThreadPoolExecutor(16) as pool:
        found = [q for q in pool.map(trace, 1 + np.random.default_rng(seed).choice(last, count, replace=False)) if q is not None]
    del vfs
    return found


def along_traces(checked: Checked, table: Table, found: list[np.ndarray]):
    turns = np.split(checked.turns(np.concatenate(found)), np.cumsum([len(q) for q in found])[:-1])
    for points, turn in zip(found, turns):
        way = np.r_[0, np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=-1))]
        winding = np.round(turn - np.unwrap(checked.angle(points), period=1))
        for mm in MM:
            a = np.flatnonzero(way + mm * 1000 / UM <= way[-1])
            b = np.searchsorted(way, way[a] + mm * 1000 / UM)
            use = np.isfinite(winding[a] + winding[b])
            table.add("fibre traces", f"{mm} mm", (winding[a] == winding[b])[use])


def strips(checked: Checked, folder: str) -> dict:
    """The count of turns on the pages of sheetstack-join, for every strip that comes past the checked surface: how many of its
    certain places there, on how many turns, and how many of them have the right count. The two counts begin at different
    turns, so the most common difference is the right one."""
    places, found = {}, {}
    for page in sorted(os.listdir(folder)):
        with open(os.path.join(folder, page, "meta.json")) as f:
            strip = json.load(f)["strip"]
        *points, said, sure = (tifffile.imread(os.path.join(folder, page, f"{a}.tif")) for a in ("z", "y", "x", "winding", "mask"))
        places.setdefault(strip, []).append(((np.stack(points, -1)[sure > 0].astype(float) + 0.5) / checked.finer - 0.5, said[sure > 0]))
    for strip, (points, said) in ((k, map(np.concatenate, zip(*v))) for k, v in places.items()):
        turn = checked.turns(points)
        on = np.isfinite(turn)
        if on.sum() < 1000:
            continue
        off = said[on] - turn[on]
        off = np.round(off - np.angle(np.exp(2j * np.pi * off).mean()) / (2 * np.pi)).astype(int)
        first, count = np.floor(turn[on]).astype(int), np.unique(off, return_inverse=True)[1]
        often = np.zeros((np.ptp(first) + 1, count.max() + 1))  # places on every checked turn, by the difference of the two counts
        np.add.at(often, (first - first.min(), count), 1)
        same, all_ = often @ often.T, np.outer(often.sum(1), often.sum(1))
        far = np.abs(np.subtract.outer(*(np.arange(len(often)),) * 2))
        bands = {f"{low} to {high}" if high > low else str(low): (far >= low) & (far <= high) for low, high in ((1, 1), (2, 4), (5, 9), (10, 19), (20, 99))}
        found[strip] = dict(places=int(on.sum()), turns=int((often.sum(1) > 0).sum()), right=float(often.sum(0).max() / on.sum()), apart={k: float(same[b].sum() / all_[b].sum()) for k, b in bands.items() if all_[b].any()})
        print(f"\nstrip {strip}: {on.sum()} certain places on {found[strip]['turns']} turns of the checked surface; {found[strip]['right']:.1%} have the right count;")
        print("two places so many turns apart, is the number of turns between them right? " + ", ".join(f"{k}: {v:.1%}" for k, v in found[strip]["apart"].items()))
    return found


def whole_scroll(data: str, folder: str) -> dict:
    """The middle line, the outermost winding and the number of windings that sheetstack-spiral wrote, next to those in the
    organisers' input. Distances in mm: at the median place, and what nine places of ten stay below."""
    line = lambda file, finer: (lambda q: q[np.argsort(q[:, 0])])((np.array([[p[k] for k in "zyx"] for p in json.load(open(file))["control_points"]], float) + 0.5) / finer - 0.5)
    ours, theirs = line(os.path.join(folder, "umbilicus.json"), 4), line(fetched(data, "umbilicus.json"), 1)
    both = ours[(ours[:, 0] > theirs[0, 0]) & (ours[:, 0] < theirs[-1, 0])]
    off = np.hypot(*(np.interp(both[:, 0], theirs[:, 0], theirs[:, k]) - both[:, k] for k in (1, 2)))
    for name in ("x.tif", "y.tif", "z.tif", "meta.json"):
        fetched(data, f"outer_shell/{name}")
    (shell, there, step), (theirs, whole, _) = (read_tifxyz(os.path.join(f, "outer_shell")) for f in (folder, data))
    normal, theirs, shell = normals(theirs)[whole], theirs[whole], shell[there]
    far, k = cKDTree(theirs).query(shell, workers=-1)
    above = np.abs(((shell - theirs[k]) * normal[k]).sum(-1))
    both = far**2 - above**2 < max(step) ** 2  # elsewhere theirs is not there any more
    found = {name: (np.percentile(q, [50, 90]) * UM / 1000).round(2).tolist() for name, q in (("middle line", off), ("outermost winding", above[both]))}
    with open(os.path.join(folder, "inputs.json")) as f:
        found["windings"] = json.load(f)["scroll"]["num_windings"]
    print("\nthe middle line lies {:.2f} mm from the organisers', at nine heights of ten less than {:.2f} mm".format(*found["middle line"]))
    print("the outermost winding lies {:.2f} mm from the organisers', at nine places of ten less than {:.2f} mm,".format(*found["outermost winding"]), f"where both are there ({both.mean():.0%} of ours)")
    print(f"windings: {found['windings']}, the organisers say 130")
    return found


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("data", help="folder for the organisers' files")
    p.add_argument("folders", nargs="*", help="name=folder: surfaces to compare; sheets=... holds stacks, spiral=... the output of sheetstack-spiral, pages=... that of sheetstack-join")
    p.add_argument("--band", default="0000_top_band", help="which checked surface (default 0000_top_band)")
    p.add_argument("--rays", type=int, default=50000, help="how many rays of the winding model (default 50000)")
    p.add_argument("--traces", type=int, default=20000, help="how many fibre traces (default 20000)")
    p.add_argument("--json", help="write the counts behind the tables, and the distances, to this file")
    a = p.parse_args()
    kinds = dict(f.split("=", 1) for f in a.folders)
    pages = kinds.pop("pages", None)
    checked, table, sure = Checked(a.data, a.band), Table(), np.zeros((0, 3))
    if a.traces:
        found = traces(checked, a.traces)
        print(f"{len(found)} fibre traces, half of them longer than {np.median([np.linalg.norm(np.diff(q, axis=0), axis=-1).sum() for q in found]) * UM / 1000:.1f} mm")
        along_traces(checked, table, found)
    if kinds:
        sure = surfaces(checked, kinds, table)
    table.show([f"{mm} mm" for mm in MM] + ["neighbours"], "two points of one surface on the same turn")
    count = Table()
    numbered(checked, count, "notes made by hand", *notes(fetched(a.data, "relative_windings.json")))
    if a.rays:
        crossings = winding_model(a.data, checked, a.rays)
        density = density_map(*crossings)
        numbered(checked, count, "winding model", *crossings)
        if len(sure):
            there = np.isfinite(cKDTree(sure).query(crossings[0], distance_upper_bound=NEAR, workers=-1)[0])
            numbered(checked, count, "winding model, near certain sheets", *(q[there] for q in crossings))
    if "spiral" in kinds:
        numbered(checked, count, "notes of sheetstack", *notes(os.path.join(kinds["spiral"], "relative_windings.json")))
    count.show(["1 apart", "2 apart", "3 apart", "4 apart", "all of them"], "two places so many turns apart")
    found = [{row: {k: v.tolist() for k, v in cells.items()} for row, cells in t.rows.items()} for t in (table, count)]
    if "spiral" in kinds and os.path.exists(os.path.join(kinds["spiral"], "outer_shell")):
        found.append(whole_scroll(a.data, kinds["spiral"]) | {"density map": density if a.rays else None})
    if pages:
        found.append(strips(checked, pages))
    if a.json:
        with open(a.json, "w") as f:
            json.dump(found, f, indent=1)


if __name__ == "__main__":
    main()
