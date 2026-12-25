"""Does a surface stay on one sheet? Checked against small clean surfaces that somebody else made.

ATLAS-15k (Qual, MIT, https://huggingface.co/datasets/Qualzz20/ATLAS-15k) holds 14,678 patches of a few millimetres, each
on a single sheet, from 28 scrolls. Where a surface lies on a patch, we go 2 and 4 mm along the patch: is the surface
still on it, nearer than half the distance between two sheets?

    pip install pyarrow
    python compare/patches.py PHerc0800 atlas rough=meshes/PHerc0800 nearest=nearest/PHerc0800 sheets/PHerc0800

The first run downloads the patches of the scroll (8.6 GB pass by, up to 60 MB stay in the folder `atlas`).
"""
from __future__ import annotations

import argparse
import io
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from numbered import STACK, read, table

SHARDS = "https://huggingface.co/datasets/Qualzz20/ATLAS-15k/resolve/fabd0c5/data/train-{:05d}-of-00018.parquet"
EVERY = 4  # of the nodes of a patch are kept: one every 8 voxels
ON, HALF = 4.0, 7.0  # a point lies on a sheet; it is nearer to this sheet than to the next one (voxels)


def fetch(scroll: str, folder: str) -> dict[str, np.ndarray]:
    file = os.path.join(folder, f"{scroll}.npz")
    if not os.path.exists(file):
        import pyarrow.parquet as pq
        import requests

        patches = {}
        for shard in range(18):
            table_ = pq.ParquetFile(io.BytesIO(requests.get(SHARDS.format(shard), timeout=900).content))
            for g in range(table_.metadata.num_row_groups):
                names = table_.read_row_group(g, columns=["id", "scroll"]).to_pylist()
                wanted = [i for i, q in enumerate(names) if q["scroll"] == scroll]
                if wanted:
                    rows = table_.read_row_group(g, columns=["z", "y", "x"]).take(wanted)
                    for j, i in enumerate(wanted):
                        patches[names[i]["id"]] = np.stack([np.array(rows[c][j].as_py(), np.float32)[::EVERY, ::EVERY] for c in "zyx"], -1)
        os.makedirs(folder, exist_ok=True)
        np.savez_compressed(file, **patches)
    with np.load(file) as z:
        return {k: z[k].astype(np.float64) for k in z.files}


class Surface:
    """A surface with a point every 4 voxels, to look up how far places are away from it."""

    def __init__(self, points, part, spacing):
        f = [max(1, round(s / 4)) for s in spacing]
        r, c = np.meshgrid(*(np.arange((n - 1) * k + 1) / k for n, k in zip(part.shape, f)), indexing="ij")
        fine = np.stack([map_coordinates(points[..., k], [r, c], order=1) for k in range(3)], -1)
        whole = map_coordinates((part > 0).astype(np.float32), [r, c], order=1) > 0.99
        n = np.cross(np.gradient(fine, axis=1), np.gradient(fine, axis=0))
        self.normal = (n / np.maximum(np.linalg.norm(n, axis=-1, keepdims=True), 1e-9))[whole]
        self.points, self.part = fine[whole], part[np.round(r).astype(int), np.round(c).astype(int)][whole]
        self.tree = cKDTree(self.points) if len(self.points) else None

    def off(self, places: np.ndarray, reach: float = 45) -> tuple[np.ndarray, np.ndarray]:
        """How far places are off the surface along its normals (nan = not beside it), and beside which part."""
        out, part = np.full(len(places), np.nan), np.zeros(len(places), int)
        if self.tree is not None:
            _, i = self.tree.query(places, distance_upper_bound=reach + 6)
            near = np.flatnonzero(i < len(self.points))
            i = i[near]
            step = places[near] - self.points[i]
            d = (step * self.normal[i]).sum(-1)
            beside = np.linalg.norm(step - d[:, None] * self.normal[i], axis=-1) < 6
            out[near[beside]], part[near[beside]] = d[beside], self.part[i[beside]]
        return out, part


def still_on(off, part, steps) -> np.ndarray:
    these = every = 0
    for axis in (0, 1):
        if off.shape[axis] <= steps:
            continue
        a, b = (tuple(slice(*s) if i == axis else slice(None) for i in (0, 1)) for s in ((steps, None), (None, -steps)))
        x, y = np.abs(off[a]), np.abs(off[b])
        pair = np.isfinite(x) & np.isfinite(y) & (part[a] == part[b])
        for here, there in ((x, y), (y, x)):
            these += int((pair & (here <= ON) & (there <= HALF)).sum())
            every += int((pair & (here <= ON)).sum())
    return np.array([these, every])


def measure(job) -> tuple[str, dict[str, np.ndarray]]:
    scroll, atlas, name, others, stack = job
    folders = {k: os.path.join(v, name) for k, v in others.items()} | {s: os.path.join(stack, f"{name}_{s}") for s in STACK if stack}
    surfaces = {k: read(f) for k, f in folders.items() if os.path.isdir(f)}
    if not surfaces:
        return name, {}
    corners = np.stack([f(points[whole > 0], 0) for points, whole, _, _ in surfaces.values() for f in (np.min, np.max)])
    low, high = corners.min(0), corners.max(0)
    near = [p for p in fetch(scroll, atlas).values() if (p[..., 0] > 0).any() and (p[p[..., 0] > 0].min(0) < high).all() and (p[p[..., 0] > 0].max(0) > low).all()]
    count: dict[str, np.ndarray] = {}
    for key, (points, whole, parts, spacing) in surfaces.items() if near else ():
        kinds = [(key, whole)] if parts is None else [("sheets", whole), ("sheets certain", parts)]
        if key == "0":
            kinds += [("middle", whole), ("middle certain", parts)]
        for label, part in kinds:
            surface = Surface(points, part, spacing)
            for patch in near:
                there = patch[..., 0] > 0
                off, on = np.full(there.shape, np.nan), np.zeros(there.shape, int)
                off[there], on[there] = surface.off(patch[there])
                for mm in (2, 4):
                    k = f"{label} {mm} mm"
                    count[k] = count.get(k, 0) + still_on(off, on, round(mm * 107 / (2 * EVERY)))
    return name, count


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("scroll")
    p.add_argument("atlas", help="folder for the patches")
    p.add_argument("folders", nargs="+", help="folder of the stacks written by sheetstack, and name=folder for single surfaces to compare with")
    p.add_argument("--only", nargs="*", help="names of surfaces (default: all)")
    p.add_argument("--csv", help="write the counts of every surface to this file")
    a = p.parse_args()
    fetch(a.scroll, a.atlas)
    others = dict(f.split("=", 1) for f in a.folders if "=" in f)
    stack = next((f for f in a.folders if "=" not in f), None)
    names = {f[: -len("_0")] for f in os.listdir(stack) if f.endswith("_0")} if stack else set(os.listdir(next(iter(others.values()))))
    names = sorted(names & set(a.only) if a.only else names)
    with ProcessPoolExecutor() as pool:
        found = [(n, c) for n, c in pool.map(measure, [(a.scroll, a.atlas, n, others, stack) for n in names]) if c]
    keys = [f"{k} {mm} mm" for mm in (2, 4) for k in (*others, "middle", "sheets", "middle certain", "sheets certain")]
    table(found, [k for k in keys if any(k in c for _, c in found)], a.csv)


if __name__ == "__main__":
    main()
