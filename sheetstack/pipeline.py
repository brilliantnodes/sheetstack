"""From a rough surface to clean sheets on disk."""
from __future__ import annotations

import json
import os
import time
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter

from . import __version__
from .check import LEVEL, certain, chance
from .even import even
from .opendata import Addresses
from .stack import Columns, Fitter, Stack, are_alone, fit
from .straighten import CELL, best_place, read_layers, slopes, straighten, walk
from .surface import STEP, at_places, cells, normals, quad_areas, read_tifxyz, refine, spread, without_leaps, write_tifxyz
from .volume import Crests, Volume, prediction

REACH = 40  # layers on either side of the straightened surface; up to three times as many where a scroll is wound loosely
WORTH = 0.15  # a stack is moved as a whole if it holds so much more of the rough surface at another place


@dataclass
class Maps:
    """The volumes a stack is read from. Only the prediction is needed, on the voxel grid of the surface; the others may
    be coarser copies, and every one of them makes the result better (see README)."""

    prediction: Volume | Crests
    voxel_um: float
    scan: Volume | None = None
    phase: Volume | None = None
    density: Volume | None = None
    finer: int = 1  # surfaces are drawn on a grid with so many voxels along one voxel of the prediction

    @classmethod
    def open(cls, a: Addresses) -> "Maps":
        more = {k: Volume(getattr(a, k)) for k in ("scan", "phase", "density") if getattr(a, k)}
        return cls(prediction(a.prediction, a.larger), a.voxel_um, finer=a.finer, **more)

    def coarser(self, volume: Volume) -> int:
        """How many voxels of the prediction one voxel of another volume covers along each side: a power of two."""
        return int(2 ** np.round(np.log2(self.prediction.shape[0] / volume.shape[0])))

    def forget(self) -> None:
        """What earlier surfaces left in memory helps the next one if it lies close by. But it must not pile up."""
        for volume in (self.prediction, self.scan, self.phase, self.density):
            if volume is not None:
                volume.forget()


@dataclass
class Result:
    points: np.ndarray  # the straightened surface, one point every 4 voxels
    normal: np.ndarray
    mask: np.ndarray
    columns: Columns
    stack: Stack
    chance: np.ndarray  # chance that a cell is on the right sheet [sheets, rows, columns]
    parts: np.ndarray | None = None  # [sheets, rows, columns], 0 = not certain
    flat: np.ndarray | None = None  # the scan along every sheet, at every point [sheets, rows, columns], bytes

    def sheet(self, i: int) -> np.ndarray:
        """Points of sheet i on the grid of the straightened surface, cut to whole cells."""
        h, w = self.stack.heights.shape[1:]
        height = spread(self.stack.heights[i], (h * CELL, w * CELL), CELL)
        return self.points[: h * CELL, : w * CELL] + height[..., None] * self.normal[: h * CELL, : w * CELL]


def read_cells(volume: Volume, coarser: int, points: np.ndarray, normal: np.ndarray, mask: np.ndarray, reach: int) -> np.ndarray:
    """Means of a coarser volume over the cells, layer by layer along the normals [2 reach + 1, rows, columns]. Four
    places are looked up in every cell."""
    h, w = mask.shape[0] // CELL * CELL, mask.shape[1] // CELL * CELL
    use = mask[:h:2, :w:2]
    p, n = points[:h:2, :w:2][use], normal[:h:2, :w:2][use]
    out = np.zeros((2 * reach + 1, *use.shape), np.float32)
    out[:, use] = volume.smooth_layers((p + 0.5) / coarser - 0.5, n / coarser, reach)
    share = cells(use.astype(np.float32), CELL // 2)
    return np.stack([cells(a, CELL // 2) for a in out]) / np.maximum(share, 1e-6)


def read_columns(maps: Maps, points: np.ndarray, normal: np.ndarray, mask: np.ndarray, reach: int = REACH) -> Columns:
    layers = read_layers(maps.prediction, points, normal, mask, reach)
    more = {}
    for name, unit in (("scan", 1), ("phase", 255), ("density", 1000)):
        volume = getattr(maps, name)
        if volume is not None:
            more[name] = read_cells(volume, maps.coarser(volume), points, normal, mask, reach) / unit
    return Columns(layers, cells(mask.astype(np.float32), CELL), cells(slopes(layers, 14.0, 2.0)[2], CELL), maps.voxel_um, **more)


def seen_flat(scan: Volume, coarser: int, points: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """The papyrus along a surface: means over three layers of the scan [rows, columns], bytes, 0 = no papyrus."""
    out = np.zeros(mask.shape, np.uint8)
    out[mask] = np.clip(scan.smooth_layers((points[mask] + 0.5) / coarser - 0.5, normals(points)[mask] / coarser, coarser)[::coarser].mean(0), 1, 255)
    return out


def along_first(maps: Maps, points: np.ndarray, mask: np.ndarray, log=None) -> tuple[np.ndarray, np.ndarray, float]:
    """A straightened surface laid along the first sheet that is found, and the distance between neighbouring sheets. The
    columns run parallel to the sheets then, and neighbouring columns look more alike, which helps most where the papyrus
    is crushed."""
    normal = normals(points)
    alone = fit(read_columns(maps, points, normal, mask), 1)
    first = alone.heights[0]
    points, mask = even(points + spread(gaussian_filter(first, 1.0, mode="nearest"), mask.shape, CELL)[..., None] * normal, mask)
    if log:
        low, high = np.percentile(first, [5, 95])
        log(f"followed: nine tenths moved by {low:.1f} to {high:.1f} voxels")
    return points, mask, alone.distance


def look_again(maps: Maps, points: np.ndarray, normal: np.ndarray, mask: np.ndarray, stack: Stack) -> None:
    """A second look at every sheet, from the middle one outwards, now with the columns laid along it. So every sheet is seen
    as well as the middle one, which the columns ran along before; it is still held to one sheet further than the last."""
    alone = are_alone(stack.heights, stack.distance)
    for number in sorted(stack.numbers, key=abs):
        i, side = stack.numbers.index(number), int(np.sign(number))
        height = gaussian_filter(stack.heights[i], 1.0, mode="nearest")
        sheet = points + spread(height, mask.shape, CELL)[..., None] * normal
        fitter = Fitter(read_columns(maps, sheet, normals(sheet), mask))
        found = fitter.settled(np.zeros(fitter.shape), stack.heights[i - side] - height if side else None, side, held=True)
        stack.score[i] = fitter.score(found)
        stack.heights[i] = height + fitter.centred(found, alone[i])


def enough(mask: np.ndarray) -> bool:
    """Whether there is papyrus on so much of a surface that one can work with it."""
    return (cells(mask.astype(np.float32), CELL) > 0.5).sum() >= 64


def separate(maps: Maps, points: np.ndarray, mask: np.ndarray, count: int = 5, level: float = LEVEL, log=None) -> Result:
    """points, mask: a surface with a point every 4 voxels (see `refine`); count: how many sheets; level: the least chance
    of being right for the parts that are called certain."""
    if not enough(mask):
        raise ValueError(f"too small: papyrus must cover at least 64 squares of {CELL * STEP} x {CELL * STEP} voxels")
    some = tuple(np.argwhere(mask)[::200].T)
    if maps.prediction.layers(points[some], normals(points)[some], REACH).any(0).mean() < 0.1:
        raise ValueError("the prediction shows hardly any papyrus around this surface; was it made on another scan, or is it drawn on another grid (--surface-voxel-um)?")
    rough, there = points, mask
    points, mask = straighten(maps.prediction, points, mask, log=log)
    points, mask, distance = along_first(maps, points, mask, log)
    way, now, then = best_place(points, mask, rough, there, count / 2 * distance)
    if then > now + WORTH:
        if log:
            log(f"moved as a whole by {way:.0f} voxels: there the stack holds {then:.0%} of the rough surface, not {now:.0%}")
        points, mask, distance = along_first(maps, *walk(maps.prediction, points, mask, way, log), log)
    unbroken = without_leaps(points, mask)
    if not enough(unbroken):
        raise ValueError("this surface leaps nearly everywhere: too little of it hangs together")
    normal = normals(points)
    room = int(np.clip(round((count / 2 + 1) * distance), REACH, 3 * REACH))  # for all sheets, and one more on either side
    columns = read_columns(maps, points, normal, mask, room)
    stack = fit(columns, count, log=log)
    look_again(maps, points, normal, mask, stack)
    result = Result(points, normal, unbroken, columns, stack, chance(stack))
    if maps.scan is not None:
        h, w = columns.papyrus.shape
        inside = result.mask[: h * CELL, : w * CELL]
        result.flat = np.stack([seen_flat(maps.scan, maps.coarser(maps.scan), result.sheet(i), inside) for i in range(count)])
    result.parts = certain(points, columns.papyrus, stack, level, result.flat)
    return result


def picture(flat: np.ndarray, sure: np.ndarray):
    """The papyrus seen flat, one pixel for every point; what is not certain is darker."""
    from PIL import Image

    low, high = np.percentile(flat[flat > 0], [1, 99.7]) if flat.any() else (0, 1)
    light = np.clip((flat - low) / max(high - low, 1), 0, 1) * np.where(sure, 1, 0.45) * (flat > 0)
    return Image.fromarray((255 * light).astype(np.uint8))


def save(result: Result, folder: str, name: str, every: tuple[float, float], title: str | None = None, finer: int = 1, **more) -> dict:
    """One tifxyz folder per sheet, with a grid point every so many voxels down and along. All sheets of a stack share the
    grid: the same row and column is the same place on the next sheet.

    x, y, z.tif hold the whole sheet, carried on over holes; mask.tif holds the parts that are certain, parts.tif their
    numbers, chance.tif the chance of being right, flat.jpg the papyrus seen flat. title: the name inside the files, if it
    is another than that of the folders. finer: as in `Maps`; the sheets are drawn on the grid the surface came on."""
    import tifffile

    um = result.columns.voxel_um
    report = {"name": name, "sheetstack": __version__, "voxel_um": um, "finer": finer, **more, "sheets": {}}
    where = np.argwhere(result.mask[: result.parts.shape[1] * CELL, : result.parts.shape[2] * CELL])
    rows, columns = np.meshgrid(*(np.arange(a, b + 1e-6, e / STEP) for a, b, e in zip(where.min(0), where.max(0), every)), indexing="ij")
    near = np.round(rows).astype(int), np.round(columns).astype(int)
    papyrus, cell = result.mask[near], (near[0] // CELL, near[1] // CELL)
    for i, number in enumerate(result.stack.numbers):
        points = at_places(result.sheet(i), rows, columns)
        parts = np.where(papyrus, result.parts[i][cell], 0)
        ending = f"_{'pm'[number < 0] if number else ''}{abs(number)}"
        to = os.path.join(folder, name + ending)
        meta = write_tifxyz(to, points, papyrus, every, um, finer, name=(title or name) + ending, sheet=int(number), source=title or name)
        for file, a in (("mask", 255 * (parts > 0)), ("parts", np.minimum(parts, 255)), ("chance", np.where(papyrus, 255 * result.chance[i][cell], 0))):
            tifffile.imwrite(os.path.join(to, f"{file}.tif"), a.astype(np.uint8), compression="zlib")
        if result.flat is not None:
            (r0, c0), (r1, c1) = where.min(0), where.max(0) + 1
            sure = np.kron(result.parts[i] > 0, np.ones((CELL, CELL), bool))
            picture(result.flat[i][r0:r1, c0:c1], sure[r0:r1, c0:c1]).save(os.path.join(to, "flat.jpg"), quality=80)
        cm2 = (um * 1e-4) ** 2
        report["sheets"][f"{number:+d}"] = {
            "area_cm2": round(meta["area_cm2"], 3),
            "certain_cm2": round(float(quad_areas(points, parts > 0).sum()) * cm2, 3),
            "largest_part_cm2": round(float(quad_areas(points, parts == 1).sum()) * cm2, 3),
        }
    with open(os.path.join(folder, f"{name}.json"), "w") as f:
        json.dump(report, f, indent=1)
    return report


def run(surface: str, maps: Maps, folder: str, count: int = 5, every: float | None = None, level: float = LEVEL, log=print, name: str | None = None) -> tuple[Result, dict]:
    """The whole way for one tifxyz folder. The sheets get a point every so many voxels, as many as the surface has. name:
    what the stack is called, if not as the surface is. That is for a surface which is a sheet of another stack, and such a
    sheet is taken whole: what is not certain of it is as good a beginning as any rough surface."""
    start = time.time()
    maps.forget()
    points, mask, spacing = read_tifxyz(surface, maps.finer, whole=name is not None)
    if not mask.any():
        raise ValueError("no point of this surface holds papyrus")
    every = (every / maps.finer,) * 2 if every else spacing
    points, mask = refine(points, mask, spacing)
    result = separate(maps, points, mask, count, level, log)
    if name:
        title = name
    else:
        name = os.path.basename(os.path.normpath(surface))
        with open(os.path.join(surface, "meta.json")) as f:
            title = json.load(f).get("uuid", name)
    used = {k: getattr(maps, k).address for k in ("prediction", "scan", "phase", "density") if getattr(maps, k) is not None}
    if isinstance(maps.prediction, Crests):
        used["larger"] = maps.prediction.larger
    report = save(result, folder, name, every, title, maps.finer, maps=used, seconds=round(time.time() - start))
    if log:
        log(f"{name}: {time.time() - start:.0f} s, certain (cm2) " + ", ".join(f"sheet {k} {v['certain_cm2']:.2f} of {v['area_cm2']:.2f}" for k, v in report["sheets"].items()))
    return result, report
