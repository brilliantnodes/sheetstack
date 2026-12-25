"""A small made-up stack of papyrus sheets in which the sheet number of every place is known."""
from __future__ import annotations

import json
import os

import numpy as np
from numcodecs import Blosc
from scipy.ndimage import gaussian_filter

SHAPE = (256, 320, 448)  # voxels, z y x; the sheets cross the y axis
SHEET = 11.4  # usual distance between sheets in voxels, that is 107 micrometres at 9.362 micrometres a voxel
VOXEL_UM = 9.362


def number(points: np.ndarray) -> np.ndarray:
    """Sheet number of places z, y, x: a whole number in the middle of a sheet, .5 half way to the next one."""
    z, y, x = np.moveaxis(points, -1, 0)
    return (y + 9 * np.sin(x / 60) + 6 * np.cos(z / 45) + 5 * np.sin((x + z) / 80)) / SHEET + 0.12 * np.sin(y / 11 + x / 90)


def write_zarr(folder: str, a: np.ndarray, chunk: int, compressor=Blosc("lz4")) -> str:
    os.makedirs(folder)
    meta = dict(zarr_format=2, shape=a.shape, chunks=[chunk] * 3, dtype="|u1", order="C", fill_value=0, filters=None, dimension_separator="/")
    with open(os.path.join(folder, ".zarray"), "w") as f:
        json.dump({**meta, "compressor": compressor.get_config() if compressor else None}, f)
    for k in np.ndindex(*(-(-n // chunk) for n in a.shape)):
        part = a[tuple(slice(i * chunk, (i + 1) * chunk) for i in k)]
        if part.any():  # empty chunks are not stored
            whole = np.zeros([chunk] * 3, np.uint8)
            whole[tuple(slice(n) for n in part.shape)] = part
            os.makedirs(os.path.join(folder, str(k[0]), str(k[1])), exist_ok=True)
            with open(os.path.join(folder, *map(str, k)), "wb") as f:
                f.write(compressor.encode(whole) if compressor else whole.tobytes())
    return folder


def places(shape, coarser=1) -> np.ndarray:
    """Middle of every voxel of a volume that is `coarser` times coarser, in voxels of the fine one."""
    return np.stack(np.meshgrid(*((np.arange(n) + 0.5) * coarser - 0.5 for n in shape), indexing="ij"), -1)


def write_scroll(folder: str, seed: int = 0) -> dict[str, str]:
    """A prediction with holes, touching sheets and specks; scan (with fibres), phase and density four times coarser."""
    r = np.random.default_rng(seed)
    n = np.zeros(SHAPE, np.float32)
    for z in range(SHAPE[0]):
        n[z] = number(places((1, *SHAPE[1:]))[0] + [z, 0, 0])
    sheet = np.round(n).astype(int)
    low = sheet.min()
    fields = np.stack([gaussian_filter(r.standard_normal((SHAPE[0], SHAPE[2])), 9) for _ in range(sheet.max() - low + 1)])
    fields /= fields.std()
    z, x = np.arange(SHAPE[0])[:, None, None], np.arange(SHAPE[2])[None, None]
    field = fields[sheet - low, z, x]
    prediction = (np.abs(n - sheet) * SHEET < 1.8) & (field < 0.8)  # a fifth of every sheet is missing
    prediction |= (field < -2) & (n > sheet)  # here and there it runs into the next one
    prediction ^= gaussian_filter(r.standard_normal(SHAPE).astype(np.float32), 1.2) > 0.19  # specks
    coarse = tuple(s // 4 for s in SHAPE)
    n = number(places(coarse, 4))
    sheet = np.round(n).astype(int) - low
    z, x = np.arange(coarse[0])[:, None, None], np.arange(coarse[2])[None, None]
    bright = r.uniform(70, 190, 200)[sheet]
    bright *= 1 + 0.08 * (r.standard_normal((200, coarse[0]))[sheet, z] + r.standard_normal((200, coarse[2]))[sheet, x])  # fibres
    scan = bright * np.exp(-0.5 * ((n - np.round(n)) / 0.22) ** 2) + 30 + 12 * gaussian_filter(r.standard_normal(coarse), 0.7)
    phase = 0.5 + 0.5 * np.cos(2 * np.pi * n)
    density = np.full(coarse, 1 / SHEET)
    byte = lambda a: np.clip(np.round(a), 0, 255).astype(np.uint8)
    return {
        "prediction": write_zarr(os.path.join(folder, "prediction"), prediction.astype(np.uint8) * np.uint8(255), 128),
        "scan": write_zarr(os.path.join(folder, "scan"), byte(scan), 64, None),
        "phase": write_zarr(os.path.join(folder, "phase"), byte(255 * phase), 32),
        "density": write_zarr(os.path.join(folder, "density"), byte(1000 * density), 32),
    }


def rough_surface() -> tuple[np.ndarray, np.ndarray, float]:
    """A plane that wanders over almost two sheets, a point every 20 voxels, with a hole. -> points, mask, spacing"""
    z, x = np.meshgrid(np.arange(20.0, 240, 20), np.arange(20.0, 430, 20), indexing="ij")
    points = np.stack([z, 150 + 10 * np.sin(x / 130) + 0.03 * z, x], -1)
    mask = np.ones(z.shape, bool)
    mask[4:6, 10:12] = False
    return points, mask, 20.0
