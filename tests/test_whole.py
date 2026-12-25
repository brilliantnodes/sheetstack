"""From a rough surface to files on disk, on a made-up scroll in which the right answer is known."""
import json
import os

import numpy as np
import pytest
import tifffile
from made_up import VOXEL_UM, number, rough_surface

from sheetstack.opendata import Addresses
from sheetstack.pipeline import Maps, run, save
from sheetstack.surface import read_tifxyz, write_tifxyz


def on_one_sheet(points, where):
    """The most common sheet number of a surface, and the share of its points that are on it."""
    n = np.round(number(points[where])).astype(int)
    values, counts = np.unique(n, return_counts=True)
    return values[counts.argmax()], counts.max() / counts.sum()


@pytest.mark.parametrize("names, least", [(("scan", "phase", "density"), 0.985), (("scan",), 0.95), ((), 0.95)])
def test_every_sheet_stays_on_one_turn(scroll, tmp_path, names, least):
    points, mask, spacing = rough_surface()
    assert on_one_sheet(points, mask)[1] < 0.6  # the rough surface does not
    write_tifxyz(str(tmp_path / "rough"), points, mask, (spacing, spacing))
    maps = Maps.open(Addresses(scroll["prediction"], VOXEL_UM, **{k: scroll[k] for k in names}))
    result, report = run(str(tmp_path / "rough"), maps, str(tmp_path / "out"), log=None)
    assert result.stack.numbers == [-2, -1, 0, 1, 2]

    sheets = []
    for number_, name in zip(result.stack.numbers, ("m2", "m1", "0", "p1", "p2")):
        folder = tmp_path / "out" / f"rough_{name}"
        whole = np.stack([tifffile.imread(folder / f"{a}.tif") for a in "zyx"], -1).astype(float)
        there = whole[..., 0] > 0
        edges = np.concatenate([np.linalg.norm(np.diff(whole, axis=k), axis=-1)[there.take(range(1, n), k) & there.take(range(n - 1), k)] for k, n in enumerate(there.shape)])
        # an even grid, as wide as that of the rough surface; two sheets further out in a bend it is a little wider
        assert np.abs(edges / 20 - 1).max() < (0.2 if number_ else 0.06)
        sheet, share = on_one_sheet(whole, there)
        assert share > least
        sheets.append(sheet)
        # mask.tif holds the certain parts, and read_tifxyz keeps to it
        sure, certain, steps = read_tifxyz(str(folder))
        assert steps == (20, 20) and 0.3 < certain.mean() < 1
        assert on_one_sheet(sure, certain) == (sheet, pytest.approx(1, abs=0.01))
        assert np.median(np.abs(number(sure[certain]) - sheet)) < 0.12  # and close to its middle
    assert sheets == list(range(sheets[0], sheets[0] + 5)) or sheets == list(range(sheets[0], sheets[0] - 5, -1))

    with open(os.path.join(tmp_path, "out", "rough.json")) as f:
        assert json.load(f) == json.loads(json.dumps(report))
    # the same sheet with a point every 8 voxels goes through the same places
    save(result, str(tmp_path / "finer"), "rough", (8, 8))
    coarse, fine = (np.stack([tifffile.imread(tmp_path / k / "rough_0" / f"{a}.tif") for a in "zyx"], -1)[::n, ::n] for k, n in (("out", 2), ("finer", 5)))
    both = (coarse > 0).all(-1) & (fine > 0).all(-1)
    assert fine.shape == coarse.shape and both.mean() > 0.8 and np.abs(fine - coarse)[both].max() < 0.05

    area = report["sheets"]["+0"]
    assert 0 < area["certain_cm2"] <= area["area_cm2"] < 0.1
