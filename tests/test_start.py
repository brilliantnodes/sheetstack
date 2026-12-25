"""Rough surfaces from a middle line and a density map, in a made-up scroll that is round."""
import json
import sys

import numpy as np
from made_up import places, write_zarr

from sheetstack import start
from sheetstack.surface import read_tifxyz

WINDINGS = 88  # per 1000 voxels


def middle(z):
    return np.stack([z, 400 + 0.1 * z, 420 - 0.05 * z], -1)


def test_turns_are_counted_from_the_middle(tmp_path, monkeypatch):
    p = places((40, 100, 100), 8)
    off = np.linalg.norm((p - middle(p[..., 0]))[..., 1:], axis=-1)
    density = write_zarr(str(tmp_path / "density"), np.where(off < 300, WINDINGS, 0).astype(np.uint8), 32)
    points = [dict(zip("zyx", np.round(4 * m + 1.5))) for m in middle(np.arange(-900.0, 1300, 30))[::-1]]  # drawn on the full scan
    line = middle(np.arange(-900.0, 1300, 30))
    (tmp_path / "line.json").write_text(json.dumps({"control_points": [dict(zip("zyx", m)) for m in line.tolist()]}))
    assert np.abs(start.middle_line(json.dumps({"control_points": points}), 4) - line).max() < 0.2
    monkeypatch.setattr(sys, "argv", ["", str(tmp_path / "out"), "--density", density, "--coarser", "8", "--middle", str(tmp_path / "line.json"), "--height", "40", "--tall", "200", "--turn", "10", "20", "40"])
    start.main()
    assert sorted(f.name for f in (tmp_path / "out").iterdir()) == ["z00040_t010", "z00040_t020"]  # there is no turn 40
    for number in (10, 20):
        points, mask, spacing = read_tifxyz(str(tmp_path / "out" / f"z00040_t{number:03d}"))
        assert mask.all() and spacing == (20, 20) and points[0, 0, 0] == 40 and points[-1, 0, 0] == 240
        radius = np.linalg.norm((points - middle(points[..., 0]))[..., 1:], axis=-1)
        assert np.abs(radius - number * 1000 / WINDINGS).max() < 2
        step = np.linalg.norm(np.diff(points, axis=1), axis=-1)
        assert np.abs(step / 20 - 1).max() < 0.1 and abs(points.shape[1] - (2 * np.pi * radius.mean() + 200) / 20) < 2  # once around and 200 voxels more
        end, beginning = points[:, -1], points[:, :20]
        assert np.linalg.norm(end[:, None] - beginning, axis=-1).min(1).max() < 12  # where its end lies on its beginning
