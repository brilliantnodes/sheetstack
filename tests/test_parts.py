"""The single steps, each on something small with a known answer."""
import json

import numpy as np
import pytest
from scipy.ndimage import gaussian_filter
from made_up import places, write_zarr

from sheetstack import opendata
from sheetstack.check import parts, without_fibres, without_holes
from sheetstack.counting import SHEET_UM, Counter
from sheetstack.follow import put_together, steps
from sheetstack.pipeline import read_cells
from sheetstack.straighten import slopes
from sheetstack.surface import cells, continue_over_holes, normals, quad_areas, read_tifxyz, refine, spread, write_tifxyz
from sheetstack.volume import Volume, prediction


def test_volume_gives_the_voxels_that_are_there(tmp_path):
    r = np.random.default_rng(0)
    a = r.integers(1, 255, (150, 140, 200), np.uint8)
    a[:, :64, :64] = 0  # chunks that are not stored
    plain, bits = Volume(write_zarr(str(tmp_path / "a"), a, 64)), Volume(write_zarr(str(tmp_path / "b"), a, 50, None), bits=True)
    points = r.uniform(-10, 210, (5000, 3))
    normal = np.tile([0.0, 0.6, 0.8], (len(points), 1))
    k = np.floor(points[None] + np.arange(-6, 7)[:, None, None] * normal[None] + 0.5).astype(int)
    inside = ((k >= 0) & (k < a.shape)).all(-1)
    want = np.where(inside, a[tuple(np.moveaxis(np.clip(k, 0, np.array(a.shape) - 1), -1, 0))], 0)
    assert (plain.layers(points, normal, 6) == want).all()
    assert (bits.layers(points, normal, 6) == 255 * (want > 127)).all()


def test_volume_between_voxels(tmp_path):
    p = places((70, 70, 70))
    a = np.round(p @ [1.0, 0.5, 2.0]).astype(np.uint8)
    points = np.random.default_rng(1).uniform(10, 60, (500, 3))
    normal = np.tile([1.0, 0.0, 0.0], (500, 1))
    found = Volume(write_zarr(str(tmp_path / "a"), a, 32)).smooth_layers(points, normal, 3).astype(float)
    want = (points[None] + np.arange(-3, 4)[:, None, None] * normal[None]) @ [1.0, 0.5, 2.0]
    assert np.abs(found - want).max() < 1.2


def test_what_a_volume_forgot_or_could_not_fetch_is_fetched_again(tmp_path, monkeypatch):
    a = np.random.default_rng(2).integers(1, 255, (90, 90, 90), np.uint8)
    points, normal = np.random.default_rng(3).uniform(10, 80, (300, 3)), np.tile([1.0, 0.0, 0.0], (300, 1))
    volume = Volume(write_zarr(str(tmp_path / "a"), a, 32))
    with monkeypatch.context() as m:
        m.setattr(volume, "_chunk", lambda index: 1 / 0)
        with pytest.raises(ZeroDivisionError):
            volume.layers(points, normal, 2)
    found = volume.layers(points, normal, 2)
    assert (found > 0).all()
    volume.forget(volume.data.nbytes)
    assert len(volume.data)
    volume.forget(0)
    assert not len(volume.data) and (volume.layers(points, normal, 2) == found).all()


def test_a_phase_map_is_asked_like_a_prediction(tmp_path):
    z = np.arange(40) * 2 + 0.5  # voxels twice as large; a sheet every 12 voxels, the first one at 0
    phase = np.round(255 * (0.5 + 0.5 * np.cos(2 * np.pi * z / 12))).astype(np.uint8)
    address = write_zarr(str(tmp_path / "phase"), np.broadcast_to(phase[:, None, None], (40, 20, 20)).copy(), 16)
    volume = prediction(address, 2)
    assert list(volume.shape) == [80, 40, 40]
    at = np.array([[36.0, 20, 20], [42, 20, 20]])  # on a sheet, and half way to the next one
    layers = volume.layers(at, np.broadcast_to([1.0, 0, 0], at.shape), 6)
    assert set(np.unique(layers)) == {0, 255}
    assert (layers[5:8] == 255).all(0).tolist() == [True, False] and (layers[5:8] == 0).all(0).tolist() == [False, True]
    assert 3 <= (layers[:12, 0] > 0).sum() <= 5  # of the 12 voxels from one sheet to the next, as in a prediction
    assert isinstance(prediction(address), Volume)  # without the second number it is one


def test_a_missing_volume_is_said_so(tmp_path):
    with pytest.raises(FileNotFoundError, match="no Zarr v2 array"):
        Volume(str(tmp_path / "nothing"))


def test_coarser_volumes_are_read_at_the_same_places(tmp_path):
    fine = lambda p: p @ [0.4, 0.3, 0.2]
    volume = Volume(write_zarr(str(tmp_path / "a"), np.round(fine(places((60, 60, 60), 4))).astype(np.uint8), 32))
    y, x = np.mgrid[40:200:4, 40:200:4].astype(float)
    points = np.stack([np.full(y.shape, 90.0), y, x], -1)
    normal = np.tile([1.0, 0, 0], (*y.shape, 1))
    found = read_cells(volume, 4, points, normal, np.ones(y.shape, bool), 12)
    want = fine(points[1::4, 1::4])  # the places looked up in a cell are its grid points 0 and 2 on either side
    assert np.abs(found[12] - want).max() < 1.5
    assert np.polyfit(np.arange(25), found[:, 3, 3], 1)[0] == pytest.approx(0.4, abs=0.05)


def test_tifxyz_there_and_back(tmp_path):
    r = np.random.default_rng(0)
    points, mask = r.uniform(100, 5000, (12, 17, 3)), r.random((12, 17)) > 0.2
    write_tifxyz(str(tmp_path / "s"), points, mask, (20, 20), 9.362, sheet=3)
    p, m, spacing = read_tifxyz(str(tmp_path / "s"))
    assert (m == mask).all() and spacing == (20, 20) and np.abs(p - points)[mask].max() <= 1 / 32
    meta = json.loads((tmp_path / "s" / "meta.json").read_text())
    assert meta["format"] == "tifxyz" and meta["scale"] == [0.05, 0.05] and meta["sheet"] == 3 and meta["area_cm2"] > 0


def test_holes_and_margins_are_filled_in_the_same_way_everywhere():
    y, x = np.mgrid[0:14, 0:700].astype(float)
    plane = np.stack([9000 + 20 * y + 3 * x, 7000 - 5 * y + 19 * x, 100 + 2 * y - 6 * x], -1)
    mask = np.zeros(y.shape, bool)
    mask[3:-3, 3:-3] = True
    mask[6:8, 10:13] = mask[6:8, 640:643] = False
    p, have = continue_over_holes(np.where(mask[..., None], plane, 0), mask)
    assert have.all() and np.abs(p - plane)[1:-1, 1:-1].max() < 0.5


def test_refine_keeps_a_bent_surface_and_its_holes():
    y, x = np.mgrid[0:12, 0:20] * 20.0
    bent = lambda y, x: np.stack([500 + y, 800 + 0.0005 * x**2, 300 + x], -1)
    mask = np.ones(y.shape, bool)
    mask[5, 8:10] = False
    p, m = refine(bent(y, x), mask, (20, 20))
    row, column = p[..., 0] - 500, p[..., 2] - 300
    assert np.abs(p - bent(row, column))[4:-4, 4:-4].max() < 0.5
    assert not m[25, 42] and m.mean() > 0.9
    assert p.shape == (56, 96, 3) and np.abs(p[55, 95] - bent(220, 380)).max() < 1
    assert quad_areas(p, np.ones(m.shape, bool)).sum() == pytest.approx(220 * 380, rel=0.05)
    assert (np.abs(normals(p)[..., 1]) > 0.9).all()


def test_slopes_and_the_heights_they_belong_to():
    # sheets that rise by half a voxel per grid step along the rows and fall by a quarter along the columns
    rows, columns = np.mgrid[0:64, 0:80].astype(float)
    height = 0.5 * columns - 0.25 * rows
    z = np.arange(41)[:, None, None] - 20
    layers = 255 * (np.abs((z - height + 5.5) % 11 - 5.5) < 1.5)
    down, along, clear = slopes(layers.astype(np.uint8), 8.0, 2.0)
    inner = (slice(8, -8), slice(8, -8))
    assert np.median(down[inner]) == pytest.approx(-0.25, abs=0.06) and np.median(along[inner]) == pytest.approx(0.5, abs=0.06)
    assert np.median(clear[inner]) > 0.5
    # one slope that is plainly wrong does no harm
    a, b = np.full((9, 12), 1.0), np.full((10, 11), -2.0)
    a[4, 5] = 30
    u = put_together((a, np.ones(a.shape)), (b, np.ones(b.shape)), rounds=12, cut=0.5)
    want = np.arange(10)[:, None] - 2.0 * np.arange(12)
    assert np.abs(u - u.mean() - want + want.mean()).max() < 0.3


def test_steps_find_how_far_a_column_has_moved():
    r = np.random.default_rng(0)
    pile = np.convolve(r.random(140), np.ones(4) / 4, "same") * 100
    height = np.round(2.5 * np.sin(np.arange(40) / 5))[None] + np.array([0, 2, 3, 3, 1, 0])[:, None]
    layer = np.arange(-40, 41)[:, None, None]
    volume = np.interp(layer - height + 70, np.arange(140), pile).astype(np.float32)
    down, along = steps([volume], np.zeros(height.shape))
    assert np.abs(down[0] - np.diff(height, axis=0)).max() < 0.3 and np.abs(along[0] - np.diff(height, axis=1)).max() < 0.3
    u = put_together(down, along)
    assert np.abs((u - u.mean()) - (height - height.mean())).max() < 0.4


def test_one_sheet_further_or_two():
    um = 9.362
    one = SHEET_UM / um
    shape = (81, 4, 5)
    # by the distance alone
    zero = np.zeros(shape[1:])
    doubt = Counter(um).doubt
    assert doubt(zero, zero + one).max() < 0.1 < 0.7 < doubt(zero, zero + 1.7 * one).min() < doubt(zero, zero + 2 * one).min()
    assert doubt(zero, zero + 0.5 * one).min() > 0.7
    # the density settles what the distance leaves open: 1.45 usual distances with the windings of one sheet, or of two
    for windings, wanted in ((1.0, True), (2.0, False)):
        density = np.full(shape, 1.1 / one, np.float32)
        density[40 : 40 + int(1.45 * one) + 2] = windings * 1.1 / (1.45 * one)
        c = Counter(um, density, np.ones(shape[1:], bool))
        assert (c.doubt(zero, zero + 1.45 * one) < 0.7).all() == wanted
    # in a loose stack a sheet may be twice as far away, or touch all the same; two that touch are as far away as one
    density = np.full(shape, 1.08 / (2 * one), np.float32)
    density[40 : 40 + int(2 * one) + 2] = 1.08 / one
    c = Counter(um, density, np.ones(shape[1:], bool))
    assert c.doubt(zero - 2 * one, zero).max() < 0.3 and c.doubt(zero, zero + one).max() < 0.3 and c.doubt(zero, zero + 2 * one).min() > 2


def test_parts_are_cut_at_thin_bridges():
    good = np.zeros((40, 60), bool)
    good[5:30, 5:25] = good[5:20, 32:50] = good[12:14, 25:32] = True
    good[35:38, 2:6] = True  # too small
    p = parts(good)
    assert set(np.unique(p)) == {0, 1, 2} and p[10, 10] == 1 and p[10, 40] == 2 and p[36, 3] == 0


def test_maps_are_found_in_the_public_bucket(monkeypatch):
    surface, wave = "{}-surface-20260413222639-surface-m7-L{}-th0.2.zarr", "{}-lasagna-20260419180421{}"
    bucket = {
        "PHerc0800/representations/predictions/surfaces/": [surface.format("20250521135224", 0), "20250521135224-surface-other-L0.zarr"],
        "PHerc0800/representations/predictions/lasagna/": [wave.format("20250521135224", "")],
        f"PHerc0800/representations/predictions/lasagna/{wave.format('20250521135224', '')}/": ["PHerc0800_cos.ome.zarr", "PHerc0800_grad_mag.ome.zarr", "PHerc0800_nx.ome.zarr"],
        "PHerc0800/volumes/": ["20250521135224-8.640um-1.2m-116keV-masked.zarr", "20250521135224-8.640um-1.2m-116keV.zarr"],
        # two scans, the finer one looked at four times coarser
        "PHerc0814/representations/predictions/surfaces/": [surface.format("20250804134230", 0), surface.format("20260309142202", 2)],
        "PHerc0814/representations/predictions/lasagna/": [wave.format("20260309142202", "-L2")],
        f"PHerc0814/representations/predictions/lasagna/{wave.format('20260309142202', '-L2')}/": ["PHerc0814-las_cos.ome.zarr", "PHerc0814-las_grad_mag.ome.zarr"],
        "PHerc0814/volumes/": ["20250804134230-9.362um-1.2m-113keV-masked.zarr", "20260309142202-2.399um-0.2m-78keV-masked.zarr"],
    }
    monkeypatch.setattr(opendata, "inside", lambda folder: bucket.get(folder, []))
    a = opendata.find("PHerc0800")
    assert a.voxel_um == 8.64 and a.finer == 1 and a.prediction.endswith("surface-m7-L0-th0.2.zarr/0") and a.scan.endswith("116keV-masked.zarr/2")
    assert a.phase.endswith("_cos.ome.zarr/2") and a.density.endswith("_grad_mag.ome.zarr/2")
    a = opendata.find("PHerc0814", "20260309142202")
    assert a.voxel_um == pytest.approx(9.596) and a.finer == 4 and a.prediction.endswith("surface-m7-L2-th0.2.zarr/0") and a.scan.endswith("78keV-masked.zarr/4")
    assert a.phase.endswith("_cos.ome.zarr/4") and a.density.endswith("_grad_mag.ome.zarr/4")
    assert opendata.find("PHerc0814", "20250804134230").phase is None
    with pytest.raises(ValueError, match="say with --scan .*20250804134230 .9.362 um., 20260309142202 .2.399 um."):
        opendata.find("PHerc0814")
    with pytest.raises(ValueError, match="no surface prediction for scan 2024"):
        opendata.find("PHerc0800", "2024")
    with pytest.raises(ValueError, match="no surface prediction in the public data"):
        opendata.find("PHerc9999")


def test_a_phase_map_is_found_where_there_is_no_prediction(monkeypatch):
    wave, scans = "{}-lasagna-20260625120000-L2", ("20251217075048", "20260102150214", "20250728140407")
    volumes = [f"{scan}-{um}um-0.2m-78keV-masked.zarr" for scan, um in zip(scans, ("2.399", "2.403", "9.362"))]
    maps = "PHerc0139/representations/predictions/"
    bucket = {
        maps + "surfaces/": ["20250728140407-surface-20260413222639-surface-m7-L0-th0.2.zarr"],
        maps + "lasagna/": [wave.format(scan) for scan in scans[:2]],
        "PHerc0139/volumes/": volumes,
    }
    for scan, levels in zip(scans, (["3", "4", "5"], [])):
        bucket[f"{maps}lasagna/{wave.format(scan)}/"] = ["las_cos.ome.zarr", "las_grad_mag.ome.zarr"][len(levels) == 0 :]
        bucket[f"{maps}lasagna/{wave.format(scan)}/las_cos.ome.zarr/"] = [*levels, ".zattrs"]
    monkeypatch.setattr(opendata, "inside", lambda folder: bucket.get(folder, []))
    a = opendata.find("PHerc0139", scans[0])  # its finest level is twice as coarse as a prediction would be
    assert a.larger == 2 and a.prediction.endswith("las_cos.ome.zarr/3") and a.phase.endswith("las_cos.ome.zarr/4")
    assert a.finer == 4 and a.voxel_um == pytest.approx(9.596) and a.scan.endswith(volumes[0] + "/4")
    a = opendata.find("PHerc0139")  # the one scan with a prediction goes first
    assert a.larger == 0 and a.prediction.endswith("surface-m7-L0-th0.2.zarr/0") and a.scan.endswith(volumes[2] + "/2") and a.phase is None
    with pytest.raises(ValueError, match="no phase map that could stand in"):
        opendata.find("PHerc0139", scans[1])


def test_spread_is_the_reverse_of_cells():
    rows, columns = np.mgrid[0:40, 0:48].astype(float)
    a = 3 + 0.2 * rows - 0.1 * columns
    assert np.abs(spread(cells(a, 4), a.shape, 4) - a)[2:-2, 2:-2].max() < 1e-9


def test_small_holes_are_filled_and_large_ones_stay():
    whole = np.ones((40, 60), bool)
    whole[30:32, 40:42] = False  # torn
    good = whole.copy()
    good[5:9, 5:11] = False  # 24 cells
    good[15:25, 10:20] = False  # 100 cells
    good[29:33, 39:43] = False  # a small hole around the tear
    good[0:3, 50:55] = False  # open to the edge
    filled = without_holes(good, whole)
    assert filled[5:9, 5:11].all()
    assert (filled == good)[9:].all() and not filled[0:3, 50:55].any()


def test_a_smooth_wall_has_no_fibres():
    r = np.random.default_rng(3)
    fibres = gaussian_filter(r.normal(size=(120, 1)), (1, 0)) + gaussian_filter(r.normal(size=(1, 160)), (0, 1))
    papyrus = 100 + 12 * fibres / fibres.std() + r.normal(size=(120, 160))
    wall = 110 + gaussian_filter(r.normal(size=(120, 160)), 1)
    image = np.concatenate([papyrus, wall], 1).round().astype(np.uint8)
    image[:, -8:] = 0  # beyond the papyrus
    found = without_fibres(image)
    assert found.shape == (30, 80)
    assert not found[:, :35].any() and found[:, 42:78].all()
