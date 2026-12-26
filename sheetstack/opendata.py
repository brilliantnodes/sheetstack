"""Finding the maps of a scroll in the public bucket of the Vesuvius Challenge.

    s3://vesuvius-challenge-open-data/PHerc0800/
        volumes/{scan}-8.640um-1.2m-116keV-masked.zarr                                              the scan
        representations/predictions/surfaces/{scan}-surface-{model}-surface-m7-L0-th0.2.zarr        where sheets are, yes or no
        representations/predictions/lasagna/{scan}-lasagna-{model}/{scroll}_cos.ome.zarr            phase of the winding
                                                                  /{scroll}_grad_mag.ome.zarr       windings per voxel
                                                                  /{scroll}_nx.ome.zarr, .._ny..    direction across the sheets

Scans with voxels of 2.4 micrometres were looked at four times coarser: their predictions are called L2 instead of L0, and
the finest of the levels inside has voxels of 9.6 micrometres.
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass

import requests

from .volume import asked

BUCKET = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"
PREDICTION = re.compile(r"(\d+)-surface-.*-surface-m7-L(\d)-th0\.2\.zarr")


@dataclass
class Addresses:
    prediction: str
    voxel_um: float
    scan: str | None = None
    phase: str | None = None
    density: str | None = None
    finer: int = 1  # voxels of the full scan, which surfaces are drawn on, along one voxel of the prediction


def read(address: str, **options) -> str:
    content = asked(requests, address, **options)
    if content is None:
        raise ValueError(f"nothing can be read at {address}")
    return content.decode()


def inside(folder: str) -> list[str]:
    """Names of the folders and files in a folder of the bucket."""
    names = re.findall(r"<(?:Prefix|Key)>([^<]+?)/?</", read(BUCKET, params={"list-type": 2, "delimiter": "/", "prefix": folder}))
    return [name[len(folder) :] for name in names if len(name) > len(folder)]


def find(scroll: str, scan: str | None = None) -> Addresses:
    """Addresses of the maps of a scroll, for example "PHerc0800". scan: the number of the scan the surface was made on
    (such as 20250521135224), needed if there are predictions for several scans."""
    maps = f"{scroll}/representations/predictions/"
    surfaces = {m[1]: (name, int(m[2])) for name in inside(maps + "surfaces/") if (m := PREDICTION.fullmatch(name))}
    volumes = {name.split("-")[0]: name for name in inside(f"{scroll}/volumes/") if name.endswith("-masked.zarr")}
    size = {k: float(re.search(r"-([\d.]+)um-", volumes[k])[1]) for k in surfaces if k in volumes}
    known = ", ".join(f"{k} ({um:g} um)" for k, um in sorted(size.items()))
    if not size:
        raise ValueError(f"{scroll}: no surface prediction in the public data")
    if scan is None and len(size) > 1:
        raise ValueError(f"{scroll}: say with --scan which scan the surface was made on; scans with a surface prediction: {known}")
    scan = scan or next(iter(size))
    if scan not in size:
        raise ValueError(f"{scroll}: no surface prediction for scan {scan}; scans that have one: {known}")
    name, level = surfaces[scan]
    out = Addresses(f"{BUCKET}{maps}surfaces/{name}/0", size[scan] * 2**level, f"{BUCKET}{scroll}/volumes/{volumes[scan]}/{level + 2}", finer=2**level)
    waves = sorted(name for name in inside(maps + "lasagna/") if name.startswith(scan))
    if waves:
        folder = f"{maps}lasagna/{waves[-1]}/"
        for name in inside(folder):
            if name.endswith("cos.ome.zarr"):
                out.phase = f"{BUCKET}{folder}{name}/{level + 2}"
            elif name.endswith("grad_mag.ome.zarr"):
                out.density = f"{BUCKET}{folder}{name}/{level + 2}"
    return out


def coarsest(maps: Addresses) -> tuple[str, tuple[str, str], float]:
    """The coarsest copies of the density map and of the two direction maps, and how many voxels of the prediction lie
    along one of theirs."""
    if maps.density is None:
        raise ValueError("no density map of this scan in the public data")
    folder = maps.density.rsplit("/", 1)[0]
    level = max(int(name) for name in inside(folder[len(BUCKET) :] + "/") if name.isdigit())
    return f"{folder}/{level}", tuple(f"{folder.replace('_grad_mag', a)}/{level}" for a in ("_nx", "_ny")), 2**level / maps.finer


def facts(scroll: str, scan: str) -> dict:
    """What the public catalogue says about a scan. None stands for what nobody has settled yet."""
    return json.loads(read(BUCKET + "metadata.json"))["samples"][scroll]["volumes"][scan]["properties"]


def middle_of(scroll: str, maps: Addresses) -> str | None:
    """The newest public umbilicus file for the scan the maps belong to, if there is one: the middle line of the scroll, in
    voxels of the full scan."""
    folder, scan = f"{scroll}/representations/umbilicus/", maps.scan.split("/volumes/")[1].split("-")[0]
    files = sorted(name for name in inside(folder) if name.startswith(scan) and name.endswith(".json"))
    return read(BUCKET + folder + files[-1]) if files else None
