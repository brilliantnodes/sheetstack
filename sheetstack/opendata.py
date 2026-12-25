"""Finding the maps of a scroll in the public bucket of the Vesuvius Challenge.

    s3://vesuvius-challenge-open-data/PHerc0800/
        volumes/{scan}-8.640um-1.2m-116keV-masked.zarr                                              the scan
        representations/predictions/surfaces/{scan}-surface-{model}-surface-m7-L0-th0.2.zarr        where sheets are, yes or no
        representations/predictions/lasagna/{scan}-lasagna-{model}/{scroll}_cos.ome.zarr            phase of the winding
                                                                  /{scroll}_grad_mag.ome.zarr       windings per voxel
"""
from __future__ import annotations

import re
from dataclasses import dataclass

import requests

BUCKET = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"


@dataclass
class Addresses:
    prediction: str
    voxel_um: float
    scan: str | None = None
    phase: str | None = None
    density: str | None = None


def _inside(folder: str) -> list[str]:
    """Names of the folders in a folder of the bucket."""
    r = requests.get(BUCKET, params={"list-type": 2, "delimiter": "/", "prefix": folder}, timeout=60)
    r.raise_for_status()
    return [name[len(folder) :] for name in re.findall(r"<CommonPrefixes><Prefix>([^<]*)/</Prefix>", r.text)]


def find(scroll: str, scan: str | None = None) -> Addresses:
    """Addresses of the maps of a scroll, for example "PHerc0800". scan: the number of the scan the surface was made on
    (such as 20250521135224); without it, the scroll must have only one scan with a phase map, or only one at all."""
    maps = f"{scroll}/representations/predictions/"
    surfaces = [a for a in _inside(maps + "surfaces/") if a.endswith("-surface-m7-L0-th0.2.zarr")]
    waves = _inside(maps + "lasagna/")
    known = sorted({a.split("-")[0] for a in surfaces})
    if scan is None:
        both = [a for a in known if any(b.startswith(a) for b in waves)] or known
        if len(both) != 1:
            raise ValueError(f"{scroll}: say which scan the surface belongs to, one of {', '.join(known) or 'none found'}")
        scan = both[0]
    surfaces = [a for a in surfaces if a.startswith(scan)]
    if not surfaces:
        raise ValueError(f"{scroll}: no surface prediction for scan {scan}, only for {', '.join(known) or 'none'}")
    volumes = [a for a in _inside(f"{scroll}/volumes/") if a.startswith(scan) and a.endswith("-masked.zarr")]
    size = re.search(r"-([\d.]+)um-", volumes[0]) if volumes else None
    if size is None:
        raise ValueError(f"{scroll}: no scan {scan}")
    out = Addresses(f"{BUCKET}{maps}surfaces/{surfaces[-1]}/0", float(size[1]), f"{BUCKET}{scroll}/volumes/{volumes[0]}/2")
    waves = [a for a in waves if a.startswith(scan)]
    if waves:
        folder = f"{maps}lasagna/{waves[-1]}/"
        for name in _inside(folder):
            if name.endswith("cos.ome.zarr"):
                out.phase = f"{BUCKET}{folder}{name}/2"
            elif name.endswith("grad_mag.ome.zarr"):
                out.density = f"{BUCKET}{folder}{name}/2"
    return out
