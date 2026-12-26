"""python -m sheetstack SURFACE OUT --scroll PHerc0800: clean sheets around a rough surface."""
from __future__ import annotations

import argparse
import os
import sys

from .check import LEVEL


def whole_number(finer: float) -> int:
    if round(finer) < 1 or abs(finer / round(finer) - 1) > 0.02:
        raise ValueError(f"one voxel of the prediction must be as long as a whole number of voxels of the surface, not {finer:.3g}")
    return round(finer)


def main():
    p = argparse.ArgumentParser(prog="sheetstack", description="Clean, separate papyrus sheets around a rough surface of a scroll scan.")
    p.add_argument("surface", nargs="+", help="tifxyz folder of the rough surface, or several of them")
    p.add_argument("out", help="folder for the sheets")
    public = p.add_argument_group("maps from the public data of the Vesuvius Challenge")
    public.add_argument("--scroll", help="for example PHerc0800: the maps are looked up")
    public.add_argument("--scan", help="number of the scan the surface was made on, if the scroll has several")
    own = p.add_argument_group("or your own: one level of a Zarr v2 array each, local path, http(s) or s3 address")
    own.add_argument("--prediction", help="where sheets are, 0 or 255")
    own.add_argument("--voxel-um", type=float, help="voxel size of the prediction in micrometres")
    own.add_argument("--volume", help="the scan itself; a copy 4 times coarser is enough")
    own.add_argument("--phase", help="phase of the winding (lasagna cos)")
    own.add_argument("--density", help="windings per voxel, times 1000 (lasagna grad_mag)")
    p.add_argument("--surface-voxel-um", type=float, help="voxel size of the grid the surface is drawn on (default: that of the public scan, or of your own prediction)")
    p.add_argument("--sheets", type=int, default=5, help="how many neighbouring sheets (default 5)")
    p.add_argument("--level", type=float, default=LEVEL, help=f"least chance of being right for what is called certain (default {LEVEL})")
    p.add_argument("--every", type=float, help="voxels between the points of the sheets (default: as many as the surface has)")
    p.add_argument("--threads", type=int, help="processor cores to use (default all)")
    p.add_argument("--new", action="store_true", help="leave out surfaces that have their sheets in OUT already, so that a run that was stopped goes on")
    a = p.parse_args()
    if bool(a.scroll) == bool(a.prediction):
        p.error("give either --scroll or --prediction")
    if a.prediction and not a.voxel_um:
        p.error("--prediction needs --voxel-um")
    if a.threads:
        import numba

        numba.set_num_threads(min(a.threads, os.cpu_count() or 1))
    from .opendata import Addresses, find
    from .pipeline import Maps, run

    try:
        maps = Maps.open(find(a.scroll, a.scan) if a.scroll else Addresses(a.prediction, a.voxel_um, a.volume, a.phase, a.density))
        if a.surface_voxel_um:
            maps.finer = whole_number(maps.voxel_um / a.surface_voxel_um)
    except (ValueError, OSError) as e:
        p.error(str(e))
    failed = 0
    for surface in a.surface:
        if a.new and os.path.exists(os.path.join(a.out, os.path.basename(os.path.normpath(surface)) + ".json")):
            continue
        try:
            run(surface, maps, a.out, a.sheets, a.every, a.level)
        except (ValueError, OSError) as e:  # one bad surface does not stop the others
            print(f"{surface}: {e}", file=sys.stderr)
            failed += 1
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
