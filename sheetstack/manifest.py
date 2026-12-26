"""What the spiral fit has to be told about a scroll as a whole, written for any scroll with public maps.

    umbilicus.json   the middle line, in voxels of the full scan. VC3D imports it as well
    outer_shell      the outermost winding, as a tifxyz surface: the last one of which a quarter is still there. Where one or
                     two windings are gone it is carried on, where more are gone its mask says so
    inputs.json      the input manifest: the size of the scan, the number of windings, which way they wind, where the rest is
    lasagna          the description of the public direction and density maps
    fit.sh           the commands of a first fit, from fetching the maps to the fit itself
"""
from __future__ import annotations

import json
import os
import re
import uuid
from dataclasses import replace

import numpy as np

from .counting import sheets_per_voxel
from .opendata import BUCKET, Addresses, coarsest, facts, inside, read
from .outline import Outline, outline, scanned
from .start import EVERY, number_scroll
from .surface import write_tifxyz
from .volume import Volume

FIT = """#!/bin/sh
# A first spiral fit of {scroll}, written by sheetstack-spiral.
#
#     VILLA=~/villa sh fit.sh {low} {high}
#
# The two numbers are the heights at which it begins and ends, in voxels of {um:g} micrometres; without them it takes the
# whole scroll, as here. Try a part first. VILLA is a clone of https://github.com/ScrollPrize/villa, with the Python
# environment of its folder spiral-fitting active. vc_object_ingest, built from its folder vc_object_store, puts patches,
# windings and shell into an object store; aws fetches the public direction and density maps.
set -e
cd "$(dirname "$0")"
for map in nx ny grad_mag; do
    aws s3 sync --no-sign-request "{source}_$map.ome.zarr/{level}" "lasagna/{maps}_$map.ome.zarr/{level}"
done
if [ ! -e scroll.vcobj ]; then  # delete it when there are more patches than before
    ingest() {{ vc_object_ingest --db scroll.vcobj --author "${{USER:-me}}" --derive-uuids {space} --volume-uuid {scan} --scale-factor {scale:g} "$@"; }}
    ingest --surface patches --point-collections relative_windings.json
    ingest --surface outer_shell --tag spiral-outer-shell
fi
export FIT_SPIRAL_OUT_DIR="${{FIT_SPIRAL_OUT_DIR:-fits}}"
export FIT_SPIRAL_CONFIG_OVERRIDES='{{"z_begin": '${{1:-{low}}}', "z_end": '${{2:-{high}}}', {settings}}}'
python "$VILLA/spiral-fitting/fit_spiral.py" --inputs inputs.json --object-store scroll.vcobj
"""


def counted(density: Volume, voxel_um: float) -> float:
    """How many windings there really are for every one that the density map shows, on average over some hundred blocks from
    all over the scroll. It shows too many where the sheets lie close together (see counting.py)."""
    blocks = list(np.ndindex(*(-(-density.shape // density.chunk))))
    seen = density.pool.map(density._chunk, blocks[:: len(blocks) // 400 + 1])
    often = sum(np.bincount(block.ravel(), minlength=256) for block in seen if block is not None)
    shown = np.arange(256) / 1000
    return float((often * sheets_per_voxel(shown, voxel_um)).sum() / (often * shown).sum())


def coarse_copy(levels: list[int], cell: float) -> int:
    """The coarsest copy of a scan of which whole voxels make up a cell. cell: voxels of the full scan along it."""
    return max(n for n in levels if cell % 2**n == 0)


def settings(whole: Outline, finer: int, share: float) -> dict:
    """Where a first fit has to differ from the defaults, which were made for Scroll 1. share: see `counted`."""
    return {
        "fit_volume_level": finer.bit_length() - 1,  # it works on the voxels of the surface prediction
        "dense_spacing_mode": "grad_mag",  # the winding model needs a fit to begin with
        "dense_grad_mag_factor": round(0.25 * share, 3),  # 0.25 takes the density map at its word
        "model_flow_bounds_radius": 100 * int(np.ceil(whole.reach / 100) + 1),
        "model_initial_dr_per_winding": round(whole.pitch, 1),
        "output_first_winding": 1,
    }


def outward(known: dict, seen: str | None) -> tuple[dict, str | None]:
    """The two facts of the catalogue that say which way a scroll winds outwards, if they are settled, and the way itself.
    seen: what the stacks say."""
    flags = {k: known[k] for k in ("z_direction_is_top_to_bottom", "left_handed_coordinates") if known.get(k) is not None}
    if len(flags) < 2:
        return flags, seen
    sense = "CW" if len(set(flags.values())) == 1 else "ACW"
    if seen and seen != sense:
        print(f"the public catalogue says {sense}, and so does inputs.json: see who is right before you fit")
    return flags, sense


def write(out: str, maps: Addresses, sense: str | None) -> Outline | None:
    """maps: the maps of the stacks; sense: which way the scroll winds outwards by the stacks, "CW", "ACW" or None."""
    public = re.fullmatch(re.escape(BUCKET) + r"((\w+)/volumes/(\d+)[^/]*)/\d+", maps.scan or "")
    if not public or not (maps.density or "").startswith(BUCKET):
        print("no middle line, outer shell and input manifest: they need the public maps of a scroll")
        return None
    folder, scroll, scan = public.groups()
    known = facts(scroll, scan)
    maps = replace(maps, finer=round(maps.voxel_um / known["pixel_size_um"]))  # that of the stacks is about the grid of their surfaces
    print(f"numbering all windings of {scroll}, which takes a few minutes", flush=True)
    windings = number_scroll(scroll, maps)
    levels = [int(name) for name in inside(folder + "/") if name.isdigit()]
    level = coarse_copy(levels, windings.cell * maps.finer)
    whole = outline(windings, scanned(Volume(f"{BUCKET}{folder}/{level}"), 2**level / maps.finer, windings))
    write_tifxyz(os.path.join(out, "outer_shell"), whole.shell, whole.there, (EVERY, EVERY), maps.voxel_um, turn=whole.count)

    def save(name: str, content: dict):
        with open(os.path.join(out, name), "w") as f:
            json.dump(content, f, indent=1)

    depth, height, width = known["shape"]
    save("umbilicus.json", {
        "control_points": [dict(zip("zyx", q)) for q in np.round((whole.middle + 0.5) * maps.finer - 0.5, 1).tolist()],
        "metadata": {"annotator": "sheetstack", "volume": os.path.basename(folder), "volume_width": width, "volume_height": height, "volume_slices": depth, "voxelsize_um": known["pixel_size_um"]},
    })
    source = maps.density.rsplit("/", 2)[0]
    name = next(name for name in inside(source[len(BUCKET) :] + "/") if name.endswith(".lasagna.json"))
    lasagna = json.loads(read(f"{source}/{name}"))
    os.makedirs(os.path.join(out, "lasagna"), exist_ok=True)
    save(f"lasagna/{name}", lasagna)
    flags, sense = outward(known, sense)
    save("inputs.json", {
        "schema_version": 1,
        "volume_uuid": scan,
        "scroll": {
            "name": scroll, "voxel_size_um": known["pixel_size_um"], "base_shape_zyx": known["shape"], "num_windings": whole.count,
            **flags, **({"spiral_outward_sense": sense} if sense else {}),
        },
        "umbilicus": {"path": "umbilicus.json"},
        "lasagna": {"manifest": f"lasagna/{name}", "original_url": f"{source}/{name}"},
    })
    of_maps, at = re.fullmatch(r"(.*)_nx\.ome\.zarr/(\d+)", lasagna["groups"]["nx"]["zarr"]).groups()
    with open(os.path.join(out, "fit.sh"), "w") as f:
        f.write(FIT.format(
            scroll=scroll, low=round(whole.middle[0, 0]), high=round(whole.middle[-1, 0]), um=maps.voxel_um, maps=of_maps, level=at,
            source=re.sub(r"https://([^.]+)\.[^/]+", r"s3://\1", source) + "/" + of_maps, space=uuid.uuid5(uuid.NAMESPACE_URL, f"{BUCKET}{folder}"), scan=scan, scale=1 / maps.finer,
            settings=json.dumps(settings(whole, maps.finer, counted(Volume(coarsest(maps)[0]), maps.voxel_um)))[1:-1]))
    print(f"{scroll} as a whole: {whole.count} windings, the middle line and the outermost winding; " + (
        "fit.sh begins a fit" if sense else 'inputs.json still lacks "spiral_outward_sense": see whether the scroll winds "CW" or "ACW"'))
    return whole
