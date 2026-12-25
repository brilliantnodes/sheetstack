# sheetstack

**Clean, separate papyrus sheets around any rough surface of a Herculaneum scroll scan.**

Automatic surfaces of the closed scrolls wander: within a centimetre or two they slip from one turn of the papyrus to the next. The usual repair, moving every point to the nearest sheet of a surface prediction, often makes the slip permanent, because the nearest sheet is not always the right one. `sheetstack` looks at the whole pile of sheets around the surface instead. It returns five neighbouring sheets that stay on their own turn, lays them flat, and says for every place how sure it is.

## Use it

```bash
pip install git+https://github.com/brilliantnodes/sheetstack

git clone https://github.com/pscamillo/vesuvius-eligible-meshes     # 618 rough surfaces, for example
sheetstack vesuvius-eligible-meshes/meshes/PHerc0800/z9872_w040 out --scroll PHerc0800
```

Several surfaces can be given at once. With your own maps instead of the public ones:

```bash
sheetstack my_surface out --prediction prediction.zarr/0 --voxel-um 9.362 --volume scan.zarr/2 --phase cos.zarr/2 --density grad_mag.zarr/2
```

Every map is one level of a Zarr v2 array of bytes, on disk or at an http(s) or s3 address. Only `--prediction` is needed. It may come from any model, as long as it is 0 between the sheets and 255 on them. The other maps may be coarser by a power of two. `sheetstack --help` lists the rest.

From Python:

```python
from sheetstack.opendata import find
from sheetstack.pipeline import Maps, run

result, report = run("z9872_w040", Maps.open(find("PHerc0800")), "out")
result.sheet(2)      # points z, y, x of the middle sheet, one every 4 voxels
result.chance[2]     # the chance that a cell of 4 x 4 points is on the right sheet
result.parts[2]      # the parts that are certain, 1 = the largest
```

## What comes out

One tifxyz folder per sheet: `NAME_m2`, `NAME_m1`, `NAME_0`, `NAME_p1`, `NAME_p2`. `0` is the sheet nearest to the rough surface as a whole, `p` counts along its normals (for the public rough surfaces: towards the inside of the scroll), `m` against them. All five share one even grid, so the same row and column is the same place one sheet further.

| file | |
|---|---|
| `x.tif` `y.tif` `z.tif` | the whole sheet, carried on through places where nothing can be seen |
| `mask.tif` | **the certain parts**: the chance of being right is 94 % or more (`--level`), not torn, not folded, connected. Programs that honour `mask.tif`, such as VC3D, show only these |
| `parts.tif` | the same, with a number for every connected part |
| `chance.tif` | the chance of being right, 0 to 255 |
| `flat.jpg` | the papyrus seen flat, for a quick look; what is not certain is darker |

`NAME.json` lists the areas, the maps that were used and the time.

To read ink, use the certain parts. The rest of a sheet is a good guess that keeps its neighbours in order, no more.

## How it works

1. **Straighten.** Along the normals of the rough surface, the prediction shows many sheets, close together and roughly parallel. Which of them the surface is on may be hopeless to say, but how the whole pile rises and falls can be measured well. The slopes are put together into one height field, and the surface is moved until the pile lies flat.
2. **Follow.** A column of the pile (prediction, scan, phase map) looks like the columns next to it, only shifted. Sheets differ in thickness, brightness and spacing, so the shift at which two columns look most alike tells how a sheet goes on, even where the prediction has a hole there. All these steps are solved for together; steps that contradict the rest lose their weight.
3. **Lay flat.** Every time the surface has been bent it is laid flat with as little stretching as possible and gets a new, even grid. Letters keep their shape, also in sharp bends.
4. **Count.** The next sheet is looked for about one sheet further, where prediction and phase map show one. Two signs tell one sheet from two: the distance (107 µm, the same within 6 % in the four papyri it was measured on) and the winding density summed along the way. The new sheet is then followed like the first.
5. **Doubt.** How well the maps show a sheet around a place, and how well it keeps to the measured steps, give the chance that it is right there. A sheet that shows no fibres is not papyrus: around a scroll, the maps take the wall of its container for one.

## Tests

```bash
pip install -e .[test] && pytest
```

## Credits

- Scans, surface predictions and lasagna maps: [Vesuvius Challenge](https://scrollprize.org) and EduceLab, read from the public bucket, CC BY-NC 4.0. None of them are in this repository.
- Rough surfaces: [vesuvius-eligible-meshes](https://github.com/pscamillo/vesuvius-eligible-meshes), MIT.
- References for the tests: [KOLLEMA](https://github.com/AndreasHad04/kollema) by Andreas Hadjinicolaou and [ATLAS-15k](https://huggingface.co/datasets/Qualzz20/ATLAS-15k) by Qual, both MIT.
- The step this is compared with was described in [pherc343-first-letters](https://github.com/Nieuwlaar/pherc343-first-letters) by Erwin Nieuwlaar, MIT.
- The solver in `cheapest.py` passes messages the way Kolmogorov described (TRW-S, IEEE PAMI 28, 2006); laying flat follows Liu et al. (as rigid as possible, SGP 2008).

The code is under the Apache License 2.0. Built by Brilliant Nodes for the Vesuvius Challenge.
