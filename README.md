# Ready-made pages, and input for the spiral fit

What [sheetstack](https://github.com/brilliantnodes/sheetstack) 1.1.0 made of 23 closed scrolls with its normal settings, from the public maps, ready for VC3D, rendering, ink detection and the spiral fit. Nothing here was picked or repaired by hand. Every page comes with a mask of the parts that are certain; take only those for reading.

You do not have to download all of it. Pick a scroll, look at its picture, and take its zip.

| folder | what it holds |
|---|---|
| [`pages/`](pages) | the strip of papyrus of every scroll as far as it could be followed, cut into pages, each place with the number of its turn. One zip per scroll, or several for a large one, to be unpacked into the same folder, and a picture of a plane across the scroll with its pages drawn in |
| [`spiral/`](spiral) | all that a first [spiral fit](https://scrollprize.org/tutorial_spiral) of the scroll needs, one zip each: patches, relative windings, middle line, outermost winding, input manifest, and `fit.sh`, which runs it ([what is what](https://github.com/brilliantnodes/sheetstack#feed-the-spiral-fit)) |
| `pages.csv` | one line per page: its area, how much of it is certain, its strip and turns, where it lies, and in which file |

| scroll | rough surfaces: public | drawn by `sheetstack-start` | pages, cm² | of them certain | turns of the longest strip | patches for the fit | windings | download |
|---|---|---|---|---|---|---|---|---|
| PHerc. 125 | 144 | 8 | 926 | 441 | 18 | 2,217 | 100 | 58 MB |
| PHerc. 139 | – | 18 | 242 | 144 | 5 | 248 | 94 | 13 MB |
| PHerc. 191 | – | 13 | 21 | 7 | 6 | 79 | 98 | 3 MB |
| PHerc. 211 | 44 | 7 | 407 | 228 | 10 | 812 | 86 | 26 MB |
| PHerc. 257 | – | 11 | 13 | 5 | 9 | 58 | 90 | 2 MB |
| PHerc. 268 | – | 16 | – | – | – | 64 | 135 | 1 MB |
| **PHerc. 332** | – | 430 | 1,242 | 681 | 60 | 4,231 | 57 | 81 MB |
| PHerc. 343 | – | 14 | 57 | 31 | 11 | 120 | 99 | 5 MB |
| PHerc. 358 | – | 15 | 87 | 34 | 2 | 220 | 107 | 6 MB |
| PHerc. 800 | 19 | 439 | 2,039 | 1,173 | 75 | 5,567 | 116 | 144 MB |
| PHerc. 813 | 15 | 5 | 88 | 37 | 4 | 180 | 91 | 7 MB |
| PHerc. 814 | – | 8 | 20 | 8 | 5 | 46 | 71 | 2 MB |
| PHerc. 826 | – | 13 | 42 | 21 | 5 | 159 | 61 | 4 MB |
| PHerc. 1203 | – | 15 | 62 | 34 | 11 | 182 | 91 | 5 MB |
| PHerc. 1218 | – | 13 | 61 | 25 | 4 | 115 | 75 | 5 MB |
| PHerc. 1299 | – | 11 | 21 | 8 | 7 | 71 | 47 | 2 MB |
| PHerc. 1447 | – | 12 | 76 | 37 | 8 | 162 | 91 | 7 MB |
| PHerc. 1451 | – | 8 | 19 | 11 | 8 | 26 | 74 | 1 MB |
| PHerc. 1545 | – | 14 | 45 | 18 | 4 | 119 | 84 | 4 MB |
| **PHerc. 1667** | – | 293 | 746 | 499 | 38 | 2,798 | 35 | 54 MB |
| **PHerc. MANB** | – | 661 | 3,886 | 2,876 | 45 | 9,572 | 45 | 232 MB |
| PHerc. Paris 3 | – | 18 | 143 | 70 | 10 | 277 | 156 | 11 MB |
| PHerc. Paris 4 | – | 327 | 2,767 | 1,733 | 94 | 4,724 | 129 | 146 MB |
| **all** | 222 | 2369 | 13,009 | 8,121 |  | 32,047 |  | 822 MB |

**Whole scrolls and whole bands.** In PHerc. 332, 1667 and MANB rough surfaces were drawn on every third turn at all heights. The same was done in a band of PHerc. Paris 4 (Scroll 1), 4.8 cm tall, and in one of PHerc. 800, 3.3 cm tall. Their strips go round the scroll dozens of times: [how often they are right](https://github.com/brilliantnodes/sheetstack/blob/main/docs/tests.md#8-the-turns-of-the-strip). In the other scrolls only some turns were done at some heights, so their strips have wide gaps, and there are many short ones. A strip has a count of turns of its own that begins at its inner end. In PHerc. 1667 hardly anything is certain on the few outermost turns, so the table counts only the 38 turns that hold certain papyrus. PHerc. 268 has no page: it was crushed along its axis, and nowhere does 1 cm² of certain papyrus hang together there.

**Where the rough surfaces come from.** The public ones are those of [vesuvius-eligible-meshes](https://github.com/pscamillo/vesuvius-eligible-meshes). All others were drawn by `sheetstack-start` from the public maps alone.

**Coordinates.** Pages: voxels of the public scan, x y z, as in VC3D. Only those of PHerc. 1299 and Paris 4 are drawn on the copy of the scan with voxels of 9.6 micrometres (level 2): that is `--surface-voxel-um 9.6` for the tools here and `--scale-segmentation 4` for `vc_render_tifxyz` on the full scan. The input for the spiral fit always counts in voxels of the surface prediction, 8.6 to 9.6 micrometres.

**Which way does it wind?** The spiral fit has to know, and `inputs.json` tells it, from the public catalogue or from the sheets themselves. Only for PHerc. 125 the answer is still open: look at the scan and write `CW` or `ACW` into its `inputs.json` (`spiral_outward_sense`) before the fit.

**Which way up?** Pages are ready to be read: not mirrored, and with the top of the scroll above. For that one has to know [which way the scroll winds](https://github.com/brilliantnodes/sheetstack/blob/main/docs/scrolls.md), and for PHerc. 125 neither the catalogue nor the sheets tell it. Its pages were made as if it winds outwards `ACW`, which is a guess. If it is wrong, they stand on their head, and what lies on the two sides of a gap may be in the wrong order; `sheetstack-join --outwards CW` sets that right. For ink detection, render with `vc_render_tifxyz --flip-normals`: then the layers rise towards the middle of the scroll, as in the published renders.

**What is in the folder of a page:** `x.tif` `y.tif` `z.tif` `meta.json` (tifxyz), `mask.tif` (the certain parts), `chance.tif` (the chance of being right, 0 to 255), `winding.tif` (the turn, with the way around the scroll as its fraction), `source.tif` (which piece a place was taken from) and `flat.jpg` (the papyrus seen flat; what is not certain is darker).

**How good are they?** [docs/tests.md](https://github.com/brilliantnodes/sheetstack/blob/main/docs/tests.md) says how they were checked, and what the limits are.

**Licence.** The scans and maps are from the Vesuvius Challenge and EduceLab, CC BY-NC 4.0, and so is everything made from them here. Please name them and `sheetstack` if you use it.
