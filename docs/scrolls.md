# Which scrolls does it work on?

This is what `sheetstack` found in the [public data](https://scrollprize.org/data) on 26 December 2026: 44 scans of 38 scrolls. New scans and maps are found as soon as they are there, as long as the folders keep their names.

- `sheetstack` works on all of them. It needs a surface prediction (the public m7 model). Where a scan has none, the lasagna phase map stands in for it, and the table says so; [a third less is certain then, and just as right](tests.md#10-scroll-4-the-first-one-that-was-read-from-end-to-end). The scan and the phase and density maps are used where they exist, and help: without them fewer places can be called certain.
- `sheetstack-start` works where the density and direction maps exist. That is the case for 23 scrolls, among them all 13 of the [2027 Grand Prize](https://scrollprize.org/prizes). Where there is no public middle line it finds the middle of the scroll by itself.
- Where a scroll has several scans, name one with `--scan`.
- *Windings:* so many `sheetstack-spiral` counts from the middle to the outermost winding of which a quarter is still there. The maps say how many there are, and the turns counted on the sheets correct them, the better the more sheets there are. On Scroll 1 it counts 129, where the organisers count 130.
- *Wind outwards:* which way, written as the spiral fit wants it: `CW` if the distance from the middle grows with atan2(y, x). The answer comes from the public catalogue or, where that leaves it open, from [the sheets](tests.md#which-way-does-a-scroll-wind-outwards); those have a star. Where it says `ACW` the sheets of `sheetstack` stand upright, where it says `CW` on their head ([why](../README.md#what-comes-out)); pages are the right way up wherever the way is known.

| scroll | scan | voxels of the scan | of the prediction | public middle line | `sheetstack-start` | windings | wind outwards |
|---|---|---|---|---|---|---|---|
| `PHerc0009B` | 20260319104112 | 2.401 µm | 9.604 µm |  |  |  |  |
| `PHerc0125` | 20250821151825 | 9.362 µm | 9.362 µm | yes | works | 100 | open |
| `PHerc0139` | 20250728140407 | 9.362 µm | 9.362 µm |  |  |  |  |
| `PHerc0139` | `--scan 20260102150214` | 2.399 µm | 9.596 µm, phase map | yes | works | 94 | ACW |
| `PHerc0191` | 20250821151635 | 9.362 µm | 9.362 µm |  | works | 98 | CW |
| `PHerc0211` | 20250821151803 | 9.362 µm | 9.362 µm | yes | works | 86 | ACW |
| `PHerc0257` | 20250821151750 | 9.362 µm | 9.362 µm |  | works | 90 | CW |
| `PHerc0268` | 20251110183117 | 8.64 µm | 8.64 µm |  | works | 135 | CW |
| `PHerc0332` | 20251211183505 | 2.399 µm | 9.596 µm | yes | works | 57 | ACW \* |
| `PHerc0343` | 20250521140437 | 8.64 µm | 8.64 µm |  | works | 99 | CW |
| `PHerc0358` | 20250821151737 | 9.362 µm | 9.362 µm | yes | works | 107 | ACW |
| `PHerc0800` | 20250521135224 | 8.64 µm | 8.64 µm | yes | works | 116 | CW |
| `PHerc0813` | 20250821151723 | 9.362 µm | 9.362 µm | yes | works | 91 | CW |
| `PHerc0814` | `--scan 20250804134230` | 9.362 µm | 9.362 µm |  |  |  |  |
| `PHerc0814` | `--scan 20260309142202` | 2.399 µm | 9.596 µm |  | works | 71 | ACW |
| `PHerc0826` | 20250821151701 | 9.362 µm | 9.362 µm | yes | works | 61 | ACW |
| `PHerc0841` | `--scan 20250821151531` | 9.366 µm | 9.366 µm |  |  |  |  |
| `PHerc0841` | `--scan 20260319124803` | 2.403 µm | 9.612 µm |  |  |  |  |
| `PHerc1203` | `--scan 20250820131727` | 9.362 µm | 9.362 µm | yes | works | 91 | CW \* |
| `PHerc1203` | `--scan 20260319130212` | 2.403 µm | 9.612 µm |  |  |  |  |
| `PHerc1218` | 20250521120456 | 8.64 µm | 8.64 µm |  | works | 75 | CW |
| `PHerc1299` | 20260309130042 | 2.399 µm | 9.596 µm |  | works | 47 | ACW |
| `PHerc1447` | 20250521151220 | 8.64 µm | 8.64 µm |  | works | 91 | ACW |
| `PHerc1451` | 20260319101107 | 2.399 µm | 9.596 µm | yes | works | 74 | CW \* |
| `PHerc1545` | 20250821151648 | 9.362 µm | 9.362 µm |  | works | 84 | ACW |
| `PHerc1667` | 20251217075048 | 2.399 µm | 9.596 µm, phase map |  | works | 35 | ACW |
| `PHerc0175A` | 20250521115057 | 8.64 µm | 8.64 µm |  |  |  |  |
| `PHerc0175B` | 20250521125822 | 8.64 µm | 8.64 µm |  |  |  |  |
| `PHerc0306B` | 20250521133212 | 8.64 µm | 8.64 µm |  |  |  |  |
| `PHerc0343P` | 20260304131111 | 2.215 µm | 8.86 µm |  |  |  |  |
| `PHerc0483A` | 20250521140913 | 8.64 µm | 8.64 µm |  |  |  |  |
| `PHerc0483B` | 20251124083638 | 8.64 µm | 8.64 µm |  |  |  |  |
| `PHerc0490A` | 20250521151210 | 8.64 µm | 8.64 µm |  |  |  |  |
| `PHerc0490B` | 20250521151215 | 8.64 µm | 8.64 µm |  |  |  |  |
| `PHerc0846A` | `--scan 20250728152254` | 9.362 µm | 9.362 µm |  |  |  |  |
| `PHerc0846A` | `--scan 20260319102732` | 2.403 µm | 9.612 µm |  |  |  |  |
| `PHerc0846B` | 20250804142305 | 9.362 µm | 9.362 µm |  |  |  |  |
| `PHercMAN5` | 20260311104824 | 2.399 µm | 9.596 µm |  |  |  |  |
| `PHercMANB` | 20260323091048 | 2.399 µm | 9.596 µm | yes | works | 45 | CW |
| `PHerc0500P2` | `--scan 20250526151718` | 2.215 µm | 8.86 µm |  |  |  |  |
| `PHerc0500P2` | `--scan 20250820143440` | 9.362 µm | 9.362 µm |  |  |  |  |
| `PHercMANBp` | 20251216152116 | 2.399 µm | 9.596 µm |  |  |  |  |
| `PHercParis3` | 20260427095331 | 2.4 µm | 9.6 µm, phase map |  | works | 156 | ACW |
| `PHercParis4` | 20260411134726 | 2.4 µm | 9.6 µm | yes | works | 129 | CW |

Surfaces are drawn on the voxels of the scan. If yours lie on the coarser grid of the prediction, say so with `--surface-voxel-um`, for example `--surface-voxel-um 9.596`.

Checked against the work of others so far: PHerc. 125, 139, 191, 211, 257, 268, 332, 343, 358, 800, 813, 826, 1203, 1218, 1299, 1447, 1545, 1667, MANB and Paris 4 ([how, and how well](tests.md)). For the public scans of PHerc. 814 and 1451 we know of nothing to check against; `sheetstack` was run on them too, and [their pages](https://github.com/brilliantnodes/sheetstack/tree/pages) look like the others.
