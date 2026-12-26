# How sheetstack was tested

Nobody knows the true course of every sheet in a closed scroll. So the sheets were checked in nine ways that fail for different reasons.

1. [Scroll 1](#1-scroll-1-papyrus-checked-by-hand): a long piece of papyrus that people checked, and next to it the inputs the organisers have made for their own unrolling so far.
2. [Traced turns](#2-traced-turns-pherc-139) of PHerc. 139, a scroll that has been unrolled over long stretches.
3. [Ink](#3-ink-pherc-139) that has to appear in the same places again.
4. [Numbered sheets](#4-numbered-sheets-kollema): another team's numbers for the sheets, around 208 surfaces that were never looked at during the development.
5. [Thirteen more scrolls](#5-thirteen-more-scrolls-from-the-public-maps-alone): the same numbers, starting from the public maps alone.
6. [Small clean surfaces](#6-small-clean-surfaces-atlas-15k) of a third team.
7. [Two runs](#7-two-runs-that-know-nothing-of-each-other) that know nothing of each other and have to find the same sheets.
8. [The turns of the strip](#8-the-turns-of-the-strip): the pages of a scroll follow one strip of papyrus round it again and again, and it has to be one sheet further every time.
9. [A made-up scroll](#9-a-made-up-scroll) in which everything is known.

And for the eye: [one place of every scroll](#one-place-of-every-scroll), across the sheets and flat, chosen by a rule and not by us.

Three surfaces are compared:

- **rough**: the surface one starts from. Most of them are public, from [vesuvius-eligible-meshes](https://github.com/pscamillo/vesuvius-eligible-meshes); where there are none, `sheetstack-start` made them;
- **nearest sheet**: the usual step. Every point moves along its normal to the nearest sheet of the public m7 prediction, outliers are dropped, the moves are smoothed, all of it twice. This is our own code, [compare/nearest.py](../compare/nearest.py), written from the description in the PHerc. 343 recipe. It is not that script, and with other settings it may do a little better or worse;
- **sheetstack** with its default settings, once everywhere and once in the parts it calls certain (`mask.tif`).

The commands below run inside a copy of this repository. Fetch it without the branch of ready-made pages, which is large:

```bash
git clone --single-branch https://github.com/brilliantnodes/sheetstack && cd sheetstack && pip install -e .
```

## What was used for the development

The method was developed on 28 of the 618 public surfaces, on the numbered sheets around them, and on the places of PHerc. 139 below:

- PHerc. 125: `z10544_w055`, `z10544_w075`, `z6944_w060`, `z8144_w045`, `z9344_w085`, `z9936_w075`
- PHerc. 211: `z4320_w040`, `z4912_w040`, `z6112_w060`, `z7312_w040`, `z7920_w060`, `z9120_w040`, `z9712_w040`
- PHerc. 800: `z10464_w080`, `z10464_w100`, `z11072_w040`, `z11072_w060`, `z12272_w100`, `z9264_w040`, `z9872_w040`
- PHerc. 813: `z5888_w040`, `z5888_w060`, `z6496_w040`, `z6496_w060`, `z7104_w040`, `z8288_w060`, `z8288_w080`
- PHerc. 826: `z6528_w060`
- PHerc. 139: seven places on turns 27, 33, 37, 39, 50, 55 and 58

The rule for the chance of being right was learned on 25 of them. *Unseen* means the other 208 surfaces that have numbered sheets nearby. They were run once, with the version we took for the last one, and only then compared with the numbers. (Earlier versions had been run on some of them. Of those runs we looked only at what shows without any reference: how large the sheets are, which led to a more careful way to lay them flat, and how often two runs agree.)

Later the pictures at the end of this page showed a stack that lay beside the rough surface it came from. That surface leaps by many sheets, and the stack had ended up half way between its parts. Since then such a stack goes on to where most of its rough surface is. 23 of the 208 stacks were moved by this, and nothing changed in the others. The tables hold the stacks of the released version. In the first run, 93.7 % of the pairs 1 mm apart were right everywhere and 99.6 % in the certain parts; now it is 93.7 and 99.7 %.

[results](results) holds the numbers behind sections 4 to 6, one line per surface: how many pairs were counted and how many of them were right. Those of the first run are in `results/first_run`.

## 1. Scroll 1: papyrus checked by hand

The organisers published what they unroll Scroll 1 (PHerc. Paris 4) with. Part of it is a surface of 454 cm² in one piece, checked by people, that goes round the upper part of the scroll 48 times. It tells which turn a place is on, over many centimetres. [compare/scroll1.py](../compare/scroll1.py) asks the same questions of our sheets and of the two inputs the organisers have made by computer for their fit: the traces of their fibre tracer, and the sheets that their winding inference numbered along rays.

`sheetstack` started from 28 surfaces that `sheetstack-start` made from the public maps: every tenth turn from 15 to 75 at four heights. The settings of `sheetstack` were tried on six surfaces in the lower part of the scroll, on another checked piece. The upper part was run twice. The first time was with the version we took for the last one; it had 94.2 % right at 1 cm everywhere and 99.6 % in the certain parts. Then every sheet got its second look, which was worked out on other scrolls, and the numbering of the windings was improved. That was done on this very surface, among others: it showed that the numbers drifted by 14 turns over 3 cm of height; now they drift by 5 over 4.3 cm. So for the line `rough` this is no unseen test, for the others it nearly is: nothing in `sheetstack` itself was chosen here. (One surface of the upper part, turn 20, was looked at before the first run; it is not among these.)

A place counts if it lies right above the checked surface, at most 0.04 mm away from it. Its next turn is 0.2 mm away on average.

Two places of one surface, some way apart. Are they on the same turn? In brackets: how many pairs of places.

| | 2 mm | 5 mm | 1 cm | 2 cm | 3 cm | two neighbouring sheets: one turn apart? |
|---|---|---|---|---|---|---|
| rough | 63.4 % (16,095) | 47.0 % (10,599) | 36.5 % (7,287) | 28.0 % (5,460) | 13.9 % (3,765) | – |
| nearest sheet | 65.2 % (58,610) | 49.1 % (40,327) | 39.7 % (26,742) | 22.3 % (19,227) | 16.5 % (12,204) | – |
| **sheetstack, everywhere** | 97.3 % (453,089) | 95.1 % (304,549) | 93.2 % (184,754) | 90.1 % (120,145) | 88.2 % (70,535) | 98.5 % (200,987) |
| **sheetstack, two places in one certain part** | 99.5 % (323,743) | 99.3 % (201,418) | 99.6 % (111,239) | 99.1 % (60,542) | 98.7 % (28,010) | 99.6 % (151,359) |
| **patches of `sheetstack-spiral`** | 99.6 % (314,147) | 99.4 % (192,397) | 99.7 % (103,292) | 99.3 % (52,325) | 98.7 % (21,786) | – |
| the organisers' fibre traces | 91.1 % (70,890) | 91.5 % (53,590) | 91.5 % (39,107) | 92.2 % (23,064) | 92.9 % (15,572) | – |

How far can the numbers be trusted that `sheetstack-start` gives the windings? They count 94 % of the turns that people counted, and drift by 5 turns over the 4.3 cm of height of the checked papyrus. Apart from that they are off by half a turn at the median place, and by less than 1.3 turns at nine places in ten. That papyrus lies in the inner two thirds of the scroll. The organisers' winding inference covers all of it. Next to it, our numbers run up to 10 % too slowly between turns 20 and 60 and too fast beyond turn 70, by up to one half in the loose outermost windings. The two errors cancel: from the middle to the outermost winding we count 125, where the inference finds about 120.

The density map itself shows 1.36 windings for every one that the winding inference finds in the upper part of this scroll. It does so in [all scrolls](#how-many-windings-does-the-density-map-show). Read the way `sheetstack` reads it, 1.05 are left.

Two places above each other, with a note that says how many turns lie between them. Is the number right?

| | 1 turn apart | 2 | 3 | 4 | all of them |
|---|---|---|---|---|---|
| the organisers' notes made by hand | 100.0 % (148) | 100.0 % (134) | 100.0 % (124) | 100.0 % (115) | 100.0 % (521) |
| the organisers' winding inference | 98.7 % (35,356) | 96.7 % (30,129) | 95.6 % (26,071) | 94.6 % (22,482) | 96.7 % (114,038) |
| the same, only beside sheets that `sheetstack` calls certain | 99.0 % (7,466) | 96.4 % (4,766) | 93.7 % (2,811) | 90.4 % (1,453) | 96.6 % (16,496) |
| **notes of `sheetstack-spiral`** | 99.8 % (932) | 98.1 % (645) | 97.8 % (363) | 95.6 % (159) | 98.6 % (2,099) |

The notes made by hand are the organisers' own, 300 in all; that they fit the checked surface shows that the comparison itself works. The winding inference and our notes are meant for different uses. The inference covers the whole scroll, and the fit averages over millions of its numbers, so it can bear a wrong one. Ours are fewer, sit where the papyrus can be told apart, and can be taken at their word. Choosing the easy places does not explain the difference: beside the sheets that `sheetstack` is certain of, the inference is right no more often than elsewhere. Their model was trained on this scroll, among others, and started from a fit that already existed. The surface prediction that `sheetstack` reads was made by a model of the organisers too, and we do not know whether it has seen this scroll in its training.

What `sheetstack-spiral` says about the scroll as a whole can be compared with the organisers' input too. The middle line runs 0.35 mm from theirs at the median height, and less than 0.92 mm at nine heights of ten. The outermost winding lies 0.22 mm from theirs at the median place and less than 0.56 mm at nine places of ten, wherever both are there; one turn is 0.2 mm. The scroll winds the way they say. We count 125 windings, they 130. Most of that lies in the very middle: the innermost winding that people have numbered in this scroll is their tenth and our third, so they begin to count where we see no papyrus any more.

```bash
sheetstack-start rough/PHercParis4 --scroll PHercParis4 --surface-voxel-um 9.6 \
    --height 13200 14400 15600 16800 --turn 15 25 35 45 55 65 75
python compare/nearest.py PHercParis4 nearest/PHercParis4 rough/PHercParis4/* --surface-voxel-um 9.6
sheetstack rough/PHercParis4/* sheets/PHercParis4 --scroll PHercParis4 --surface-voxel-um 9.6
sheetstack-spiral sheets/PHercParis4 spiral/PHercParis4
python compare/scroll1.py scroll1 rough=rough/PHercParis4 nearest=nearest/PHercParis4 \
    sheets=sheets/PHercParis4 spiral=spiral/PHercParis4
```

## 2. Traced turns: PHerc. 139

Long stretches of PHerc. 139 have been traced and read, and the text has been published. There the turn of every point is known over many centimetres. We took seven places, on turns 27, 33, 37, 39, 50, 55 and 58, each 1.9 cm tall and 3.4 to 9.3 cm wide. The published surface was pushed off its turn, along its normals, by the error of a real rough surface (PHerc. 813, `z11296_w060`), measured, smoothed, and mirrored in a different way for every place: half of the points end up more than 0.16 mm away, that is a sheet and a half, and one in twenty more than 0.7 mm, six sheets. From there the usual step and `sheetstack` started. These places were looked at again and again during the development, so this is not an unseen test.

Two places of one sheet, some way apart. Are they on the same turn?

| how far apart | 2 mm | 5 mm | 1 cm | 2 cm | 3 cm |
|---|---|---|---|---|---|
| rough | 68 % | 53 % | 40 % | 46 % | 40 % |
| nearest sheet | 57 % | 42 % | 31 % | 35 % | 29 % |
| **sheetstack, everywhere** | 92 % | 88 % | 84 % | 80 % | 80 % |
| **sheetstack**, two places in one certain part | 97 % | 96 % | 95 % | 94 % | 95 % |

The certain parts cover 66 % of the area. Place by place, 1 cm apart:

| turn | 27 | 33 | 37 | 39 | 50 | 55 | 58 |
|---|---|---|---|---|---|---|---|
| rough | 48 % | 36 % | 21 % | 67 % | 33 % | 31 % | 42 % |
| nearest sheet | 40 % | 21 % | 22 % | 59 % | 29 % | 24 % | 37 % |
| **sheetstack, everywhere** | 91 % | 55 % | 83 % | 95 % | 92 % | 88 % | 77 % |
| **sheetstack**, one certain part | 97 % | 81 % | 95 % | 98 % | 97 % | 95 % | 92 % |

Only what lies on a traced turn (nearer than 4 voxels) can be judged: 60 % of the rough surface, 72 % of the nearest-sheet surface, 78 % of all our sheets and 85 % of the certain parts. At some spots two of the published turns run into each other, and beyond such a spot the count is off by one for every method alike. If every place nearer than 0.4 mm to such a spot is left out, and the most crushed papyrus goes with it, the four lines read 50, 40, 97 and 99 % at 1 cm.

## 3. Ink: PHerc. 139

The point of a clean sheet is to read it. On the same seven places one ink model, [Rectina m6](https://huggingface.co/evilaliv3/rectina) by Giovanni Pellerano, read three surfaces: the published one, the nearest-sheet surface and the middle sheet of `sheetstack`. How much of the ink on the published surface is found again within 0.11 mm, and how much of what is found is right? (The model has seen other parts of PHerc. 139 in its training. That helps all three alike.)

| turn | 27 | 33 | 37 | 39 | 50 | 55 | 58 | all |
|---|---|---|---|---|---|---|---|---|
| nearest sheet: found again | 55 % | 34 % | 26 % | 39 % | 45 % | 55 % | 37 % | 44 % |
| of what it shows, right | 79 % | 59 % | 32 % | 36 % | 68 % | 69 % | 47 % | 61 % |
| **sheetstack**: found again | 96 % | 76 % | 90 % | 92 % | 94 % | 93 % | 69 % | 87 % |
| of what it shows, right | 94 % | 70 % | 80 % | 78 % | 88 % | 79 % | 86 % | 82 % |
| **sheetstack, certain parts**: found again | 98 % | 80 % | 95 % | 94 % | 94 % | 95 % | 83 % | 92 % |
| of what it shows, right | 97 % | 72 % | 85 % | 80 % | 88 % | 81 % | 90 % | 86 % |

All seven places in full. Tinted: what `sheetstack` does not call certain. The broad black fields on turn 27 are not writing.

![Turn 27](pherc139/ink_turn27.jpg)
![Turn 33](pherc139/ink_turn33.jpg)
![Turn 37](pherc139/ink_turn37.jpg)
![Turn 39](pherc139/ink_turn39.jpg)
![Turn 50](pherc139/ink_turn50.jpg)
![Turn 55](pherc139/ink_turn55.jpg)
![Turn 58](pherc139/ink_turn58.jpg)

## 4. Numbered sheets: KOLLEMA

[KOLLEMA](https://github.com/AndreasHad04/kollema) (Andreas Hadjinicolaou, MIT) holds crops of 1.8 mm in which every sheet has a number, with a mark where the numbers can be trusted. The numbers come from the organisers' winding surface model v3. `sheetstack` does not use that model. Still, it is another model's view and not the truth: where v3 merges two sheets, a right answer counts as wrong. We use version 1.2, in which more of the doubtful places are marked. Its author went through 30 crops one by one and still found a jump in a trusted place in 6 of them.

- *along*: two points of one sheet, 1 mm apart along a row or a column. Do they have the same number?
- *next*: two neighbouring sheets of a stack at the same grid point. Are their numbers one apart?

| | PHerc. 125 | PHerc. 211 | PHerc. 800 | PHerc. 813 | all |
|---|---|---|---|---|---|
| surfaces | 138 | 37 | 25 | 8 | 208 |
| rough, along | 78.3 (78.3) | 81.9 (79.7) | 79.9 (80.3) | 56.6 (60.8) | 79.2 (78.5) |
| nearest sheet, along | 76.8 (76.9) | 82.3 (80.6) | 78.3 (77.7) | 60.3 (68.4) | 78.2 (77.6) |
| **sheetstack, everywhere**, along | 93.2 (92.5) | 94.8 (92.8) | 93.9 (94.0) | 92.5 (89.7) | 93.7 (92.7) |
| next | 91.6 (90.2) | 93.4 (92.9) | 93.7 (93.0) | 89.0 (85.8) | 92.4 (90.9) |
| **sheetstack, certain parts**, along | 99.6 (99.6) | 99.6 (99.6) | 99.7 (99.6) | 99.8 (99.6) | 99.7 (99.6) |
| next | 99.4 (99.0) | 97.9 (98.8) | 99.1 (98.7) | 99.8 (99.6) | 98.9 (99.0) |

First number: all pairs of points together. In brackets: the mean over the surfaces, each counting the same.

```bash
curl -LO https://github.com/AndreasHad04/kollema/releases/latest/download/labels_PHerc0800.zip
python compare/nearest.py PHerc0800 nearest/PHerc0800 vesuvius-eligible-meshes/meshes/PHerc0800/*
sheetstack vesuvius-eligible-meshes/meshes/PHerc0800/* sheets/PHerc0800 --scroll PHerc0800
python compare/numbered.py labels_PHerc0800.zip \
    rough=vesuvius-eligible-meshes/meshes/PHerc0800 nearest=nearest/PHerc0800 sheets/PHerc0800
```

**Are the chances honest?** A point is right here if it has the number most points of its sheet have in the crop, and is one apart from the sheet before it.

| chance given | points | of them right |
|---|---|---|
| 0 to 50 % | 1,049 | 60.5 % |
| 50 to 70 % | 5,514 | 68.0 % |
| 70 to 80 % | 13,457 | 73.5 % |
| 80 to 90 % | 51,131 | 82.5 % |
| 90 to 92 % | 21,181 | 91.3 % |
| 92 to 94 % | 34,469 | 94.6 % |
| 94 to 95 % | 36,347 | 97.1 % |
| 95 to 96 % | 40,177 | 98.1 % |
| 96 to 97 % | 92,169 | 98.9 % |
| 97 to 100 % | 4,592 | 98.8 % |

## 5. Thirteen more scrolls, from the public maps alone

The same comparison in every other scroll for which there are both density maps and numbered sheets on the same scan. The collection used above has no rough surfaces of them, or none near a numbered crop, so `sheetstack-start` made some: at the 800 voxels of height that hold most of KOLLEMA's trusted papyrus in that scroll, turn 10 and every fifteenth from there on. For PHerc. 332, 358, 826, 1203 and MANB the public data hold a middle line, in the other eight the tool found the middle itself. For six of these eight, Alexey Drobkov has drawn the middle by hand ([herculaneum-umbilici](https://github.com/AlexeyDrobkovStrikesBack/herculaneum-umbilici), MIT). The tool has not seen his lines. In PHerc. 191, 257, 1218, 1447 and 1545 the surface on turn 10 goes around his line exactly once at every height. In PHerc. 268 it does not: his line lies 4.4 mm from the middle of our turn. That scroll was crushed along its axis, and many of its sheets lie nearly flat in the plane across it. The numbers of its windings also fit the maps worst of all (0.89; the others reach 0.93 to 0.98), so the tool can tell that something is wrong, but not put it right.

PHerc. 257, 268, 1218, 1299 and 1447 were new to `sheetstack` in every way. The others had their part in the development, though not with these surfaces. The rule for counting was measured on the maps of PHerc. 191, 343, 1203 and 1545. The numbering of the windings was worked out on PHerc. 191, 332, 343, 1203 and MANB, where the same numbered crops told how far the numbers slip, and tried on the maps of PHerc. 358 and 826. Four other surfaces of PHerc. MANB helped to choose a setting, so did one of PHerc. 826, and an earlier version had been run on surfaces of PHerc. 332, 358, 826, 1203 and MANB. In the five new ones 92.7 % of the pairs along a sheet are right everywhere and 99.4 % in the certain parts, in the other eight 94.0 and 99.7 %.

| | surfaces | rough | nearest sheet | **sheetstack, everywhere** | **its certain parts** | next, everywhere | next, certain parts |
|---|---|---|---|---|---|---|---|
| PHerc. 191 | 7 | 68.5 (70.1) | 72.9 (73.9) | 92.1 (92.6) | 99.9 (99.7) | 91.6 (91.6) | 99.2 (99.2) |
| PHerc. 257* | 6 | 55.3 (54.2) | 58.8 (58.5) | 89.3 (86.6) | 99.2 (99.1) | 86.7 (83.4) | 99.9 (99.7) |
| PHerc. 268* | 4 | 36.4 (36.4) | 39.3 (39.5) | 90.0 (91.4) | 99.8 (99.8) | 81.4 (84.5) | 95.0 (95.1) |
| PHerc. 332 | 3 | 52.9 (51.7) | 53.0 (51.5) | 90.4 (87.8) | 99.8 (99.8) | 89.3 (88.1) | 98.7 (99.1) |
| PHerc. 343 | 6 | 54.6 (49.9) | 59.1 (57.1) | 96.1 (93.0) | 99.9 (100.0) | 94.3 (86.5) | 99.6 (99.4) |
| PHerc. 358 | 6 | 57.4 (56.9) | 60.7 (58.9) | 88.5 (89.8) | 99.1 (99.4) | 88.3 (87.6) | 97.1 (97.5) |
| PHerc. 826 | 4 | 61.0 (60.6) | 62.3 (64.2) | 98.0 (98.0) | 99.9 (99.8) | 96.3 (94.3) | 100.0 (100.0) |
| PHerc. 1203 | 6 | 54.7 (53.8) | 58.0 (58.4) | 92.4 (93.3) | 99.8 (99.9) | 90.8 (91.2) | 99.6 (99.8) |
| PHerc. 1218* | 5 | 67.5 (70.8) | 68.1 (69.4) | 95.5 (95.4) | 99.6 (99.6) | 94.9 (94.9) | 98.8 (99.0) |
| PHerc. 1299* | 3 | 69.1 (68.8) | 65.4 (69.6) | 91.9 (90.9) | 99.6 (99.5) | 93.0 (92.3) | 99.2 (98.9) |
| PHerc. 1447* | 6 | 63.8 (65.4) | 66.2 (68.7) | 93.3 (92.8) | 99.3 (99.0) | 88.3 (86.0) | 97.5 (95.5) |
| PHerc. 1545 | 5 | 57.3 (54.3) | 57.9 (56.2) | 96.2 (95.2) | 100.0 (99.9) | 94.9 (89.9) | 98.4 (90.0) |
| PHerc. MANB | 4 | 79.6 (82.2) | 82.8 (81.8) | 98.1 (97.8) | 99.5 (99.2) | 97.0 (95.5) | 99.4 (98.5) |
| all | 65 | 61.5 (60.5) | 63.8 (63.3) | 93.4 (92.5) | 99.6 (99.6) | 91.2 (89.5) | 98.5 (97.8) |

\* new to `sheetstack` in every way

```bash
sheetstack-start rough/PHerc1218 --scroll PHerc1218 --height 11520 --turn $(seq 10 15 205)
python compare/nearest.py PHerc1218 nearest/PHerc1218 rough/PHerc1218/*
sheetstack rough/PHerc1218/* sheets/PHerc1218 --scroll PHerc1218
python compare/numbered.py labels_PHerc1218.zip \
    rough=rough/PHerc1218 nearest=nearest/PHerc1218 sheets/PHerc1218
```

The heights of the others: PHerc. 191 11328, 257 10176, 268 8832, 332 3840, 343 8832, 358 4224, 826 8640, 1203 8832, 1299 5568, 1447 14208, 1545 8448, MANB 4800. PHerc. 332, 1299 and MANB need `--surface-voxel-um 9.596`, PHerc. 1203 needs `--scan 20250820131727`.

## 6. Small clean surfaces: ATLAS-15k

[ATLAS-15k](https://huggingface.co/datasets/Qualzz20/ATLAS-15k) (Qual, MIT) holds 14,678 patches of a few millimetres, each on a single sheet. Where one of our sheets lies on a patch, we go 2 and 4 mm along the patch and ask whether the sheet is still on it, nearer than half the distance between two sheets.

| | PHerc. 125 | PHerc. 211 | PHerc. 800 | PHerc. 813 | all |
|---|---|---|---|---|---|
| surfaces | 133 | 27 | 25 | 8 | 193 |
| rough, 2 mm | 73.5 (59.8) | 54.0 (50.8) | 79.5 (68.8) | 28.5 (12.2) | 75.3 (60.0) |
| nearest sheet, 2 mm | 71.5 (57.7) | 57.6 (43.9) | 81.5 (74.4) | 29.6 (14.9) | 75.1 (59.1) |
| **sheetstack, everywhere**, 2 mm | 89.9 (86.2) | 88.6 (90.7) | 96.9 (95.6) | 83.4 (78.5) | 92.5 (87.6) |
| **sheetstack, certain parts**, 2 mm | 99.3 (98.9) | 97.2 (96.7) | 99.7 (99.7) | 99.7 (99.2) | 99.5 (99.0) |
| rough, 4 mm | 63.8 (52.2) | 38.7 (28.2) | 71.4 (55.1) | – | 66.9 (52.1) |
| nearest sheet, 4 mm | 64.0 (49.7) | 40.2 (29.5) | 74.5 (59.8) | 44.1 (47.9) | 68.9 (51.4) |
| **sheetstack, everywhere**, 4 mm | 82.7 (76.0) | 84.0 (82.9) | 94.8 (87.3) | 62.2 (59.6) | 88.4 (77.7) |
| **sheetstack, certain parts**, 4 mm | 99.0 (97.4) | 96.1 (96.7) | 99.7 (99.8) | 100.0 (100.0) | 99.5 (98.0) |

```bash
python compare/patches.py PHerc0800 atlas \
    rough=vesuvius-eligible-meshes/meshes/PHerc0800 nearest=nearest/PHerc0800 sheets/PHerc0800
```

## 7. Two runs that know nothing of each other

Neighbouring rough surfaces of one turn overlap by 1.9 mm in height, and `sheetstack` ran on each of them alone. In the overlap, certain parts of the two runs lie on each other at many places. `sheetstack-join` gives every certain place its number of turns, by all that speaks for it. Do the two runs then have the same number where they lie on each other? And are two certain sheets of one stack as many turns apart as there are sheets between them? If all certain parts were right, nothing would ever contradict the rest.

| | pairs of runs | places where they lie on each other | with the same number of turns | pairs of sheets above each other | as many turns apart as sheets |
|---|---|---|---|---|---|
| PHerc. 125 | 461 | 972,337 | 99.81 % | 1,489,097 | 97.09 % |
| PHerc. 211 | 34 | 71,943 | 99.18 % | 614,399 | 99.60 % |
| PHerc. 800 | 21 | 79,101 | 99.82 % | 775,395 | 99.87 % |
| PHerc. 813 | 4 | 3,099 | 97.62 % | 84,093 | 99.95 % |
| all | 520 | 1,126,480 | 99.76 % | 2,962,984 | 98.42 % |

Left out are 22,315 places and 252,728 pairs that link two strips, which `sheetstack-join` does not put together because too little speaks for one way to do it.

```bash
python compare/two_runs.py sheets/PHerc0125 sheets/PHerc0211 sheets/PHerc0800 sheets/PHerc0813
```

**Pages against the traced turns.** On turns 27, 37, 39 and 50 of PHerc. 139 three windows were cut out, 7.5 mm tall and overlapping by 1.9 mm like the public surfaces, and each was pushed off by another piece of the measured error. `sheetstack` ran on each, `sheetstack-join` put the results together. The strips go round the scroll up to 8 times. Held against the published turns, 93.7 % of 281,374 certain places have the right number of turns, and of 74,445 pairs of places 1 cm apart that come from two different windows, 92.0 % are on one turn. Without the places near spots where two published turns run into each other the numbers are 97.9 % and 97.1 %. Where certain parts of two windows, or both ends of one, lie on each other, the count says the same at 60,201 grid points and something else at 176; 309 link strips that were not joined.

![The strip of papyrus around turn 37 of PHerc. 139](pherc139/page_turn37.jpg)

*The pages of turn 37. Above, a plane across the scroll with the strip drawn in, in colours that come back after five turns. Below, its longest piece seen flat, cut into three, with the same colours along the edge. Dark: not certain.*

```bash
python compare/across.py PHerc0139 pages/turn37 page_turn37.jpg --flat page001 --strips 3
```

## 8. The turns of the strip

A scroll is one long strip of papyrus, and `sheetstack-join` cuts it into pages that say of every place on which turn it lies. A small mistake grows there: a strip that slips to the neighbouring sheet once is on the wrong sheet from there on, in every turn that follows. KOLLEMA's crops show it. The strip comes through a crop once in every turn, and each time its sheet must have the next number. Which number belongs to which turn, and whether the numbers rise or fall outwards, is free in every crop.

| | rough surfaces | turns of its longest strip | crops | places on the turn that the pages say | the next turn on the next sheet | over gaps: as many sheets | more | fewer |
|---|---|---|---|---|---|---|---|---|
| PHerc. 332 | 209 | 48 | 133 | 89.7 % of 38,231 | 572 of 574 | 73 | 7 | 49 |
| PHerc. 125 | 150 | 20 | 291 | 97.0 % of 50,332 | 648 of 659 | 66 | 5 | 15 |
| PHerc. 211 | 51 | 10 | 329 | 97.4 % of 55,355 | 687 of 702 | 31 | 2 | 6 |
| PHerc. 800 | 41 | 8 | 404 | 98.3 % of 74,794 | 1,020 of 1,033 | 59 | 7 | 2 |
| PHerc. 813 | 18 | 5 | 47 | 100.0 % of 7,252 | 86 of 86 | 2 | 0 | 0 |
| all | | | 1,204 | 96.4 % of 225,964 | 3,013 of 3,054 | 231 | 21 | 72 |

*Places*: certain places in crops through which the strip comes twice or more, and the share of them whose number is the one their turn asks for. *Next turn*: how many times the next turn of the strip is on the next sheet, crop by crop. *Over gaps*: from one certain turn to another with turns in between that are not certain there; KOLLEMA may count as many sheets as the pages, or more, or fewer. Where it counts more, the pages are wrong. Where it counts fewer, they may be, or sheets are torn away there or too crushed to be told apart.

[The step-by-step page](scroll3.md) unrolls all of PHerc. 332, from the public maps alone. In the others, the public surfaces cover only a part of every fifth to twentieth turn, so their strips have wide gaps. The count of turns was worked out on PHerc. 332, with this table in sight: how much must speak for joining two groups of tiles was chosen on it. In the other four it was counted once, afterwards, and only one thing was changed since: where the sheets do not tell which way a scroll winds, the count had guessed it, and now it asks the public catalogue. That gave PHerc. 813 another strip. The first one had 75 steps of 75 right.

```bash
curl -LO https://github.com/AndreasHad04/kollema/releases/latest/download/labels_PHerc0332.zip
python compare/pages.py labels_PHerc0332.zip pages/PHerc0332
```

## 9. A made-up scroll

`tests/made_up.py` draws a small scroll: sheets of uneven thickness and distance, wrinkles, holes in the prediction, sheets that touch. The rough surface in it is on its most common sheet for 42 % of its points, the usual step for 41 %, and every one of the five sheets of `sheetstack` for 100.0 %. The tests run in 50 seconds:

```bash
pip install -e .[test] && pytest
```

## Input for the spiral fit, on PHerc. 139

`sheetstack-spiral` ran on the twelve windows of PHerc. 139 from [section 7](#7-two-runs-that-know-nothing-of-each-other), three on each of the turns 27, 37, 39 and 50. Of 1,417 pairs of noted points on neighbouring windings, 98.0 % are one published turn apart; of all 3,077 pairs inside a note, up to four windings apart, 94.6 % are as many turns apart as the note says. 97.2 % of the area of the patches lies on the turn that holds most of its patch. Without the places near spots where two published turns run into each other these numbers are 98.7 % for all pairs and 99.4 % for the patches.

## How many windings does the density map show?

Too many. The lasagna maps of the organisers say for every place how many windings one crosses per voxel. A straight line through one of KOLLEMA's crops crosses numbered sheets, so the density along it should add up to the difference between the numbers at its two ends. In 60 crops of every scroll that has both, we drew lines through the sheets whose numbers can be trusted:

| | windings crossed | the map as it is | a line is off by | as `sheetstack` reads it | a line is off by |
|---|---|---|---|---|---|
| PHerc. 125* | 40,553 | 1.53 | 53 % | 1.07 | 13 % |
| PHerc. 191 | 40,445 | 1.52 | 52 % | 1.05 | 12 % |
| PHerc. 211* | 42,950 | 1.40 | 42 % | 1.02 | 12 % |
| PHerc. 257* | 36,693 | 1.47 | 46 % | 1.03 | 13 % |
| PHerc. 268* | 40,468 | 1.35 | 37 % | 0.99 | 11 % |
| PHerc. 332* | 33,013 | 1.14 | 26 % | 0.90 | 16 % |
| PHerc. 343 | 44,884 | 1.23 | 26 % | 0.92 | 12 % |
| PHerc. 358* | 42,745 | 1.38 | 39 % | 0.98 | 9 % |
| PHerc. 800* | 40,272 | 1.20 | 24 % | 0.96 | 11 % |
| PHerc. 813* | 42,584 | 1.42 | 42 % | 1.03 | 12 % |
| PHerc. 826* | 32,380 | 1.62 | 60 % | 1.07 | 14 % |
| PHerc. 1203 | 43,494 | 1.43 | 45 % | 1.03 | 11 % |
| PHerc. 1218* | 46,351 | 1.29 | 32 % | 0.92 | 12 % |
| PHerc. 1299* | 25,334 | 1.14 | 24 % | 0.91 | 16 % |
| PHerc. 1447* | 51,441 | 1.17 | 19 % | 0.91 | 11 % |
| PHerc. 1545 | 41,347 | 1.58 | 59 % | 1.07 | 13 % |
| PHerc. MANB* | 33,644 | 1.09 | 19 % | 0.92 | 15 % |

\* scrolls that had no part in measuring the rule by which `sheetstack` reads the map

The map is about right where the sheets have room, and shows far too much where they are pressed together, in places 18 windings per millimetre where there are 9. The rule is in [counting.py](../sheetstack/counting.py): 1.08 on the map stand for one sheet in a loose place, and no two sheets are nearer than 94 µm.

This matters for a first spiral fit. Without a winding inference it takes the density map at its word (`"dense_spacing_mode": "grad_mag"`), and wants its windings as close together as the map says. `sheetstack-spiral` puts the average correction for the scroll into `fit.sh`, as `dense_grad_mag_factor`.

```bash
python compare/density.py PHerc0800 labels_PHerc0800.zip
```

## Which way does a scroll wind outwards?

The spiral fit has to be told. Where the organisers' catalogue leaves it open, `sheetstack-spiral` reads it off the sheets: where one certain part goes all the way around the scroll, its end lies on the beginning of the next sheet, further out or further in. For twenty scrolls we made the turns 5, 8 and 11 at three heights, and more in some, and asked every stack. In seven of them a certain part goes all the way around. *CW* means, as in the fit, that the distance from the middle grows with atan2(y, x).

| scroll | stacks | that say `CW` | that say `ACW` | the catalogue |
|---|---|---|---|---|
| PHerc. 211 | 51 | – | 1 | ACW |
| PHerc. 332 | 209 | – | 67 | open |
| PHerc. 343 | 14 | 3 | – | CW |
| PHerc. 358 | 15 | – | 1 | ACW |
| PHerc. 1203 | 15 | 2 | – | open |
| PHerc. 1451 | 8 | 3 | – | open |
| PHerc. Paris 4 | 37 | 19 | – | CW |

Where the catalogue has an answer, the sheets give the same one: in PHerc. 343 and Paris 4, and also in PHerc. 211 and 358, where only one stack tells, which is not enough for `sheetstack-spiral`.

The catalogue does not name the way itself. It says which end of a scan is the top, and by its rule every scroll shows the same spiral seen from there. So the way a scroll winds also tells its top, and [which way up](../README.md#what-comes-out) a sheet stands. For PHerc. 332, 1203 and 1451 it leaves that open. By what the sheets say, the z axis of the scan runs from the top of the scroll to its bottom in PHerc. 332, and from the bottom to the top in PHerc. 1203 and 1451. [The list of scrolls](scrolls.md) has all answers.

## One place of every scroll

Which places does one show? Here a rule chose them: of every scroll the surface whose certain share is the median, and in it the view of 6 by 10 mm that holds most of what is certain on the middle sheet. Views in which the nearest-sheet surface keeps to the five sheets less than half as much as elsewhere were passed over, so that above and below show the same place. (In PHerc. 125 the nearest-sheet surface keeps to none of the five sheets around the median surface, `z9344_w095`, because the rough one leaps by many sheets there. The next surface in the order was taken.) So the pictures show what the certain parts look like and what the usual step does there; how much is certain, the tables say. Left, a plane across the scroll with the surfaces drawn in; right, the papyrus seen flat along the surface, with the line where the plane cuts it. Above the nearest-sheet surface, in the colour of that sheet of the stack it is on; it is grey where it is on none of the five, or where `sheetstack` is not certain. Below the five sheets, and the middle one seen flat. What `sheetstack` does not call certain is darker, and its line thin. Where a surface slips to the next sheet, its colour changes and the fibres break off.

**PHerc. 125**, `z10544_w080`, the median of 138 surfaces: 26 % of its middle sheet is certain.

![PHerc. 125, the usual step above, sheetstack below](places/PHerc0125.jpg)

**PHerc. 191**, `z11328_t025`, the median of 7 surfaces: 10 % of its middle sheet is certain.

![PHerc. 191, the usual step above, sheetstack below](places/PHerc0191.jpg)

**PHerc. 211**, `z6112_w080`, the median of 37 surfaces: 41 % of its middle sheet is certain.

![PHerc. 211, the usual step above, sheetstack below](places/PHerc0211.jpg)

**PHerc. 257**, `z10176_t040`, the median of 6 surfaces: 19 % of its middle sheet is certain.

![PHerc. 257, the usual step above, sheetstack below](places/PHerc0257.jpg)

**PHerc. 268**, `z08832_t025`, the median of 10 surfaces: 3 % of its middle sheet is certain.

![PHerc. 268, the usual step above, sheetstack below](places/PHerc0268.jpg)

**PHerc. 332**, `z03840_t025`, the median of 4 surfaces: 35 % of its middle sheet is certain.

![PHerc. 332, the usual step above, sheetstack below](places/PHerc0332.jpg)

**PHerc. 343**, `z08832_t025`, the median of 7 surfaces: 22 % of its middle sheet is certain.

![PHerc. 343, the usual step above, sheetstack below](places/PHerc0343.jpg)

**PHerc. 358**, `z04224_t010`, the median of 7 surfaces: 29 % of its middle sheet is certain.

![PHerc. 358, the usual step above, sheetstack below](places/PHerc0358.jpg)

**PHerc. 800**, `z12272_w040`, the median of 25 surfaces: 49 % of its middle sheet is certain.

![PHerc. 800, the usual step above, sheetstack below](places/PHerc0800.jpg)

**PHerc. 813**, `z8288_w020`, the median of 8 surfaces: 21 % of its middle sheet is certain.

![PHerc. 813, the usual step above, sheetstack below](places/PHerc0813.jpg)

**PHerc. 826**, `z08640_t040`, the median of 4 surfaces: 23 % of its middle sheet is certain.

![PHerc. 826, the usual step above, sheetstack below](places/PHerc0826.jpg)

**PHerc. 1203**, `z08832_t070`, the median of 6 surfaces: 23 % of its middle sheet is certain.

![PHerc. 1203, the usual step above, sheetstack below](places/PHerc1203.jpg)

**PHerc. 1218**, `z11520_t010`, the median of 5 surfaces: 32 % of its middle sheet is certain.

![PHerc. 1218, the usual step above, sheetstack below](places/PHerc1218.jpg)

**PHerc. 1299**, `z05568_t010`, the median of 3 surfaces: 14 % of its middle sheet is certain.

![PHerc. 1299, the usual step above, sheetstack below](places/PHerc1299.jpg)

**PHerc. 1447**, `z14208_t040`, the median of 6 surfaces: 51 % of its middle sheet is certain.

![PHerc. 1447, the usual step above, sheetstack below](places/PHerc1447.jpg)

**PHerc. 1545**, `z08448_t070`, the median of 5 surfaces: 19 % of its middle sheet is certain.

![PHerc. 1545, the usual step above, sheetstack below](places/PHerc1545.jpg)

**PHerc. MANB**, `z04800_t010`, the median of 5 surfaces: 71 % of its middle sheet is certain.

![PHerc. MANB, the usual step above, sheetstack below](places/PHercMANB.jpg)

**PHerc. Paris 4**, `z16800_t035`, the median of 28 surfaces: 64 % of its middle sheet is certain.

![PHerc. Paris 4, the usual step above, sheetstack below](places/PHercParis4.jpg)

```bash
python compare/pictures.py PHerc0800 nearest/PHerc0800/z12272_w040 sheets/PHerc0800/z12272_w040 \
    PHerc0800.jpg --row 27 --column 260
```

To see a surface slip, let the plane rise. The moving picture at the top of the README was made like this:

```bash
python compare/rising.py PHerc0800 nearest/PHerc0800/z9872_w020 sheets/PHerc0800/z9872_w020 \
    rising.webp --step 24 --column 52
```

## What did not help

For whoever works on the same problem:

- **Moving every place to the band of the prediction next to it**, after the sheet has been found. It looks like the obvious last step, and it pulls the sheet over to its neighbour wherever two sheets are pressed together. Only a smooth shift, taken from thin bands that stand alone, is safe.
- **Smoothing the directions before the windings are numbered.** The numbers then slip more from sheet to sheet, not less. What helps is to count the slopes along the sheets ten times; thirty times is no better, three times is not enough.
- **Numbering the windings from the density alone.** Without the lean of the sheets the numbers of a scroll that gets narrower upwards drift from turn to turn.
- **Solving the last step exactly.** The message passing in `cheapest.py` ends within a few per cent of the best cost. The exact solution costs ten times as much time and gives no better sheets: what is missing is evidence, not a better minimum.
- **A third look.** Following every sheet again, in columns laid along itself, makes 17 % more of the papyrus certain. Once more after that brings 2 %, for a fifth more time.
- **A second look without counting.** If the sheets are followed again one by one, each held only to where it was, neighbours slip onto each other. They have to be kept one sheet apart.
- **More signs for the chance**: how unlike the columns are, how sharply the sheet bends, how doubtful the count is. Together they bring the share of rightly sorted pairs of places from 79.6 to 80.0 %.
- **Expecting at every place the distance that the density map gives there.** Density and distance go together in the same way in all scrolls we looked at. Still, where two sheets touch in a loose stretch, a tool that expects them farther apart passes over one of them. Letting every distance from a tight scroll's to this scroll's own pass for usual, and leaving the rest to the summed density, was better than either of the two.
- **A price for passing over a sheet that shows in between.** It changes nothing: a sheet is passed over where the maps do not show it.
- **Joining parts because one stack counts them as one sheet.** Across a gap the count of a stack slips in one case out of ten, and one slip puts two turns in one place. Many weak signs added up over large groups of tiles, and a high price for contradictions, do better than any single one.
- **Joining parts from overlap to overlap,** without a count of turns. Pages stay right, and end after a few turns: somewhere on every turn there is a crack that nothing certain leads across. PHerc. 332 came out in 71 pages this way. With the sheets above and below as witnesses, four fifths of all certain places are on one strip.
- **Keeping two sheets of one stack off the same page.** It sounds safe, and it cuts every page off after one turn: the scroll is one long sheet, and the end of one sheet of a stack is the beginning of the next.
