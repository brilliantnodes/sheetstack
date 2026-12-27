# A whole scroll, step by step

This page takes PHerc. 332 (Scroll 3) from the public scan to its strip of papyrus, laid flat and cut into pages, on an ordinary computer without a graphics card. All commands are here, with what they print. PHerc. 332 is a small scroll, 8 cm tall, scanned with voxels of 2.4 micrometres. There is no rough surface of it in the public collection, so we start from the maps alone. Nothing on this page was picked, drawn or repaired by hand.

One command does all of it: `sheetstack-scroll PHerc0332 scroll3`. This page goes step by step, to show what happens on the way.

- [1. Install](#1-install)
- [2. Three rough surfaces](#2-three-rough-surfaces)
- [3. Their sheets](#3-their-sheets)
- [4. Look at a sheet, read its ink](#4-look-at-a-sheet-read-its-ink)
- [5. The whole scroll](#5-the-whole-scroll)
- [6. A second round](#6-a-second-round)
- [7. The strip of papyrus](#7-the-strip-of-papyrus)
- [8. Input for the spiral fit](#8-input-for-the-spiral-fit)

## 1. Install

You need Python 3.10 or newer, 8 GB of memory (16 for the largest scrolls) and a connection to the internet. There is nothing to download beforehand. The programs read only those blocks of the public maps that they need, and keep none of them on disk.

```bash
python3 -m venv papyrus && . papyrus/bin/activate
pip install https://github.com/brilliantnodes/sheetstack/archive/refs/heads/main.zip
git clone --single-branch https://github.com/brilliantnodes/sheetstack    # its folder compare/ draws the pictures
```

The first run takes up to half a minute longer than the ones after it, because parts of the program are compiled then.

## 2. Three rough surfaces

```bash
sheetstack-start rough/try --scroll PHerc0332 --height 16000 --turn 15 25 35
```

```
which way is out: settled in 40 planes, the numbers fit to 0.978
z16000_t015: 2.0 cm2
z16000_t025: 3.1 cm2
z16000_t035: 4.2 cm2
```

All windings of the scroll are numbered first, and then the surfaces are drawn along them. That takes about a minute and a half. The first line says how well the numbers of the windings fit the maps, and in how many planes across the scroll it was clear which way is out. 1 would be perfect. All scrolls we tried reached 0.93 to 0.98, but for PHerc. 268 with 0.89, which was crushed along its axis; there the surfaces are poor in the middle. If you get much less than 0.93, look at the picture before you go on:

```bash
python sheetstack/compare/across.py PHerc0332 rough/try rough.jpg --names
```

![Three rough surfaces in a plane across PHerc. 332](scroll3/rough.jpg)

A folder is named after its lower edge, in voxels of the scan, and its turn, counted from the middle. The surfaces go once around the scroll and a little further, along the sheets, but over a sheet or two on their way.

## 3. Their sheets

```bash
sheetstack rough/try/* sheets/try --scroll PHerc0332
```

```
straightened 1: nine tenths moved by -23.9 to 30.0 voxels
straightened 2: nine tenths moved by -7.9 to 7.8 voxels
straightened 3: nine tenths moved by -3.0 to 2.8 voxels
followed: nine tenths moved by -17.1 to -3.0 voxels
sheet +1 found
sheet -1 found
sheet +2 found
sheet -2 found
z16000_t015: 39 s, certain (cm2) sheet -2 0.28 of 2.24, sheet -1 0.40 of 2.10, sheet +0 1.26 of 2.02, sheet +1 0.78 of 1.92, sheet +2 0.17 of 1.82
...
z16000_t025: 30 s, certain (cm2) sheet -2 0.41 of 3.29, sheet -1 0.50 of 3.17, sheet +0 1.14 of 3.10, sheet +1 0.77 of 3.01, sheet +2 0.43 of 2.96
...
z16000_t035: 37 s, certain (cm2) sheet -2 1.30 of 4.35, sheet -1 1.66 of 4.21, sheet +0 1.87 of 4.13, sheet +1 0.88 of 4.05, sheet +2 0.59 of 3.98
```

That took less than two minutes on four processor cores. Every surface became five folders, for example `z16000_t015_m2`, `_m1`, `_0`, `_p1` and `_p2`: five neighbouring sheets, each a tifxyz surface. Open `flat.jpg` in one of them for a first look:

![The middle sheet around turn 15, seen flat](scroll3/sheet.jpg)

What is bright is certain, what is dark is not. The fibres should run on through the bright parts without a break. Where a surface slips to the next sheet they stop short.

To see the five sheets in the scroll, and the rough surface next to them:

```bash
python sheetstack/compare/pictures.py PHerc0332 rough/try/z16000_t015 sheets/try/z16000_t015 stack.jpg \
    --names "the rough surface" "the five sheets, and the middle one seen flat. Thin or dark: not certain"
```

![The rough surface and the five sheets, across the scroll and seen flat](scroll3/stack.jpg)

Above, the rough surface: its colour says which sheet of the stack it is on, and it changes again and again. Where it is grey it is on none of the five, or `sheetstack` is not certain. Below, the five sheets, each in one colour, and the middle one seen flat.

## 4. Look at a sheet, read its ink

**In VC3D:** open the scroll under *File → Open Data Catalog…*, then choose *File → Stores → Import from Folder…*, the kind *tifxyz surfaces* and the folder `sheets/try`. Press *New* beside *UUID namespace*, because our folders have names and no UUIDs, and give 1 as the scale, because the sheets are written in voxels of the full scan. All fifteen come in at once, with the chance of being right as a channel. VC3D shows only the certain parts, because every folder has a `mask.tif`. For an older VC3D, copy the folders into `paths/` of the volume package instead.

**Ink:** a sheet takes the place of the segment in the organisers' [ink detection tutorial](https://scrollprize.org/tutorial5). Render it to a surface volume, then run any ink model on that:

```bash
vc_render_tifxyz --volume s3://vesuvius-challenge-open-data/PHerc0332/volumes/20251211183505-2.399um-0.2m-78keV-masked.zarr/ \
    --segmentation sheets/try/z16000_t015_0 --zarr-output z16000_t015_0.zarr \
    --scale 1 --group-idx 0 --num-slices 65 --voxel-size 2.399 --voxel-unit micrometer --flip-normals
```

It reads the scan from the public address; `--volume` may also be a copy on your disk. The sheet itself is in the middle of the 65 layers. `--flip-normals` lets the layers rise towards the middle of the scroll, the side that carries the writing. The published renders, from which the ink models learned, run the same way.

The organisers' [shared models for 9 µm](https://scrollprize.org/tutorial5) want coarser layers. For them draw level 2 of the scan: `--group-idx 2 --num-slices 28 --voxel-size 9.596`.

We tried the rendering with the organisers' program as of May 2026, on a copy of that part of the scan. It draws the certain parts and nothing else. Of their area it draws 81 %, because it leaves a narrow rim along every edge. (That version knows neither public addresses nor `--flip-normals` yet, so its layers run the other way.)

## 5. The whole scroll

Without `--turn` and `--height`, every third turn is drawn at all heights. Two stacks of five sheets that are three turns apart share two of their sheets, and neighbours in height share a quarter of theirs. So most of the papyrus is found by two runs or more that know nothing of each other.

```bash
sheetstack-start rough/PHerc0332 --scroll PHerc0332
ls -d rough/PHerc0332/* | xargs -P 4 -I{} \
    sheetstack {} sheets/PHerc0332 --scroll PHerc0332 --threads 1 --new
```

The first command takes two minutes and draws 212 rough surfaces with 663 cm²: turns 5, 8, 11 and so on to 56, at twelve heights. The second works on four of them at a time. Each keeps one processor core busy for about a minute, so all of them take less than an hour on four cores. If it is stopped, start it again: `--new` leaves out what is done.

Three surfaces on turn 56 are refused, because there is hardly any papyrus left that far out. The other 209 became 1,045 sheets with 3,268 cm². Of these 992 cm² are certain, and most places are counted twice in that.

## 6. A second round

The rough surfaces run along the windings that the maps count, and the maps count badly. Once there are sheets, their turns are the better count. So the same command, told where the sheets are, corrects the numbers of all windings and draws a second set of surfaces, on the turns this time:

```bash
sheetstack-start rough/PHerc0332 --scroll PHerc0332 --found sheets/PHerc0332
ls -d rough/PHerc0332/*_u* | xargs -P 4 -I{} \
    sheetstack {} sheets/PHerc0332 --scroll PHerc0332 --threads 1 --new
```

It takes a few minutes and draws 221 surfaces with 664 cm², on turns 5, 8, 11 and so on to 59. They are named `u` instead of `t`, so both sets fit into one folder. Their sheets take as long as the first ones: 1,105 of them, with 3,339 cm², 1,094 cm² certain.

You may leave this section out. The strip below then holds 514 cm² of certain papyrus instead of 639.

## 7. The strip of papyrus

```bash
sheetstack-join sheets/PHerc0332 pages/PHerc0332
```

```
the scroll winds outwards ACW: links between sheets that weigh 28967 fit a count of turns that way and not one the other way
certain parts of two surfaces lie on each other at 9911024 grid points; at 9865257 the count of turns says the same, at 15712 it does not, and 30055 link strips that are not joined
page001: strip 1, turns 54.8 to 60.0, 6.8 x 36.3 cm, 13.20 of 45.01 cm2 certain, from 178 pieces
page002: strip 1, turns 49.5 to 54.8, 7.1 x 35.9 cm, 62.62 of 148.65 cm2 certain, from 430 pieces
page003: strip 1, turns 43.7 to 49.5, 7.2 x 36.4 cm, 114.53 of 197.43 cm2 certain, from 520 pieces
page004: strip 1, turns 37.1 to 43.7, 7.1 x 35.8 cm, 87.67 of 175.16 cm2 certain, from 538 pieces
page005: strip 1, turns 29.4 to 37.1, 7.2 x 35.8 cm, 131.63 of 205.41 cm2 certain, from 490 pieces
page006: strip 1, turns 19.6 to 29.4, 7.2 x 35.9 cm, 104.72 of 197.62 cm2 certain, from 491 pieces
page007: strip 1, turns 0.2 to 19.6, 6.4 x 34.7 cm, 124.35 of 176.36 cm2 certain, from 657 pieces
page008: strip 2, turns 14.3 to 21.5, 2.1 x 20.8 cm, 10.13 of 19.01 cm2 certain, from 89 pieces
...
page017: strip 10, turns 1.4 to 4.5, 1.6 x 28.4 cm, 0.83 of 2.94 cm2 certain, from 40 pieces
```

This takes seventeen minutes and 3.6 GB of memory. A scroll is one long strip of papyrus. The command counts for every certain place how often the strip has gone round the scroll there, over all 430 stacks together, and puts it where it belongs. For that it has to know which way the scroll winds outwards. The public catalogue leaves it open for PHerc. 332, but the sheets tell: where one goes all the way around the scroll, it comes to lie on the next one, further out or further in, and only one of the two fits. The second line says how well the count works out: where certain parts of two surfaces lie on each other, the count says the same for both, but for one place in 600.

Strip 1 is most of the scroll: 60 turns, 2.5 m long and up to 7.2 cm high, cut into 7 pages from the outside towards the middle, each of them the right way up. It holds 94 % of all that is certain. Strip 2 holds the inner twenty turns at one end of the scroll, above z = 26,000, where strip 1 stops. The papyrus between the two is too damaged to say which turn goes on in which, so it stays a strip of its own. The others are small pieces from both ends of the scroll and from its outermost turns.

![PHerc. 332 in a plane across it, and its strip of papyrus laid flat](scroll3/whole.jpg)

The pages of strip 1 show 1146 cm² of papyrus, every place once, and 639 cm² of it are certain. The windings that `sheetstack-start` has numbered would hold 1,490 cm² if nothing were missing, so 77 % of the scroll can be seen on this strip, and 43 % are certain. This picture was made with

```bash
python sheetstack/compare/across.py PHerc0332 pages/PHerc0332 whole.jpg --height 3900 --width 1400 --line 2 \
    --beside --zoom 2500 2838 1500 2000 --flat page001 page002 page003 page004 page005 page006 page007
```

The colour of the strip comes back after every five turns. In the enlarged part one can check that every line keeps to its sheet. [How often it does](tests.md#8-the-turns-of-the-strip) was tested against the numbered sheets of another team.

Every page is a tifxyz surface like the sheets, so section 4 holds for it as well: look at it in VC3D, render it, read its ink. `winding.tif` tells on which turn a place lies. A part of page 5, as `flat.jpg` shows it:

![Part of a page seen flat](scroll3/page.jpg)

Bright is what is certain. The cracks that run through the page come back in every turn, at distances that get shorter towards the middle of the scroll.

And here is the whole strip as it is unrolled. The roll is not a drawing: every point of the strip stands where it lies in the scan, only the bend of the axis is taken out.

![PHerc. 332 rolls over a table and leaves its strip of papyrus behind, laid flat](scroll3/unrolling.webp)

```bash
python sheetstack/compare/film.py pages/PHerc0332 unrolling.webp --scenes 60 118 150 186
```

It takes about twelve minutes. `--scenes` says at which cm of the strip the scenes begin; here the first one leaves out the outermost turns, of which little is left. If you have read the ink of the pages, `--ink` puts it on the papyrus.

## 8. Input for the spiral fit

```bash
sheetstack-spiral sheets/PHerc0332 spiral/PHerc0332
```

```
4231 patches with 1660.0 cm2, 12218 notes on 38375 points
the scroll winds outwards ACW: links between sheets that weigh 28967 fit a count of turns that way and not one the other way
numbering all windings of PHerc0332, which takes a few minutes
which way is out: settled in 40 planes, the numbers fit to 0.978
PHerc0332 as a whole: 57 windings, the middle line and the outermost one; fit.sh begins a fit
```

The folder now holds all that a first fit of the whole scroll needs; the [README](../README.md#feed-the-spiral-fit) says what is what. `fit.sh` runs it. It takes two heights, so that one can begin with a part of the scroll:

```bash
git clone https://github.com/ScrollPrize/villa ~/villa    # then set up its folder spiral-fitting, as the README there says
VILLA=~/villa sh spiral/PHerc0332/fit.sh 4214 4424
```

A real fit needs a graphics card, which we do not have. We tried it on a processor, on 2 mm of height and for 3,000 of the 30,000 steps that it takes by default. It accepts all files. After this tenth of the way, by its own count, 36 % of the area of our patches lie on the spiral, and 59 % of the noted points. Held against the numbered sheets of KOLLEMA, 49.9 % of 140,729 places on the spiral are on the sheet that they claim to be on. With the public maps alone, without patches and notes, it is 36.9 % of 170,819 places. By chance it would be about 20 %. In one respect the fit without our files was ahead at that point: two of its places 1 mm apart along a winding were on one sheet in 61 % of all cases, with our files in 52 %. So this shows that the files work and pull the right way. How good a finished fit gets with them, we do not know yet.

The pages of PHerc. 332 and its input for the spiral fit are also there [ready-made](https://github.com/brilliantnodes/sheetstack/tree/pages).
