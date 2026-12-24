# Do better starting points give more repeatable traces?

**Yes on PHerc. 0800; not confirmed on PHerc. 0846A.** Starting points picked by `seedmap.py`, from @antaloaalonso's [mac-first-letters](https://github.com/antaloaalonso/mac-first-letters), gave clearly more repeatable traces than random points on 0800. On 0846A they
beat random points narrowly in a first run and missed our pass mark in a second. They beat a set of fixed positions every time. Even so, about two in three of them fell short of 70%, so restart every trace before you spend time on an ink read. And a trace that passes can still be on the wrong sheet (see the known-sheet test).

## Results

Average share of a trace that comes back when it is restarted from a second point nearby, with 24 starting points per method per scroll:

| Scroll | seedmap | Random | Fixed positions | seedmap minus random (95% interval) | seedmap minus fixed (95% interval) |
|---|---|---|---|---|---|
| PHerc. 0846A, run 1 | **0.508** | 0.318 | 0.283 | +0.190 (0.014 to 0.361) | +0.226 (0.060 to 0.387) |
| PHerc. 0846A, run 2 | **0.469** | 0.318 | 0.260 | +0.151 (-0.015 to 0.317) | +0.209 (0.044 to 0.371) |
| PHerc. 0800 | **0.544** | 0.224 | 0.199 | +0.320 (0.191 to 0.451) | +0.345 (0.206 to 0.485) |

At least 70% came back for 17 of 48 seedmap points, against 3 of 48 random and 3 of 48 fixed (first runs; in run 2 on 0846A, 7, 3 and 2 of 24).

**Why two runs on 0846A:** the first passed only just, and the tracer varies from run to run. We repeated the whole test from the same starting points, having decided beforehand that the second run had to pass on its own. It didn't pass against random points, so we don't claim that result.

## Method

- **Surface:** the published m7 surface predictions, on three planes across each scroll.
- **Tracer:** `vc_grow_seg_from_seed` from VC3D, built from [villa](https://github.com/ScrollPrize/villa) `a546cf2`: 20 generations, the same settings and random seed for every trace.
- **Three ways to choose a point:**
  - *random:* any voxel on the sheet;
  - *fixed:* the thin-sheet voxel nearest to set distances and angles from the middle;
  - *seedmap:* 128-pixel blocks scored by how parallel and thin the sheets are, best first, spread out.
- **Measure:** Yupeng Tang's restart check ([comparison.md](https://github.com/yupengtang/vesuvius-scroll-inference/blob/main/eval/report/comparison.md)). Start again about 160 voxels away on the same patch, on two opposite sides, and measure
  how much of the first trace, within 200 voxels of the new start, comes back within 3 voxels. A trace that doesn't grow or can't be restarted scores 0. Repeating from the *same* point hides errors.
- **Pass mark, set before the traces:** a gain of at least 0.10, with a bootstrap 95% interval above 0, against each of the other two methods. PHerc. 0800 was a repeat with the same pass mark.

Checks made afterwards on the first runs (`checks.py`): the direction is the same on all six planes, a permutation test within planes agrees, and distance from the middle does not explain the gain. Nearly all first traces have the same size.

## Does a repeatable trace follow the right sheet? Not reliably

We started 60 traces on two PHerc. 0846A sheets whose position is known, in the 9.362 µm scan: 36 on the awarded sheet and 24 on test surface 6, both from [jeff-j-chen/HercUeNet](https://github.com/jeff-j-chen/HercUeNet). Same tracer, settings and restarts; 57 could be measured.
Neighbouring sheets are about 14 voxels apart, so we count a point as on the known sheet within 5 voxels and on another sheet at 7 to 40.

| | Share of the trace on the known sheet | Share on another sheet | At least a quarter on another sheet |
|---|---|---|---|
| All 57 traces | 47% | 33% | 38 of 57 |
| Restart score 70% or more | 63% | | **7 of 13** |
| Restart score under 70% | 42% | | 31 of 44 |

- **A pass on the restart check does not show that the trace is on the right sheet.** The score is related to it (rank correlation 0.46, 95% interval 0.20 to 0.68), but too weakly to approve a trace. One trace came back 100% from both restarts on a sheet about 59 voxels away.
- **Keeping only the part the restarts reproduce doesn't make it safe either:** 56% of those points were on the known sheet, against 40% of the rest.
- **Pass marks, set beforehand and both missed:** at least 80% of the traces scoring 70% or more stay on the sheet for 90% of their area (2 of 13 did); at least 95% of reproduced points on the sheet.
- **Those marks were too strict, which we found afterwards:** the surface prediction itself is within 5 voxels of these sheets at only 81 to 84% of points. The last column of the table doesn't depend on them, but we chose it after seeing the results. It also counts traces that lie mostly further than 40 voxels away.
- **Limits:** one scroll. Points without a predicted surface within 3 voxels were skipped (31 of 120), which favours easier places. The known sheets are strong references, not perfect ones. The starting points were not chosen by seedmap, so this says nothing about seedmap.

## Limits

- It measures whether a trace is **repeatable, not whether it is on the right sheet**. The known-sheet test below shows the difference.
- Two scrolls, one tracer and one family of surface predictions. On 0846A the gain over random points is not confirmed; 24 points per method are too few to settle a gap that size there.
- **The tracer varies from run to run, even with a fixed random seed.** Repeating three of the 0846A starting points gave these scores (our recorded run first): random 0.26, 0.32, 0.34, 0.39; fixed 0.41, 0.45, 0.88, 0.41; seedmap 0.50 every time.
  So don't read much into any single score. The averages and intervals above already include this scatter, but a rerun will give somewhat different numbers, as the two 0846A runs show. PHerc. 0800 was run once.
- The seedmap score hardly ranks its own picks (r = 0.02 on 0846A, 0.31 on 0800), so keeping only the top few doesn't replace a restart.
- None of these traces was read for ink.

## Earlier work

- @antaloaalonso wrote `seedmap.py` and judged it by eye: 15 of 19 clean patches on PHerc. 0846A and 10 of 12 on 1203, against about 4 of 12 for random points. This test checks that claim with a measure, and adds PHerc. 0800.
- Yupeng Tang designed the restart check and used it to compare surface models.
- We found no earlier controlled test of starting points (searched on 24 December 2026). If you know of one, please open an issue.

## Run it

You need the tracer from a VC3D build (inside the app at `VC3D.app/Contents/MacOS/vc_grow_seg_from_seed`), a network connection and Python 3.14 (the version we tested; on 3.15 the install fails, because `scikit-image` 0.26.0 has no ready-made build for it). No GPU is used.

```bash
python3.14 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python seed_test.py fixture                                   # self-test, a few seconds
.venv/bin/python seed_test.py verdict results/PHerc0800-score.json      # recompute the result from our scores
.venv/bin/python checks.py results/PHerc0800-score.json

export TRACER=/path/to/VC3D.app/Contents/MacOS/vc_grow_seg_from_seed PYTHON=$PWD/.venv/bin/python OUT=./out
./run_seed_test.sh PHerc0846A 20260319102732-surface-20260413222639-surface-m7-L2-th0.2 9.612 "1100,1900,2700" 8 72 20 6
./run_seed_test.sh PHerc0800 20250521135224-surface-20260413222639-surface-m7-L0-th0.2 8.64 "7061,12149,17346" 8 72 20 6
```

Each full run took about two hours on an M5 Pro with six traces at a time (peak memory under 7 GB). For a quick try, change `72` to `3`; that ends in `SEEDTEST OK partial`. Expect the same starting points as ours, but not identical scores (see Limits).

For the known-sheet test, unpack the two sheets as described in [next-sheet](../next-sheet/README.md#run-it), then:

```bash
PRIZE=/path/to/tifxyz/PRIZESHEET_11_19_flatboi SIX=/path/to/tifxyz/auto_grown_20260921094413486_flatboi ./run_known_sheet.sh 60 20 6
```

`results/` holds the starting points and the score of every trace, with the second 0846A run in `PHerc0846A-score-run2.json`. Coordinates are x, y, z in voxels of the surface prediction.
