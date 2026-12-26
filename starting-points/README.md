# Do better starting points give more repeatable traces?

**Yes on PHerc. 0800 and PHerc. 0125; not confirmed on PHerc. 0846A.** Starting points picked by `seedmap.py`, from @antaloaalonso's [mac-first-letters](https://github.com/antaloaalonso/mac-first-letters), gave clearly more repeatable traces than random points on 0800 and 0125. On 0846A they
beat random points narrowly in a first run and missed our pass mark in a second. They beat a set of fixed positions every time. Even so, about three in five of them fell short of 70%, so restart every trace before you spend time on an ink read. And a trace that passes can still be on the wrong sheet (see the known-sheet test).

![Share of a trace that comes back after a restart, for seedmap, random and fixed starting points on three scrolls](starting-points.png)

## Results

Average share of a trace that comes back when it is restarted from a second point nearby, with 24 starting points per method per scroll:

| Scroll | seedmap | Random | Fixed positions | seedmap minus random (95% interval) | seedmap minus fixed (95% interval) |
|---|---|---|---|---|---|
| PHerc. 0846A, run 1 | **0.508** | 0.318 | 0.283 | +0.190 (0.014 to 0.361) | +0.226 (0.060 to 0.387) |
| PHerc. 0846A, run 2 | **0.469** | 0.318 | 0.260 | +0.151 (-0.015 to 0.317) | +0.209 (0.044 to 0.371) |
| PHerc. 0800 | **0.544** | 0.224 | 0.199 | +0.320 (0.191 to 0.451) | +0.345 (0.206 to 0.485) |
| PHerc. 0125 | **0.649** | 0.365 | 0.288 | +0.285 (0.117 to 0.446) | +0.362 (0.182 to 0.532) |

At least 70% came back for 28 of 72 seedmap points, against 6 of 72 random and 6 of 72 fixed (first runs; in run 2 on 0846A, 7, 3 and 2 of 24).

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
- **Pass mark, set before the traces:** a gain of at least 0.10, with a bootstrap 95% interval above 0, against each of the other two methods. PHerc. 0800 and then PHerc. 0125 were repeats with the same pass mark. We chose 0125 because seedmap's author had not judged it, and set its planes at the same relative depths as on 0800, before looking at it.

Checks made afterwards on the first runs (`checks.py`): the direction is the same on all nine planes, a permutation test within planes agrees, and distance from the middle does not explain the gain. Nearly all first traces have the same size on 0846A and 0800; on 0125 some stopped smaller.

## Does a repeatable trace follow the right sheet? Not reliably

We started 60 traces on two PHerc. 0846A sheets whose position is known, in the 9.362 µm scan: 36 on the awarded sheet and 24 on test surface 6, both from [jeff-j-chen/HercUeNet](https://github.com/jeff-j-chen/HercUeNet). Same tracer, settings and restarts; 57 could be measured.
Neighbouring sheets are about 14 voxels apart, so we count a point as on the known sheet within 5 voxels and on another sheet at 7 to 40.

| | Share of the trace on the known sheet | Share on another sheet | At least a quarter on another sheet |
|---|---|---|---|
| All 57 traces | 47% | 33% | 38 of 57 |
| Restart score 70% or more | 63% | | **7 of 13** |
| Restart score under 70% | 42% | | 31 of 44 |

- **A pass on the restart check does not show that the trace is on the right sheet.** The score is related to it (rank correlation 0.46, 95% interval 0.20 to 0.68), but too weakly to approve a trace. One trace came back 100% from both restarts on a sheet about 59 voxels away.

![Restart score against the share of the trace on the known sheet, 57 traces](known-sheet.png)

![A slice through the scan, alone and with the known sheet, one trace and its restarts drawn on it: the trace and its restarts leave the known sheet together](repeatable-slip.png)

*One trace on PHerc. 0846A. It scored 0.94 on the restart check, but only 54% of it is on the known sheet: the restarted traces leave the sheet along the same path. We chose this example and slice to show the slip clearly; it isn't a typical case.*

- **Keeping only the part the restarts reproduce doesn't make it safe either:** 56% of those points were on the known sheet, against 40% of the rest.
- **Pass marks, set beforehand and both missed:** at least 80% of the traces scoring 70% or more stay on the sheet for 90% of their area (2 of 13 did); at least 95% of reproduced points on the sheet.
- **Those marks were too strict, which we found afterwards:** the surface prediction itself is within 5 voxels of these sheets at only 81 to 84% of points. The last column of the table doesn't depend on them, but we chose it after seeing the results. It also counts traces that lie mostly further than 40 voxels away.
- **Limits:** one scroll. Points without a predicted surface within 3 voxels were skipped (31 of 120), which favours easier places. The known sheets are strong references, not perfect ones. The starting points were not chosen by seedmap; the next section looks at seedmap.

## Do seedmap's higher-scoring spots keep a trace on the right sheet? Not confirmed

The tests above leave a gap: seedmap's traces are more repeatable, but are they more often *right*? On the same two known sheets we compared starting points in blocks that seedmap's score rates highly (the top quarter on each sheet) with points in random blocks. The points are new, one trace each.

| Share of the trace on the known sheet | High score | Random | Difference (95% interval) |
|---|---|---|---|
| First test (48 points per group) | 53.4% | 42.6% | +10.8 points (0.9 to 20.7) |
| Repeat on new points (54 per group) | 50.4% | 42.7% | **+7.7 points (-1.7 to 17.0)** |
| Both tests together | 51.8% | 42.6% | +9.0 points (2.4 to 15.7) |

- **Pass mark, set before each test:** at least 10 points, with the interval above 0. The first test passed only just, so we repeated it on new points, having decided that the repeat had to pass on its own. It didn't, so we don't claim the gain.
- **Our reading:** probably a small real gain. Both sheets point the same way in both tests.
- **It avoids bad traces rather than making excellent ones** (noticed afterwards): 29 of 102 high-score traces were mostly on another sheet, against 53 of 102 random ones. At least three quarters right: 21 of 102 in each group.
- **Even from the better spots only about half of a trace is right,** so a good starting point is not enough.
- **This tests seedmap's score, not its own picks.** We placed every point on the known sheet ourselves, which seedmap can't do, and no block on the awarded sheet reaches the score its picks usually have. One scroll, two sheets.
- The idea came from a look at the 60 earlier points, where the score went with the share on the known sheet (rank correlation 0.49, 95% interval 0.23 to 0.71). None of those points is used here.

## Does villa's sheet lock keep traces on the right sheet? No clear difference here

villa's tracer has an optional sheet lock (`merger_lock_enable`, [#2900](https://github.com/ScrollPrize/villa/pull/2900) by @stantheman0128, off by default). We traced the same 60 known-sheet points with the lock off and on, twice each, using the official Mac build `61a1a0b`.

| Average over starting points | Lock off | Lock on | Difference (95% interval) |
|---|---|---|---|
| Trace on the known sheet, both sheets (59 points) | 42.0% | 40.4% | -1.6 points (-4.2 to 0.8) |
| Awarded sheet only (35) | 36.8% | 38.8% | +2.0 points (-0.3 to 4.4) |
| Test surface 6 only (24) | 49.6% | 42.7% | -6.9 points (-11.3 to -3.1) |
| Area on the known sheet | 0.203 cm² | 0.189 cm² | -0.014 cm² (-0.027 to -0.002) |

![Share of each trace on the known sheet with the lock off and on](sheet-lock.png)

- **Pass mark, set beforehand:** at least 10 points more of the trace on the known sheet, with the interval above 0 and at least 90% of the correct area kept. Not met; the interval rules out a gain that large on these points.
- **Test surface 6 was itself grown by a tracer,** so it may favour the lock being off. The awarded sheet is the fairer reference.
- **Many errors begin early:** within 150 voxels of the start, 55% of the trace was on the known sheet either way. We noticed this afterwards.
- **Limits:** one scroll, two sheets, one build, the lock's default settings without its CT gap check, and new starting points only. The lock was made for junctions, and we did not choose points at junctions. #2900 reports gains when continuing an existing patch, which we didn't test.
- These shares are over the whole trace, so they differ from the table above, which counts only the parts near the restarts.

## Limits

- It measures whether a trace is **repeatable, not whether it is on the right sheet**. The known-sheet test above shows the difference.
- Three scrolls, one tracer and one family of surface predictions. On 0846A the gain over random points is not confirmed; 24 points per method are too few to settle a gap that size there.
- **The tracer varies from run to run, even with a fixed random seed.** Repeating three of the 0846A starting points gave these scores (our recorded run first): random 0.26, 0.32, 0.34, 0.39; fixed 0.41, 0.45, 0.88, 0.41; seedmap 0.50 every time.
  So don't read much into any single score. The averages and intervals above already include this scatter, but a rerun will give somewhat different numbers, as the two 0846A runs show. PHerc. 0800 and 0125 were run once.
- The seedmap score hardly ranks its own picks (r = 0.02 on 0846A, 0.31 on 0800, 0.19 on 0125), so keeping only the top few doesn't replace a restart.
- None of these traces was read for ink.

## Earlier work

- @antaloaalonso wrote `seedmap.py` and judged it by eye: 15 of 19 clean patches on PHerc. 0846A and 10 of 12 on 1203, against about 4 of 12 for random points. This test checks that claim with a measure, and adds PHerc. 0800 and PHerc. 0125.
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
./run_seed_test.sh PHerc0125 20250821151825-surface-20260413222639-surface-m7-L0-th0.2 9.362 "6056,10420,14877" 8 72 20 8
```

Each full run took one and a quarter to two hours on an M5 Pro with six or eight traces at a time (peak memory under 8 GB). For a quick try, change `72` to `3`; that ends in `SEEDTEST OK partial`. Expect the same starting points as ours, but not identical scores (see Limits).

For the known-sheet test, unpack the two sheets as described in [next-sheet](../next-sheet/README.md#run-it), then:

```bash
PRIZE=/path/to/tifxyz/PRIZESHEET_11_19_flatboi SIX=/path/to/tifxyz/auto_grown_20260921094413486_flatboi ./run_known_sheet.sh 60 20 6
```

The sheet-lock test takes the same variables plus a `TRACER` from a build that includes #2900 (the others used `a546cf2`, which doesn't):

```bash
./run_sheet_lock.sh 60 9
```

The test of seedmap's score on the known sheets uses the first tracer (`a546cf2`) again:

```bash
./run_seed_known.sh results/seedmap-known-seeds.json 10     # first test
./run_seed_known.sh results/seedmap-known-seeds2.json 10    # repeat
```

`results/` holds the starting points and the score of every trace, with the second 0846A run in `PHerc0846A-score-run2.json`. Coordinates are x, y, z in voxels of the surface prediction.
