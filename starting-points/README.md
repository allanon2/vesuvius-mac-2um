# Do better starting points give more repeatable traces?

**Yes, on the two scrolls tested.** Starting points picked by `seedmap.py`, from @antaloaalonso's [mac-first-letters](https://github.com/antaloaalonso/mac-first-letters), gave clearly more repeatable traces than random points on the
sheet or a set of fixed positions. Even so, about two in three of them fell short of 70%, so restart every trace before you spend time on an ink read.

## Results

Average share of a trace that comes back when it is restarted from a second point nearby, with 24 starting points per method per scroll:

| Scroll | seedmap | Random | Fixed positions | seedmap minus random (95% interval) | seedmap minus fixed (95% interval) |
|---|---|---|---|---|---|
| PHerc. 0846A | **0.508** | 0.318 | 0.283 | +0.190 (0.014 to 0.361) | +0.226 (0.060 to 0.387) |
| PHerc. 0800 | **0.544** | 0.224 | 0.199 | +0.320 (0.191 to 0.451) | +0.345 (0.206 to 0.485) |

At least 70% came back for 17 of 48 seedmap points, against 3 of 48 random and 3 of 48 fixed.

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

Checks made afterwards (`checks.py`): the direction is the same on all six planes, a permutation test within planes agrees, and distance from the middle does not explain the gain. Nearly all first traces have the same size.

## Limits

- It measures whether a trace is **repeatable, not whether it is on the right sheet**.
- Two scrolls, one tracer and one family of surface predictions. On 0846A the gain over random points only just passed.
- **The tracer varies from run to run, even with a fixed random seed.** Repeating three of the 0846A starting points gave these scores (our recorded run first): random 0.26, 0.32, 0.34, 0.39; fixed 0.41, 0.45, 0.88, 0.41; seedmap 0.50 every time.
  So don't read much into any single score. The averages and intervals above already include this scatter, but each full test was run once, and a rerun will give somewhat different numbers. That matters most for the narrow result on 0846A.
- The seedmap score hardly ranks its own picks (r = 0.02 on 0846A, 0.31 on 0800), so keeping only the top few doesn't replace a restart.
- None of these traces was read for ink.

## Earlier work

- @antaloaalonso wrote `seedmap.py` and judged it by eye: 15 of 19 clean patches on PHerc. 0846A and 10 of 12 on 1203, against about 4 of 12 for random points. This test checks that claim with a measure, and adds PHerc. 0800.
- Yupeng Tang designed the restart check and used it to compare surface models.
- We found no earlier controlled test of starting points (searched on 24 December 2026). If you know of one, please open an issue.

## Run it

You need the tracer from a VC3D build (inside the app at `VC3D.app/Contents/MacOS/vc_grow_seg_from_seed`), a network connection and Python 3.11 or later. No GPU is used.

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python seed_test.py fixture                                   # self-test, a few seconds
.venv/bin/python seed_test.py verdict results/PHerc0800-score.json      # recompute the result from our scores
.venv/bin/python checks.py results/PHerc0800-score.json

export TRACER=/path/to/VC3D.app/Contents/MacOS/vc_grow_seg_from_seed PYTHON=$PWD/.venv/bin/python OUT=./out
./run_seed_test.sh PHerc0846A 20260319102732-surface-20260413222639-surface-m7-L2-th0.2 9.612 "1100,1900,2700" 8 72 20 6
./run_seed_test.sh PHerc0800 20250521135224-surface-20260413222639-surface-m7-L0-th0.2 8.64 "7061,12149,17346" 8 72 20 6
```

Each full run took about two hours on an M5 Pro with six traces at a time (peak memory under 7 GB). For a quick try, change `72` to `3`; that ends in `SEEDTEST OK partial`. Expect the same starting points as ours, but not identical scores (see Limits).

`results/` holds the starting points and the score of every trace. Coordinates are x, y, z in voxels of the surface prediction.
