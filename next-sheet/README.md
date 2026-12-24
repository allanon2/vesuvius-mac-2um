# Find the sheets next to a known one, on PHerc. 0846A

**It worked on the one patch tested.** Starting from a known sheet, @antaloaalonso's
[`adjacent-sheets`](https://github.com/antaloaalonso/mac-first-letters/tree/55f895d8aa05c16a663cc695e385842748b0076e/november-2026/adjacent-sheets) tool found the neighbouring papyrus on both sides of an 11 x 11 mm patch.
The tool needs two scans of the same scroll that agree to about 20 µm, so we first aligned the two PHerc. 0846A scans around that sheet. The method is theirs; the alignment, the controls and the test are ours.

## Results

**Alignment** (`align.py`): the 9.362 µm scan matched to the 2.403 µm scan at 823 blocks around the sheet, all accepted. One affine transform was fitted on 410 blocks and tested on the other 413:

| Error on held-out blocks | Median | 90th percentile |
|---|---|---|
| Across the sheet | 1.7 µm | 4.6 µm |
| Along the sheet | 3.2 µm | 6.7 µm |

The pass mark, set beforehand, was a 90th percentile under 20 µm across the sheet. The transform is `affine_A0_to_B0_xyz` in `results/align.json`: full-resolution voxels of the 9.362 µm scan to full-resolution voxels of the 2.403 µm scan.

**Neighbouring sheets** (`run_next_sheet.sh`), out of 14,161 positions on the patch:

| Side | Held-out positions within 20 µm in the finer scan | Confirmed by both raw scans | Distance from the known sheet (10th, 50th, 90th percentile) |
|---|---|---|---|
| minus | 1,037 of 1,055 (98%) | 3,581 (25%) | 91, 154, 253 µm |
| plus | 727 of 739 (98%) | 2,949 (21%) | 84, 173, 304 µm |

A further 374 (minus) and 239 (plus) held-out positions had nothing measurable in the finer scan and are not in those percentages.

- **Pass mark, set beforehand:** on at least one side, at least 100 measurable held-out positions, 90% of them within 20 µm, and 10% of positions confirmed by both scans.
- **Controls:** with the finer scan moved 60 µm in depth, or 1.9 mm sideways, the tool confirms nothing.
- **Check of the tool:** its own PHerc. 1203 example reproduces first (1,385 confirmed; 365 of 366 within 20 µm).

## Limits

- One patch of one scroll. Only a quarter of the positions are confirmed.
- It shows that both scans agree on where the neighbouring papyrus is. It does **not** show that this is one continuous winding, and nothing was read for ink.
- Both scans see the same object, so a real split in the papyrus would pass as well.
- The transform holds only around this sheet, not across the scroll. The awarded sheet of PHerc. 0846A lies outside the finer scan and could not be used.

## Run it

You need a network connection, git and Python 3.14 (the version we tested; on 3.15 the install fails, because `scikit-image` 0.26.0 has no ready-made build for it). No GPU is used. The known sheet is not copied here. It is `auto_grown_20260921094413486_flatboi`, from
[jeff-j-chen/HercUeNet](https://github.com/jeff-j-chen/HercUeNet) (MIT), in the encrypted archive `utils/tifxyz_0846A.tar.enc`; their README gives the passphrase and `utils/unlock_tifxyz_0846A.py` unpacks it.

```bash
python3.14 -m venv .venv && .venv/bin/pip install -r requirements.txt
export MESH=/path/to/tifxyz/auto_grown_20260921094413486_flatboi PYTHON=$PWD/.venv/bin/python OUT=./out

.venv/bin/python align.py fixture                      # self-test
mkdir -p check && cp results/blocks.json check/ && .venv/bin/python align.py analyse check     # refit the alignment from our block measurements
.venv/bin/python align.py run "$MESH" ./align-out      # or measure the blocks again from the scans
./run_next_sheet.sh                                    # uses results/align.json; pass ./align-out/align.json to use your own
```

`results/` holds the transform (`align.json`), all 823 block measurements (`blocks.json`) and the tool's counts for the real run and both controls (`neighbours.json`).
