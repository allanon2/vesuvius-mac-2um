# Read a 2.4 µm segment on a Mac

This page runs the released `scrollprize/ink_canonical_2um` model on a small piece of a published segment, on an Apple silicon Mac,
and checks the result against the published ink map. You need no NVIDIA GPU and no full-volume download: a 1024 px crop is 115 MB.
It covers about 2.5 mm of papyrus, so expect parts of strokes, not whole letters.

For the 9 µm models, or for a general Mac setup, see "Credits and related pages" at the end.

## 1. Install

You need Apple's command line tools (`xcode-select --install`) and [Homebrew](https://brew.sh).

```bash prereq
brew install uv cmake ninja pkgconf boost concurrentqueue c-blosc c-blosc2 zstd lz4 nlohmann-json libtiff libpng jpeg-turbo
```

The reader needs [#3118](https://github.com/ScrollPrize/villa/pull/3118) to start on a Mac. Until that is merged, get the two folders
you need from the pull request (once it is merged, skip the `git fetch` and `git checkout` lines):

```bash checkout
git clone --filter=blob:none --sparse https://github.com/ScrollPrize/villa.git
cd villa
git sparse-checkout set ink-detection/optimized_inference vc_reader
git fetch origin pull/3118/head
git checkout FETCH_HEAD
```

Then, from the `villa` folder:

```bash install
cd ink-detection/optimized_inference
uv venv --python 3.14 .venv
source .venv/bin/activate
CMAKE_ARGS="-DVC_READER_ENABLE_CUDA=OFF" uv pip install ../../vc_reader
uv pip install -r requirements.txt tifffile
```

## 2. Get a crop

Published surface volumes are stored in 128 px chunks, so a crop is a handful of files. Save this as `crop.py`:

```python crop.py
"""crop.py SURFACE_VOLUME_PATH ROW COL OUT.zarr: copy a 1024 px crop. ROW and COL count 128 px chunks."""
import json, os, sys, urllib.request
from concurrent.futures import ThreadPoolExecutor

path, row, col, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
base = f"https://vesuvius-challenge-open-data.s3.amazonaws.com/{path.strip('/')}/0/"
get = lambda key: urllib.request.urlopen(base + key, timeout=120).read()
meta = json.loads(get(".zarray"))
assert meta["chunks"][1:] == [128, 128], meta["chunks"]


def copy(rc):
    r, c = rc
    os.makedirs(f"{out}/0/{r}", exist_ok=True)
    with open(f"{out}/0/{r}/{c}", "wb") as f:
        f.write(get(f"0/{row + r}/{col + c}"))


with ThreadPoolExecutor(8) as pool:
    list(pool.map(copy, [(r, c) for r in range(8) for c in range(8)]))
meta["shape"] = [meta["shape"][0], 1024, 1024]
json.dump(meta, open(f"{out}/.zarray", "w"))
json.dump({}, open(f"{out}/.zattrs", "w"))
print(out, meta["shape"])
```

```bash crop
python crop.py PHerc0139/segments/20260302000001-w050_2026030220/surface-volumes/2.399um-0.22m-78keV-volume-20260102150214.zarr 10 65 p0139.zarr
```

## 3. Run the model

```bash run
export MODEL=scrollprize/ink_canonical_2um MODEL_TYPE=resnet3d-152-3d-decoder
export START_LAYER=23 END_LAYER=85 TILE_SIZE=256 STRIDE=128 BATCH_SIZE=4
export WORK_DIR=./work SURFACE_VOLUME_ZARR=./p0139.zarr ZARR_OUTPUT_DIR=./work/partitions
STEP=inference python entrypoint.py && STEP=reduce OUTPUT_PATH=./p0139.tif python entrypoint.py
```

The first run downloads the 1.5 GB checkpoint. Layers 23 to 85 are the middle 62 of a 109-layer volume.

## 4. Check it against the published map

Save this as `compare.py`:

```python compare.py
"""compare.py MINE.tif PUBLISHED.tif ROW COL: compare a crop with the published map, ignoring a 128 px border."""
import sys
import numpy as np
import tifffile

mine = tifffile.imread(sys.argv[1]).astype(int)
y, x = int(sys.argv[3]) * 128, int(sys.argv[4]) * 128
published = tifffile.imread(sys.argv[2])[y:y + 1024, x:x + 1024].astype(int)
diff = np.abs(mine - published)[128:-128, 128:-128]
print(f"identical {np.mean(diff == 0):.1%}, largest difference {diff.max()} of 255")
```

```bash compare
curl -fsS -o p0139-published.tif https://vesuvius-challenge-open-data.s3.amazonaws.com/PHerc0139/segments/20260302000001-w050_2026030220/ink-detection/PHerc0139-20260302000001-2.399um-0.22m-78keV-volume-20260102150214-20260417190342-new_canon_autoresearch_recipe-tile256-stride128.tif
python compare.py p0139.tif p0139-published.tif 10 65
```

The border is ignored because tiles at the edge of a crop see less papyrus than they do in the full segment.

## Results

Apple M5 Pro, macOS 27.2.1, Python 3.14, PyTorch 2.16.0, with the code from [#3118](https://github.com/ScrollPrize/villa/pull/3118). Getting the code and installing took about 1 minute after
the Homebrew packages. The first run took 65 s including the checkpoint download on a fast connection. The times below are for both steps of section 3
(49 tiles) with the checkpoint already there, one run each.

| crop (row, col) | time | pixels identical to the published map | largest difference |
|---|---|---|---|
| PHerc. 0139 w050 (10, 65) | 15 s | 99.0% | 1 of 255 |
| PHerc. 0814 20250925222237 (25, 133) | 17 s | 96.5% | 1 of 255 |
| PHerc. 1667 w012 (237, 82) | 17 s | 95.6% | 1 of 255 |

![Ink maps from this guide (top) and the published maps (bottom) for the three crops](mac-2um-guide.png)

Top row: this guide. Bottom row: the published maps. The outer edge differs because of the border effect described above.

**What a match means.** It shows that your setup works, not that the model is right about the ink. In a new map, check bright shapes against the
papyrus itself: the rims of cracks and holes are a common false alarm
([mac-first-letters](https://github.com/antaloaalonso/mac-first-letters) has examples and a benchmark).

Not tested here: other Macs, other macOS versions, large segments, `STEP=prepare`. (Eight small whole segments, 90 to 522 tiles, also matched their published maps to within 1 grey level.) **On macOS 26, check your map as in section 4 before you
trust it.** PyTorch's 3D convolutions gave wrong values with no error on macOS 26.2; the person who reported it says that updating to
26.7 fixed it ([pytorch#197114](https://github.com/pytorch/pytorch/issues/197114)). See also the measurements in [#2776](https://github.com/ScrollPrize/villa/pull/2776).

## Credits and related pages

- Mac support in this reader ([#3118](https://github.com/ScrollPrize/villa/pull/3118)): the working folder and the local quick start are by @AndreasHad04 (first proposed in [#2704](https://github.com/ScrollPrize/villa/pull/2704)); the faster finish uses the method of [#2608](https://github.com/ScrollPrize/villa/pull/2608) by @nerln.
- 9 µm models on a Mac, with the full `uv sync --extra models` install: [#2813](https://github.com/ScrollPrize/villa/pull/2813) by @PJCogs. Installing without the C++ builds you don't need: [#2131](https://github.com/ScrollPrize/villa/pull/2131) by @Wittmoon. Neither is merged, but others have tested the steps in both.
- Growing surfaces, streaming renders and ink detection on a Mac, with a held-out benchmark: [mac-first-letters](https://github.com/antaloaalonso/mac-first-letters) by @antaloaalonso. Spiral fitting on a Mac: [#2633](https://github.com/ScrollPrize/villa/pull/2633) by @kamenlevi, merged.
- Written with the help of an LLM (Claude); every command above was run as written, except `xcode-select` and `brew install`, which were already done.

## Licence and data

The text and code of this guide are MIT. The scroll data, and the ink maps in the picture, are not: they come from the Vesuvius Challenge under
[CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The maps show only pieces of segments whose ink maps the Challenge has already published. If you
publish something made with the data, follow the [citation and licence notes](https://scrollprize.org/data#how-to-cite).

> Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker, W. Brent Seales. *Vesuvius Challenge - CT Scans of Herculaneum Papyri*. Vesuvius Challenge.
