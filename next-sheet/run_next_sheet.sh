#!/bin/bash
# Find the sheets next to a known one on PHerc. 0846A with mac-first-letters' adjacent-sheets tool (MIT, @antaloaalonso), unchanged at a pinned commit,
# with two controls that should fail. CPU and network only.
#
#   MESH=/path/to/tifxyz/auto_grown_20260921094413486_flatboi PYTHON=/path/to/.venv/bin/python OUT=./out ./run_next_sheet.sh [ALIGN.json]
#
# ALIGN.json defaults to results/align.json. Ends: NEXTSHEET OK FOUND|NOT-SHOWN ... | NEXTSHEET FAIL ...
set -uo pipefail
C=55f895d8aa05c16a663cc695e385842748b0076e
fail() { echo "NEXTSHEET FAIL $*"; exit 1; }
S=$(cd "$(dirname "$0")" && pwd); PY=${PYTHON:-python3}; AL=${1:-$S/results/align.json}
[ -s "${MESH:-}/z.tif" ] || fail "set MESH to the parent sheet's folder"
[ -s "$AL" ] || fail "no $AL"
AL=$(cd "$(dirname "$AL")" && pwd)/$(basename "$AL"); MESH=$(cd "$MESH" && pwd)
mkdir -p "${OUT:=./out}"; R=$(cd "$OUT" && pwd); mkdir -p "$R/out"; T=$R/mac-first-letters/november-2026/adjacent-sheets
if [ ! -s "$T/continue_neighbor.py" ]; then
  rm -rf "$R/mac-first-letters"
  { git clone -q --filter=blob:none --sparse https://github.com/antaloaalonso/mac-first-letters.git "$R/mac-first-letters" \
    && git -C "$R/mac-first-letters" sparse-checkout set november-2026/adjacent-sheets && git -C "$R/mac-first-letters" checkout -q $C; } > "$R/clone.log" 2>&1 || fail "clone, see $R/clone.log"
fi
run() { "$PY" "$T/$1" "${@:2}"; }
# first the author's own example must reproduce (checked by `table`)
run continue_neighbor.py "$T/examples/adjacent-1203/profiles.npz" "$R/example" --constrain-to-material --verified-only || fail example
"$PY" "$S/next_sheet.py" config "$MESH" "$AL" "$R/out" || fail config
run prepare_neighbor_profiles.py "$R/out/prepare.json" "$R/out/real.npz" || fail prepare
"$PY" "$S/next_sheet.py" controls "$R/out/real.npz" "$R/out" || fail controls
for c in real depth60um side1.9mm; do for s in minus plus; do
  run continue_neighbor.py "$R/out/$c.npz" "$R/out/$c-$s" --side $s --constrain-to-material --verified-only > "$R/out/$c-$s.log" 2>&1 \
    || { rm -rf "$R/out/$c-$s"; echo "NOTE $c $s: $(tail -1 "$R/out/$c-$s.log")"; }
done; done
"$PY" "$S/next_sheet.py" table "$R/example/measurements.json" "$R/out"
