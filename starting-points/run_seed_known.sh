#!/bin/bash
# Trace the high-score and random starting points of seed_known.py (rules in its header) on two known sheets of PHerc. 0846A, one trace each, then score.
# Same tracer and settings as run_known_sheet.sh, without restarts. CPU and network only. Resumable: finished points (.done) are skipped.
#
#   TRACER=/path/to/VC3D.app/Contents/MacOS/vc_grow_seg_from_seed PYTHON=/path/to/.venv/bin/python OUT=./out \
#     PRIZE=/path/to/PRIZESHEET_11_19_flatboi SIX=/path/to/auto_grown_20260921094413486_flatboi ./run_seed_known.sh SEEDS.json [PARALLEL=3]
#
# SEEDS.json: results/seedmap-known-seeds.json (first test) or results/seedmap-known-seeds2.json (repeat). Ends: SEEDKNOWN OK ..., or SEEDKNOWN FAIL ...
set -uo pipefail
[ $# -ge 1 ] && [ -s "$1" ] || { echo "SEEDKNOWN FAIL usage"; exit 1; }
SEEDS=$1 PAR=${2:-3} GEN=20 VX=9.362 SC=PHerc0846A M=20250728152254-surface-20260413222639-surface-m7-L0-th0.2
S=$(cd "$(dirname "$0")" && pwd); PY=${PYTHON:-python3}; T=${TRACER:-vc_grow_seg_from_seed}; mkdir -p "${OUT:=./out}"
U=https://vesuvius-challenge-open-data.s3.amazonaws.com/$SC/representations/predictions/surfaces/$M
R=$(cd "$OUT" && pwd)/seedknown; TMP=$R/tmp; fail() { echo "SEEDKNOWN FAIL $*"; exit 1; }
trap 'rm -rf "$TMP"' EXIT
T=$(command -v "$T") || fail "no tracer: set TRACER"
[ -s "${PRIZE:-}/z.tif" ] && [ -s "${SIX:-}/z.tif" ] || fail "set PRIZE and SIX to the two known sheets"
"$PY" "$S"/seed_known.py fixture > /dev/null || fail fixture
mkdir -p "$R/traces"; rm -rf "$TMP"; mkdir -p "$TMP"
cat > "$TMP/one.sh" <<'ONE'
#!/bin/bash
n=$1; H=$TMP/$n; NGD=$H/.VC3D/remote_cache/https/${U#https://}.normal-grids; [ -e "$R/traces/$n.done" ] && exit 0
mkdir -p "$NGD" "$H/paths"; printf '{"url": "%s"}\n' "$U.normal-grids" > "$NGD/normal-grids-remote.json"; t0=$(date +%s)
printf '{"mode": "seed", "generations": %s, "time_limit_s": 900, "thread_limit": 5, "cache_size": 1500000000, "normal_grid_path": "%s", "min_area_cm": 0.05, "voxelsize": %s}' "$GEN" "$NGD" "$VX" > "$H/p.json"
HOME=$H VC_NORMAL_GRID_RANGE_READS=1 VC_GRID_CACHE_BYTES=2147483648 perl -e 'alarm shift; exec @ARGV or die "exec: $!\n"' 1200 \
  "$T" -v "$U.zarr" -t "$H/paths" -p "$H/p.json" --rng-seed 1 --segment-name "$n.tifxyz" --seed "$2" "$3" "$4" < /dev/null > "$R/traces/$n.log" 2>&1
rc=$?; bad=""; [ "$rc" = 0 ] || bad=" BAD rc=$rc"; grep -qE 'failures [1-9]' "$R/traces/$n.log" && bad="$bad BAD net"
s=$(find "$H/paths" -name z.tif -print | sed 's#/z.tif##' | sort | tail -1); rm -rf "$R/traces/$n.tifxyz"; [ -n "$s" ] && mv "$s" "$R/traces/$n.tifxyz"
rm -rf "$H"; echo "TRACED $n $(( $(date +%s) - t0 ))s$bad"; [ -n "$bad" ] || touch "$R/traces/$n.done"
ONE
export R TMP U GEN VX T
"$PY" -c 'import json,sys; [print(s["name"], s["x"], s["y"], s["z"]) for s in json.load(open(sys.argv[1]))]' "$SEEDS" | xargs -L 1 -P "$PAR" bash "$TMP/one.sh"
"$PY" "$S"/seed_known.py score "$SEEDS" "$R/traces" "$R/$(basename "$SEEDS" .json)-score.json" "prize=$PRIZE" "six=$SIX" || fail score
