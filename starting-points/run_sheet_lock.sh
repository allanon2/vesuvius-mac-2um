#!/bin/bash
# Trace the 60 known-sheet starting points of PHerc. 0846A with villa's sheet lock (ScrollPrize/villa #2900) off and on, twice each, then score
# (sheet_lock.py: rules in its header). Same tracer settings as run_known_sheet.sh; the build must include #2900 (merged 16 December 2026).
# The four runs of a point share one download cache; their order alternates between points. CPU and network only. Resumable.
#
#   TRACER=/path/to/VC3D.app/Contents/MacOS/vc_grow_seg_from_seed PYTHON=/path/to/.venv/bin/python OUT=./out \
#     PRIZE=/path/to/PRIZESHEET_11_19_flatboi SIX=/path/to/auto_grown_20260921094413486_flatboi ./run_sheet_lock.sh N_SEEDS [PARALLEL=3]
#
# N_SEEDS = how many of the 60 to trace; under 60 it traces only. Ends: SHEETLOCK OK ..., or SHEETLOCK FAIL ...
set -uo pipefail
[ $# -ge 1 ] || { echo "SHEETLOCK FAIL usage"; exit 1; }
SC=PHerc0846A M=20250728152254-surface-20260413222639-surface-m7-L0-th0.2 VX=9.362 GEN=20 N=$1 PAR=${2:-3}
S=$(cd "$(dirname "$0")" && pwd); PY=${PYTHON:-python3}; T=${TRACER:-vc_grow_seg_from_seed}; mkdir -p "${OUT:=./out}"; SEEDS=$S/results/known-sheet-seeds.json
U=https://vesuvius-challenge-open-data.s3.amazonaws.com/$SC/representations/predictions/surfaces/$M
R=$(cd "$OUT" && pwd)/sheetlock; TMP=$R/tmp; fail() { echo "SHEETLOCK FAIL $*"; exit 1; }
trap 'rm -rf "$TMP"' EXIT
T=$(command -v "$T") || fail "no tracer: set TRACER"
[ -s "${PRIZE:-}/z.tif" ] && [ -s "${SIX:-}/z.tif" ] || fail "set PRIZE and SIX to the two known sheets"
"$PY" "$S"/sheet_lock.py fixture > /dev/null || fail "fixture"
mkdir -p "$R/traces"; rm -rf "$TMP"; mkdir -p "$TMP"
cat > "$TMP/one.sh" <<'ONE'
#!/bin/bash
i=$1 name=$2 x=$3 y=$4 z=$5; H=$TMP/$name; NGD=$H/.VC3D/remote_cache/https/${U#https://}.normal-grids
[ -e "$R/traces/$name.done" ] && exit 0
mkdir -p "$NGD"; printf '{"url": "%s"}\n' "$U.normal-grids" > "$NGD/normal-grids-remote.json"
bad=""; times=""
grow() {  # arm run
  local n=$name-$1-$2 l=false t0; [ "$1" = on ] && l=true; t0=$(date +%s)
  printf '{"mode": "seed", "generations": %s, "time_limit_s": 900, "thread_limit": 5, "cache_size": 1500000000, "normal_grid_path": "%s", "min_area_cm": 0.05, "voxelsize": %s, "merger_lock_enable": %s}' "$GEN" "$NGD" "$VX" "$l" > "$H/p.json"
  rm -rf "$H/paths" "$R/traces/$n.tifxyz"; mkdir -p "$H/paths"
  HOME=$H VC_NORMAL_GRID_RANGE_READS=1 VC_GRID_CACHE_BYTES=2147483648 perl -e 'alarm shift; exec @ARGV or die "exec: $!\n"' 1200 \
    "$T" -v "$U.zarr" -t "$H/paths" -p "$H/p.json" --rng-seed "$2" --segment-name "$n.tifxyz" --seed "$x" "$y" "$z" < /dev/null > "$R/traces/$n.log" 2>&1
  local rc=$?; s=$(find "$H/paths" -name z.tif -print | sed 's#/z.tif##' | sort | tail -1); [ -n "$s" ] && mv "$s" "$R/traces/$n.tifxyz"
  # any non-zero exit, or a failed download, leaves the point unfinished: never scored as "no growth"
  [ "$rc" = 0 ] || bad="$bad $1$2:rc=$rc"; grep -qE 'failures [1-9]' "$R/traces/$n.log" && bad="$bad $1$2:net"
  times="$times $1=$(( $(date +%s) - t0 ))s"
}
if [ $(( i % 2 )) = 0 ]; then grow off 1; grow on 1; grow on 2; grow off 2; else grow on 1; grow off 1; grow off 2; grow on 2; fi
rm -rf "$H"; echo "TRACED $name$times${bad:+ BAD$bad}"
[ -n "$bad" ] || touch "$R/traces/$name.done"
ONE
export R TMP U GEN VX T
t0=$(date +%s)
"$PY" -c 'import json,sys; [print(i, s["name"], s["x"], s["y"], s["z"]) for i, s in enumerate(json.load(open(sys.argv[1]))[:int(sys.argv[2])])]' "$SEEDS" "$N" \
  | xargs -L 1 -P "$PAR" bash "$TMP/one.sh"
done=$(find "$R/traces" -name '*.done' | wc -l | tr -d ' '); echo "ROW traced $done of $N points in $(( $(date +%s) - t0 ))s; lock engaged in $(grep -l 'Merger-Safe Sheet Lock ENABLED' "$R"/traces/*-on-*.log | wc -l | tr -d ' ') on-logs, $(grep -l 'Merger-Safe Sheet Lock ENABLED' "$R"/traces/*-off-*.log | wc -l | tr -d ' ') off-logs"
[ "$done" -ge "$N" ] || fail "$(( N - done )) points unfinished"
[ "$N" -ge 60 ] || { echo "SHEETLOCK OK traces only"; exit 0; }
"$PY" "$S"/sheet_lock.py score "$SEEDS" "$R/traces" "$R/score.json" "prize=$PRIZE" "six=$SIX" || fail score
