#!/bin/bash
# Trace and restart from points on two known sheets of PHerc. 0846A (9.362 um scan) and score against those sheets (known_sheet.py: rules in its header).
# Same tracer and settings as run_seed_test.sh: one trace per seed, then two restarts about 160 voxels away (Yupeng Tang's check).
# CPU and network only. Each seed has its own cache, deleted when its traces end. Resumable: finished seeds (.done) are skipped.
#
#   TRACER=/path/to/VC3D.app/Contents/MacOS/vc_grow_seg_from_seed PYTHON=/path/to/.venv/bin/python OUT=./out \
#     PRIZE=/path/to/PRIZESHEET_11_19_flatboi SIX=/path/to/auto_grown_20260921094413486_flatboi ./run_known_sheet.sh N_SEEDS [GENERATIONS=20] [PARALLEL=3]
#
# N_SEEDS = how many of the 60 to trace. Ends: KNOWN OK Q2=.. Q3=.., or KNOWN FAIL ... (also when fewer than 60 are traced)
set -uo pipefail
[ $# -ge 1 ] || { echo "KNOWN FAIL usage"; exit 1; }
SC=PHerc0846A M=20250728152254-surface-20260413222639-surface-m7-L0-th0.2 VX=9.362 N=$1 GEN=${2:-20} PAR=${3:-3}
S=$(cd "$(dirname "$0")" && pwd); PY=${PYTHON:-python3}; T=${TRACER:-vc_grow_seg_from_seed}; mkdir -p "${OUT:=./out}"
U=https://vesuvius-challenge-open-data.s3.amazonaws.com/$SC/representations/predictions/surfaces/$M
R=$(cd "$OUT" && pwd)/knownsheet; TMP=$R/tmp; fail() { echo "KNOWN FAIL $*"; exit 1; }
trap 'rm -rf "$TMP"' EXIT
T=$(command -v "$T") || fail "no tracer: set TRACER"
[ -s "${PRIZE:-}/z.tif" ] && [ -s "${SIX:-}/z.tif" ] || fail "set PRIZE and SIX to the two known sheets"
"$PY" "$S"/known_sheet.py fixture || fail "fixture"
mkdir -p "$R/traces"; rm -rf "$TMP"; mkdir -p "$TMP"
[ -s "$R/seeds.json" ] || "$PY" "$S"/known_sheet.py seeds "$U.zarr" "$R/seeds.json" "prize=$PRIZE:36" "six=$SIX:24" || fail "seeds"
cat > "$TMP/one.sh" <<'ONE'
#!/bin/bash
name=$1 x=$2 y=$3 z=$4; H=$TMP/$name; NGD=$H/.VC3D/remote_cache/https/${U#https://}.normal-grids
[ -e "$R/traces/$name.done" ] && exit 0
mkdir -p "$NGD" "$H/paths"; printf '{"url": "%s"}\n' "$U.normal-grids" > "$NGD/normal-grids-remote.json"
printf '{"mode": "seed", "generations": %s, "time_limit_s": 900, "thread_limit": 5, "cache_size": 1500000000, "normal_grid_path": "%s", "min_area_cm": 0.05, "voxelsize": %s}' "$GEN" "$NGD" "$VX" > "$H/p.json"
t0=$(date +%s); rcs=""
grow() {  # k x y z
  local r=$1; rm -rf "$H/paths"; mkdir -p "$H/paths"
  HOME=$H VC_NORMAL_GRID_RANGE_READS=1 VC_GRID_CACHE_BYTES=2147483648 perl -e 'alarm shift; exec @ARGV or die "exec: $!\n"' 1200 \
    "$T" -v "$U.zarr" -t "$H/paths" -p "$H/p.json" --rng-seed 1 --segment-name "$name-$r.tifxyz" --seed "$2" "$3" "$4" < /dev/null > "$R/traces/$name-$r.log" 2>&1
  rcs="$rcs $?"
  s=$(find "$H/paths" -name z.tif -print | sed 's#/z.tif##' | sort | tail -1)
  if [ -n "$s" ]; then rm -rf "$R/traces/$name-$r.tifxyz"; mv "$s" "$R/traces/$name-$r.tifxyz"; fi
}
grow 0 "$x" "$y" "$z"
for k in 1 2; do
  [ -e "$R/traces/$name-0.tifxyz/z.tif" ] || break
  q=$("$PY" "$S"/seed_test.py reseed "$U.zarr" "$R/traces/$name-0.tifxyz" "$x" "$y" "$z" $k) || { rcs="$rcs NETFAIL"; break; }
  [ -n "$q" ] || continue
  echo "$q" > "$R/traces/$name-$k.seed"; read -r a b c <<<"$q"; grow $k "$a" "$b" "$c"
done
cat "$R/traces/$name"-[012].log 2>/dev/null | grep -qE 'failures [1-9]' && rcs="$rcs NETFAIL"
echo "TRACED $name rc=$rcs $(( $(date +%s) - t0 ))s cache=$(du -sm "$H" | awk '{print $1}')MB"
rm -rf "$H"
case $rcs in *NETFAIL*|*142*) ;; *) touch "$R/traces/$name.done" ;; esac
ONE
export R TMP U GEN VX T PY S
"$PY" -c 'import json,sys; [print(s["name"], s["x"], s["y"], s["z"]) for s in json.load(open(sys.argv[1]))[:int(sys.argv[2])]]' "$R/seeds.json" "$N" \
  | xargs -L 1 -P "$PAR" bash "$TMP/one.sh"
echo "TRACES done=$(find "$R/traces" -name '*.done' | wc -l | tr -d ' ') of $N"
"$PY" "$S"/known_sheet.py score "$R/seeds.json" "$R/traces" "$R/score.json" "prize=$PRIZE" "six=$SIX" || fail score
