#!/usr/bin/env bash
# score.sh <laika_cpp build dir> <out dir> [key|subset|full] [old|bop] [--jobs 2] [--timeout s] [--prev <run dir>] [--pics n]
# Tiers: key (key.tsv, about 30 booleans, 20 s each) per edit, subset (subset.tsv, 150, 60 s each) per change, full (all
# 2705, 180 s each) at milestones. Links score_drv against the build, runs the real booleans (one process each, per-boolean timeout, results appended
# as they finish so a partial or resumed run is usable) and judges them against OCCT. $SCORE_PY: a python with OCP. Data: $SCORE_DATA (cases.tsv,
# ref.tsv, occt_operands.tsv; made by prep.py and occt_ref.py when missing; smlib_ref.tsv, the second oracle, by
# smlib_ref.py). --prev prints the change against that run; --pics n also draws the first n changed cases (pics.py).
# Geometry (key and subset): OCCT's result shapes are stored once in $SCORE_DATA/geo (occt_ref.py geo), each of our
# results is measured by the driver and compared by geo.py (vertices, edges, face areas, the viewer's mesh, box) into
# <out dir>/geo.tsv; the summary's "equal" needs them, "equal by counts" is the number as it was.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
D=${SCORE_DATA:?set SCORE_DATA to the data dir (cases.tsv, ref.tsv, geo/; see ../README.md)}
PY=${SCORE_PY:?set SCORE_PY to a python with OCP (see ../README.md)}
[ $# -ge 2 ] || { sed -n 2p "$0"; exit 2; }
BUILD=$1; OUT=$2; shift 2
MODE=subset; ENTRY=old; JOBS=2; LIMIT=; PREV=; PICS=
while [ $# -gt 0 ]; do
  case $1 in
    key|subset|full|nist_full|hf_full) MODE=$1; shift; continue ;;
    old|bop) ENTRY=$1; shift; continue ;;
    --entry) ENTRY=$2 ;; --jobs) JOBS=$2 ;; --timeout) LIMIT=$2 ;; --prev) PREV=$2 ;; --pics) PICS=$2 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
  shift 2
done
[ "$JOBS" -le 2 ] || { echo "at most --jobs 2 on this machine" >&2; exit 2; }
case $MODE in
  key) LIMIT=${LIMIT:-20}; SUB=(--subset "$HERE/key.tsv"); WALL=20m ;;
  subset) LIMIT=${LIMIT:-60}; SUB=(--subset "$HERE/subset.tsv"); WALL=60m ;;
  full) LIMIT=${LIMIT:-180}; SUB=(); WALL=16h ;;
  nist_full|hf_full) D="${SCORE_DATA_10X:-$D/10x}"; LIMIT=${LIMIT:-60}; SUB=(--subset "$D/$MODE.tsv"); WALL=24h; export SCORE_COMPACT_GEO=1 ;;
  *) echo "mode must be key, subset, full, nist_full or hf_full" >&2; exit 2 ;;
esac
mkdir -p "$OUT" "$D"
if [ "$MODE" = nist_full ] || [ "$MODE" = hf_full ]; then
  [ -s "$D/ref.tsv" ] || nice "$PY" -I "$D/gen_occt_10x.py" "$D" --tier "$D/$MODE.tsv" --jobs "$JOBS"
else
  [ -s "$D/ref.tsv" ] || python3 -I "$HERE/prep.py" "$D"
  [ -s "$D/occt_operands.tsv" ] || timeout 90m nice "$PY" -I "$HERE/occt_ref.py" operands "$D/cases.tsv" "$D/occt_operands.tsv"
  [ "$MODE" = full ] || timeout 100m nice "$PY" -I "$HERE/occt_ref.py" geo "$D/cases.tsv" "$D/geo" 0/1 "${SUB[1]}" > /dev/null
fi
INFO="$(cd "$BUILD" && pwd) $ENTRY $MODE"
if [ -f "$OUT/run.info" ]; then
  [ "$(cat "$OUT/run.info")" = "$INFO" ] || { echo "$OUT holds a run of $(cat "$OUT/run.info"); use another out dir" >&2; exit 2; }
else
  timeout 10m bash "$HERE/link.sh" "$BUILD" "$OUT/drv" "$ENTRY"
  echo "$INFO" > "$OUT/run.info"
fi
T0=$(date +%s)
timeout "$WALL" python3 -I "$HERE/run.py" "$OUT/drv" "$D/cases.tsv" "$OUT" "${SUB[@]}" --jobs "$JOBS" --timeout "$LIMIT" || echo "run stopped early (status $?); judging what finished"
timeout "$WALL" nice "$PY" -I "$HERE/geo.py" run "$OUT" "$D" --jobs "$JOBS" || echo "geometry comparison stopped early (status $?)"
echo "$MODE run, entry $ENTRY, $(wc -l < "$OUT/results.tsv") booleans, wall $(( $(date +%s) - T0 )) s at --jobs $JOBS"
python3 -I "$HERE/judge.py" "$OUT" --data "$D" ${PREV:+--prev "$PREV"} | tee "$OUT/summary.txt"
[ -z "$PICS" ] || [ -z "$PREV" ] || timeout 3h python3 -I "$HERE/pics.py" "$OUT" --max "$PICS"
