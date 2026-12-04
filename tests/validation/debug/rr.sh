#!/usr/bin/env bash
set -uo pipefail
: "${SCORE_DATA:?}" "${SCORE_PY:?}"
S=$(cd "$(dirname "$0")/../score" && pwd); B=$(cd "$S/../../../build" && pwd)
OUT=$(realpath -m $1); ROWS=$(realpath $2); LIM=${3:-60}
mkdir -p $OUT
timeout 10m bash $S/link.sh $B $OUT/drv bop || exit 1
timeout 240m python3 -I $S/run.py $OUT/drv $SCORE_DATA/cases.tsv $OUT --subset $ROWS --jobs 2 --timeout $LIM > $OUT/run.log 2>&1
python3 -I $S/judge.py $OUT --data $SCORE_DATA > $OUT/summary.txt 2>&1
head -3 $OUT/summary.txt
