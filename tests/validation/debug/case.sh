#!/usr/bin/env bash
: "${SCORE_DATA:?}" "${SCORE_PY:?}" "${TOOLS:?}"
S=$(cd "$(dirname "$0")" && pwd)
T=$1; C=$2; shift 2
L=$(awk -F'\t' -v c="$C" '$2==c' $SCORE_DATA/cases.tsv | head -1)
A=$(echo "$L" | cut -f5); B=$(echo "$L" | cut -f6); OA=$(echo "$L" | cut -f7); OB=$(echo "$L" | cut -f8); TOL=$(echo "$L" | cut -f4)
case $T in
  one) exec $TOOLS/one "$A" "$B" "$1" "$TOL" "${@:2}" ;;
  dsd) exec $TOOLS/dsd "$A" "$B" "$TOL" ;;
  ffp) exec $TOOLS/ffp "$A" "$B" "$TOL" "$@" ;;
  occt) $SCORE_PY -I $S/occt_ds2.py "$OA" "$OB" "$TOL" ;;
  spec) echo "$A"; echo "$B"; echo "$TOL" ;;
esac
