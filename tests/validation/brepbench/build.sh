#!/usr/bin/env bash
# build.sh <laika_cpp build dir> <out binary>: compile bb_laika.cpp with that build's flags and link it
# against the build's objects (as ../score/link.sh does); no laika_cpp library is rebuilt.
set -euo pipefail
B=$(cd "$1" && pwd)
HERE=$(cd "$(dirname "$0")" && pwd)
OUT=$2
mkdir -p "$(dirname "$OUT")"
cd "$B"
CC=$(ninja -t commands point_minitest | grep "brep_boolean.cpp.o -c" | sed 's/ -MD .*//; s/ -Winvalid-pch -include [^ ]*//; s/.*&& //')
nice $CC -w -c "$HERE/bb_laika.cpp" -o "$OUT.o"
LINK=$(ninja -t commands point_minitest | tail -1 | sed 's/^: && //; s/ && :$//')
ARGS=""
for w in $LINK; do
  case $w in
    CMakeFiles/point_minitest.dir/*) ;;
    -o) ARGS="$ARGS -o $OUT $OUT.o" ;;
    point_minitest) ;;
    *) ARGS="$ARGS $w" ;;
  esac
done
nice $ARGS
rm -f "$OUT.o"
echo "built $OUT"
