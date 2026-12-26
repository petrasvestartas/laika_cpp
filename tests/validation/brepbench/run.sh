#!/usr/bin/env bash
# run.sh <laika_cpp build dir> <brep-bench clone> <board.json> <out dir>: build the runner, run the whole suite on it through the
# brep-bench harness (in a copy of the clone, the clone itself untouched), twice (BB_AS_IS=1, then the default: see
# bb_laika.cpp), and write results.tsv / results.md here.
set -euo pipefail
[ $# -eq 4 ] || { sed -n 2p "$0"; exit 2; }
BUILD=$1; CLONE=$(cd "$2" && pwd); BOARD=$3; OUT=$4
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT"
bash "$HERE/build.sh" "$BUILD" "$OUT/bb_laika"
rm -rf "$OUT/bb_repo"; mkdir -p "$OUT/bb_repo"
(cd "$CLONE" && tar --exclude=.git -cf - .) | (cd "$OUT/bb_repo" && tar xf -)
python3 -I "$HERE/setup_harness.py" "$OUT/bb_repo" "$OUT/bb_laika"
for c in mass measure; do
  (cd "$OUT/bb_repo" && timeout 600 nice cargo build --release -j2 --manifest-path "harness/$c/Cargo.toml")
done
"$OUT/bb_laika" --list > "$OUT/list.tsv"
suite() { (cd "$OUT/bb_repo" && ulimit -v 8000000 && timeout 1800 python3 -I harness/run.py --kernel laika_cpp --jobs 2 --timeout "${BENCH_TIMEOUT:-60}") > "$1" 2>&1; tail -1 "$1"; }
BB_AS_IS=1 suite "$OUT/run_asis.log"
cp "$OUT/bb_repo/results/laika_cpp.json" "$OUT/bb_repo/results/laika_cpp_asis.json"
suite "$OUT/run_all.log"
python3 -I "$HERE/report.py" "$OUT/bb_repo" "$BOARD" "$HERE" "$OUT/list.tsv"
