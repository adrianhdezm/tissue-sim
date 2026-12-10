#!/usr/bin/env bash
# Every run of the Beltman et al. (2007) case study, four at a time, into
# results/beltman-2007/ (about 9 h on four cores, dominated by the 2.5-day run).
# Rerun to resume: finished runs are skipped and the others resume from their checkpoints.
# Then: python3 docs/case-studies/beltman-2007/analyze.py docs/case-studies/beltman-2007 results/beltman-2007
set -u
ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
cargo build --release -q -p tissue-sim-core --example beltman_2007 --manifest-path "$ROOT/Cargo.toml"
OUT="$ROOT/results/beltman-2007"
mkdir -p "$OUT/bin"
# A copy of the binary, so the code can change while the runs go on.
cp "$ROOT/target/release/examples/beltman_2007" "$OUT/bin/"
cd "$OUT"
BIN=./bin/beltman_2007
P="$ROOT/projects/beltman-2007"
run() { # name until [options]
  local name=$1 until=$2; shift 2
  [ -f "$name/done.json" ] && return 0
  "$BIN" "$P/beltman-2007-$name.yaml" "$name" "$until" --snapshots 5000,8600,$until "$@" >> "$name.log" 2>&1 \
    || echo "FAILED $name" >> "$name.log"
}
( run stop-adhesion-500-slow 221000 ) &
( run stop-adhesion-600 41000; run stop-adhesion-500 41000 ) &
( run stop-adhesion-600-slow 41000 ) &
( run no-antigen 8600 --track t --contacts t; run adhesion 8600; run stop 8600 ) &
wait
echo ALL DONE
