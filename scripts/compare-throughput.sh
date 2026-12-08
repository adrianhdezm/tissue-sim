#!/usr/bin/env bash
# Compares the Monte Carlo throughput (attempts per second of the run, from metadata.json)
# of two CLI builds on one project. Runs alternate between the builds to cancel drift,
# one at a time, and the median of each build is reported.
#
#   scripts/compare-throughput.sh BASELINE_BIN CANDIDATE_BIN PROJECT [MCS] [REPEATS]
set -euo pipefail

base=${1:?baseline binary}
cand=${2:?candidate binary}
project=${3:?project}
mcs=${4:-200}
reps=${5:-5}
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT

rate() {
  "$1" run "$project" --mcs "$mcs" --snapshots "$mcs" --samples-per-decade 1 \
    --output "$out/run" --quiet --force >/dev/null
  python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["performance"]["attempts_per_second"])' \
    "$out/run/metadata.json"
}

b=(); c=()
for _ in $(seq "$reps"); do
  b+=("$(rate "$base")")
  c+=("$(rate "$cand")")
done
python3 - "${b[*]}" "${c[*]}" <<'EOF'
import statistics, sys
b = [float(x) for x in sys.argv[1].split()]
c = [float(x) for x in sys.argv[2].split()]
mb, mc = statistics.median(b), statistics.median(c)
print(f"baseline  median {mb/1e6:7.2f} M/s  runs {[round(x/1e6,1) for x in b]}")
print(f"candidate median {mc/1e6:7.2f} M/s  runs {[round(x/1e6,1) for x in c]}")
print(f"candidate / baseline = {mc/mb:.3f}")
EOF
