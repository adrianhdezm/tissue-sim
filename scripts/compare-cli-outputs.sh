#!/usr/bin/env bash
# Runs every example project with two builds of the CLI and compares every output file
# byte for byte. metadata.json is compared without the fields that legitimately differ
# between builds: timings ("performance"), the git commit and the software version.
#
#   scripts/compare-cli-outputs.sh BASELINE_BIN CANDIDATE_BIN [MCS]
#
# Build the baseline from the commit to compare against, e.g.
#   git worktree add /tmp/base main && (cd /tmp/base && cargo build --release -p tissue-sim-cli)
# and run this script from the repository root. MCS (default 40) shortens each run; the
# full initial condition is always built.
set -euo pipefail

base=${1:?baseline binary}
cand=${2:?candidate binary}
mcs=${3:-40}
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT

strip_metadata() {
  python3 -c 'import json,sys
d=json.load(open(sys.argv[1]))
for k in ("performance","git_commit","version","software_version"):
    d.pop(k,None)
print(json.dumps(d,sort_keys=True,indent=1))' "$1"
}

status=0
for project in projects/*.yaml projects/*/*.yaml; do
  name=$(basename "$project" .yaml)
  for which in base cand; do
    bin=$base; [ "$which" = cand ] && bin=$cand
    "$bin" run "$project" --mcs "$mcs" --snapshots "0,$mcs" --output "$out/$which/$name" --quiet --force &
  done
  wait
  diffs=0
  while IFS= read -r file; do
    rel=${file#"$out/base/$name/"}
    other="$out/cand/$name/$rel"
    if [ ! -f "$other" ]; then
      echo "  missing in candidate: $rel"; diffs=1; continue
    fi
    if [ "$rel" = metadata.json ]; then
      cmp -s <(strip_metadata "$file") <(strip_metadata "$other") || { echo "  differs: $rel"; diffs=1; }
    else
      cmp -s "$file" "$other" || { echo "  differs: $rel"; diffs=1; }
    fi
  done < <(find "$out/base/$name" -type f | sort)
  if [ $diffs = 0 ]; then echo "same     $project"; else echo "DIFFERS  $project"; status=1; fi
done
exit $status
