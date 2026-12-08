#!/usr/bin/env bash
# Runs every example project with two builds of the CLI and compares every output file
# byte for byte. metadata.json is compared without the fields that legitimately differ
# between builds (timings, git commit, software version); keys the candidate adds are
# reported but allowed.
#
#   scripts/compare-cli-outputs.sh BASELINE_BIN CANDIDATE_BIN [MCS]
#
# Build the baseline from the commit to compare against, e.g.
#   git worktree add /tmp/base main && (cd /tmp/base && cargo build --release -p tissue-sim-cli)
# and run this script from the repository root. MCS (default 40) shortens each run; the
# full initial condition is always built. A project the baseline cannot run (it uses
# newer features) is reported as new; one the candidate cannot run fails the comparison.
set -euo pipefail

base=${1:?baseline binary}
cand=${2:?candidate binary}
mcs=${3:-40}
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT

# Compares two metadata.json files: every key of the baseline except the build-dependent
# ones must have the same value in the candidate. Keys only the candidate has are new
# records (additive) and are listed, not counted as differences.
compare_metadata() {
  python3 -c 'import json,sys
base=json.load(open(sys.argv[1])); cand=json.load(open(sys.argv[2]))
for k in ("performance","git_commit","version","software_version"):
    base.pop(k,None); cand.pop(k,None)
bad=[k for k in base if base[k]!=cand.get(k)]
added=sorted(set(cand)-set(base))
if added: print("  metadata adds: "+", ".join(added))
sys.exit(1 if bad else 0)' "$1" "$2"
}

status=0
for project in projects/*.yaml projects/*/*.yaml; do
  name=$(basename "$project" .yaml)
  "$base" run "$project" --mcs "$mcs" --snapshots "0,$mcs" --output "$out/base/$name" --quiet --force 2>/dev/null &
  base_pid=$!
  "$cand" run "$project" --mcs "$mcs" --snapshots "0,$mcs" --output "$out/cand/$name" --quiet --force &
  cand_pid=$!
  base_ok=0; wait $base_pid || base_ok=$?
  cand_ok=0; wait $cand_pid || cand_ok=$?
  if [ $cand_ok != 0 ]; then echo "FAILS    $project (candidate)"; status=1; continue; fi
  # A project that uses features the baseline lacks is new: nothing to compare.
  if [ $base_ok != 0 ]; then echo "new      $project (the baseline cannot run it)"; continue; fi
  diffs=0
  while IFS= read -r file; do
    rel=${file#"$out/base/$name/"}
    other="$out/cand/$name/$rel"
    if [ ! -f "$other" ]; then
      echo "  missing in candidate: $rel"; diffs=1; continue
    fi
    if [ "$rel" = metadata.json ]; then
      compare_metadata "$file" "$other" || { echo "  differs: $rel"; diffs=1; }
    else
      cmp -s "$file" "$other" || { echo "  differs: $rel"; diffs=1; }
    fi
  done < <(find "$out/base/$name" -type f | sort)
  if [ $diffs = 0 ]; then echo "same     $project"; else echo "DIFFERS  $project"; status=1; fi
done
exit $status
