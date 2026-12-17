#!/usr/bin/env bash
# Every run of the Vroomans et al. (2012) case study, four at a time, into
# results/vroomans-2012/ (about 5 h on four cores: 40 one-hour runs of 8–9 min each,
# then 15 six-hour runs of about 50 min and 5 more one-hour runs).
# Rerun to resume: finished runs are skipped and the others resume from their checkpoints.
# Then: python3 docs/case-studies/vroomans-2012/analyze.py docs/case-studies/vroomans-2012 results/vroomans-2012
set -u
ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
cargo build --release -q -p tissue-sim-core --example vroomans_2012 --manifest-path "$ROOT/Cargo.toml"
OUT="$ROOT/results/vroomans-2012"
mkdir -p "$OUT/bin"
# A copy of the binary, so the code can change while the runs go on.
cp "$ROOT/target/release/examples/vroomans_2012" "$OUT/bin/"
cd "$OUT"
P="$ROOT/projects/vroomans-2012/vroomans-2012-2d.yaml"
R="$ROOT/projects/vroomans-2012/vroomans-2012-2d-rare.yaml"
{
  # Fig. 3, Fig. S1, Fig. 4A: one hour after 00:00, seeds 1 and 2. μc = 0 is the
  # random run of both mechanisms.
  for s in 1 2; do
    echo "s$s-random $P 3700 --seed $s --chemotaxis 0 --tracks --images 3700"
    for m in 0.5 1 1.5 2; do
      echo "s$s-nd$m $P 3700 --seed $s --chemotaxis $m --no-desensitization"
    done
    for r in 900 300 1800; do
      for m in 0.5 1 1.5 2 2.5; do
        echo "s$s-dc$r-$m $P 3700 --seed $s --chemotaxis $m --recovery $r"
      done
    done
  done
  # Fig. 4B: six hours, DC contact with a 15-min recovery.
  echo "L-random $P 21700 --seed 3 --chemotaxis 0"
  echo "L-dc900-0.5 $P 21700 --seed 3 --chemotaxis 0.5"
  echo "L-dc900-1.5 $P 21700 --seed 3 --chemotaxis 1.5"
  # Fig. S3: a single producing DC, six hours, seeds 1 and 2.
  for s in 1 2; do
    for m in 0 0.5 1 1.5 2 2.5; do
      echo "R-s$s-$m $R 21700 --seed $s --chemotaxis $m"
    done
  done
  # Fig. 1: tracks of the chemotaxis mechanisms at μc = 2.
  echo "F1-nd2 $P 3700 --seed 3 --chemotaxis 2 --no-desensitization --tracks"
  echo "F1-dc900-2 $P 3700 --seed 3 --chemotaxis 2 --tracks --images 3700"
  # Fig. 2: half the T-cell density, tracks.
  echo "F2-random $P 3700 --seed 3 --chemotaxis 0 --t-cells 3350 --tracks"
  echo "F2-nd2 $P 3700 --seed 3 --chemotaxis 2 --no-desensitization --t-cells 3350 --tracks"
  echo "F2-dc900-2 $P 3700 --seed 3 --chemotaxis 2 --t-cells 3350 --tracks"
} > runs.txt
# One line per run: NAME PROJECT UNTIL OPTIONS... (no trailing blanks: xargs -L would
# join the next line).
xargs -P 4 -L 1 bash -c 'name=$0; proj=$1; shift; [ -f "$name/done.json" ] && exit 0
  ./bin/vroomans_2012 "$proj" "$name" "$@" --checkpoint-every 600 >> "$name.log" 2>&1 || echo "FAILED $name" >> "$name.log"' < runs.txt
echo ALL DONE
