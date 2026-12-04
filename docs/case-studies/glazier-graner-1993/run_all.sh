#!/usr/bin/env bash
# Runs every simulation of the Glazier & Graner (1993) case study and tabulates the
# results. Run from the repository root after `cargo build --release`:
#
#   docs/case-studies/glazier-graner-1993/run_all.sh [OUTPUT_DIR] [JOBS]
#
# OUTPUT_DIR defaults to results/gg93, JOBS (parallel runs) to 4. The 38 runs take
# about 30 minutes on 4 cores. The tables in data/ are written into OUTPUT_DIR; the
# curated copies in docs/case-studies/glazier-graner-1993/data/ came from these
# commands (see the case-study README).
set -euo pipefail

OUT=${1:-results/gg93}
JOBS=${2:-4}
BIN=${TISSUE_SIM:-./target/release/tissue-sim}
P=projects/glazier-graner-1993/glazier-graner-1993
HERE=docs/case-studies/glazier-graner-1993
mkdir -p "$OUT/projects"

# Fig. 28 at other nucleation probabilities (there is no command-line override for it).
for p in 0.05 0.1 0.3; do
  sed "s/^  medium_nucleation_probability: 0.2 /  medium_nucleation_probability: $p /" \
    "$P-vacancy-nucleation.yaml" > "$OUT/projects/vacancy-nucleation-p$p.yaml"
  grep -q "medium_nucleation_probability: $p " "$OUT/projects/vacancy-nucleation-p$p.yaml"
done

jobs() {
  # label  project  [overrides]
  echo "cell-sorting $P-cell-sorting.yaml"
  echo "engulfment $P-engulfment.yaml"
  echo "position-reversal $P-position-reversal.yaml"
  echo "checkerboard $P-checkerboard.yaml"
  echo "partial-sorting $P-partial-sorting.yaml"
  echo "light-dispersal $P-light-dispersal.yaml"
  echo "light-dark-dispersal $P-light-dark-dispersal.yaml"
  echo "extreme-partial-sorting $P-extreme-partial-sorting.yaml"
  echo "equilibration $P-equilibration.yaml"
  echo "vacancy-nucleation $P-vacancy-nucleation.yaml"
  for p in 0.05 0.1 0.3; do
    echo "vacancy-nucleation-p$p $OUT/projects/vacancy-nucleation-p$p.yaml"
  done
  # Fig. 2: T = 0 annealing of the equilibrated pattern, k MCS (applied to a copy).
  for k in 0 1 2 5 10 20 40; do
    echo "anneal-$k $P-equilibration.yaml --mcs 400 --snapshots 400 --annealing-mcs $k"
  done
  # Fig. 9 and Table I: checkerboard at other temperatures (T = 10 is the base run).
  for t in 0 2 5 15 40; do
    echo "checker-T$t $P-checkerboard.yaml --temperature $t"
  done
  # Fig. 15 and Table II: sorting at other temperatures, 4000 MCS.
  for t in 2 5 15 20 40 80; do
    echo "sort-T$t $P-cell-sorting.yaml --temperature $t --mcs 4000 --snapshots 0,10,100,1000,4000"
  done
  # Fig. 16 and Table III: sorting at T = 5 for several λ, 3000 MCS.
  for l in 0.1 0.2 0.5 1 2 5 10; do
    echo "sort-T5-lambda$l $P-cell-sorting.yaml --temperature 5 --lambda $l --mcs 3000 --snapshots 0,10,100,1000,3000"
  done
}

run_one() {
  local label=$1 project=$2
  shift 2
  "$BIN" run "$project" --output "$OUT/$label" --force --quiet "$@"
  echo "done: $label"
}
export -f run_one
export OUT BIN

jobs | xargs -P "$JOBS" -L 1 bash -c 'run_one "$@"' _

cd "$OUT"
A=$OLDPWD/$HERE/analyze_snapshots.py
S=$OLDPWD/$HERE/sweep_table.py
python3 -I "$A" --json equilibration checkerboard cell-sorting engulfment position-reversal \
  partial-sorting light-dispersal light-dark-dispersal extreme-partial-sorting vacancy-nucleation \
  vacancy-nucleation-p0.05 vacancy-nucleation-p0.1 vacancy-nucleation-p0.3 checker-T0 checker-T2 checker-T5 \
  checker-T15 checker-T40 sort-T2 sort-T5 sort-T15 sort-T20 sort-T40 sort-T80 \
  sort-T5-lambda0.1 sort-T5-lambda0.2 sort-T5-lambda0.5 sort-T5-lambda1 sort-T5-lambda2 \
  sort-T5-lambda5 sort-T5-lambda10 > snapshot_statistics.json
python3 -I "$A" anneal-0 anneal-1 anneal-2 anneal-5 anneal-10 anneal-20 anneal-40 > annealing_statistics.tsv
python3 -I "$S" --times 1,10,100,1000,2000 checker-T0 checker-T2 checker-T5 checkerboard \
  checker-T15 checker-T40 | sed 's/^checkerboard\t/checker-T10\t/' > checkerboard_temperature.tsv
python3 -I "$S" --times 1,10,100,1000,4000 sort-T2 sort-T5 cell-sorting sort-T15 sort-T20 \
  sort-T40 sort-T80 | sed 's/^cell-sorting\t/sort-T10\t/' > sorting_temperature.tsv
python3 -I "$S" --times 0,1,10,100,1000,3000 sort-T5-lambda0.1 sort-T5-lambda0.2 \
  sort-T5-lambda0.5 sort-T5-lambda1 sort-T5-lambda2 sort-T5-lambda5 sort-T5-lambda10 > sorting_lambda.tsv
echo "tables written to $OUT"
