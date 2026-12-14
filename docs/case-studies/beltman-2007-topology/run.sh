#!/usr/bin/env bash
# Every run of the Beltman et al. (2007, J. Exp. Med.) case study, four at a time, into
# results/beltman-2007-topology/ (about 30 min on four cores).
# Rerun to resume: finished runs are skipped and the others resume from their checkpoints.
# Then: python3 docs/case-studies/beltman-2007-topology/analyze.py \
#           docs/case-studies/beltman-2007-topology results/beltman-2007-topology
set -u
ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
cargo build --release -q -p tissue-sim-core --example beltman_2007 --manifest-path "$ROOT/Cargo.toml"
OUT="$ROOT/results/beltman-2007-topology"
mkdir -p "$OUT/bin" "$OUT/projects"
cp "$ROOT/target/release/examples/beltman_2007" "$OUT/bin/"
cd "$OUT"
BIN=./bin/beltman_2007
P="$ROOT/projects/beltman-2007-topology"
DEFAULT="$P/beltman-2007-topology.yaml"
run() { # name project until: 400 MCS before 00:00, every T cell tracked, contacts every 10 s
  local name=$1 project=$2 until=$3
  [ -f "$name/done.json" ] && return 0
  "$BIN" "$project" "$name" "$until" --start 400 --names t_cell,t_cell,dc,dc \
    --track t --contacts t --contact-every 10 --checkpoint-every 600 \
    --snapshots 400,$until >> "$name.log" 2>&1 || echo "FAILED $name" >> "$name.log"
}
variant() { # name sed-expression: the default project, changed, for 15 min (Fig. 4)
  local name=$1; shift
  sed "$@" "$DEFAULT" > "projects/$name.yaml"
  run "$name" "projects/$name.yaml" 1300
}
mu() { variant "mu-$1" -e "s/^    max_propensity: 6000.0 /    max_propensity: $1.0 /"; }
surface() { variant "surface-$1" -e "s/^      dc: 12000.0$/      dc: $1.0/"; }
( run default "$DEFAULT" 2800; mu 0; mu 1000; surface 6000; surface 24000 ) &
( run dt-5 "$P/beltman-2007-topology-dt-5.yaml" 2800; run dt-10 "$P/beltman-2007-topology-dt-10.yaml" 2800
  mu 2000; surface 9000 ) &
( run dt-15 "$P/beltman-2007-topology-dt-15.yaml" 2800; run rods-1000 "$P/beltman-2007-topology-rods-1000.yaml" 2800
  mu 3000; surface 15000; surface 30000 ) &
( run no-rods "$P/beltman-2007-topology-no-rods.yaml" 2800
  variant extensions-only -e "s/^    retraction: true /    retraction: false/"
  mu 4000; mu 5000; surface 18000; surface 21000 ) &
wait
echo ALL DONE
