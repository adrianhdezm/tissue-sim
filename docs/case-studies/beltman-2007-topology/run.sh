#!/usr/bin/env bash
# Every run of the Beltman et al. (2007, J. Exp. Med.) case study, four at a time, into
# results/beltman-2007-topology/ (about 2 h on four cores): the 40-min runs of Figs. 2
# and 5 with seeds 1-3 (NAME, NAME-seed2, NAME-seed3), the 15-min sweeps of Fig. 4 with
# seed 1, the extensions-only calibration, and the 3-h runs of Fig. 3 for the three
# networks (long-NAME-sN; the flow of sparse networks takes 1-2 h to form).
# Rerun to resume: finished runs are skipped and the others resume from their checkpoints.
# Then: python3 docs/case-studies/beltman-2007-topology/analyze.py \
#           docs/case-studies/beltman-2007-topology results/beltman-2007-topology
#       python3 docs/case-studies/beltman-2007-topology/compare.py \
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
seeded() { # name project seed: 40 min with another seed (seed 1 keeps the plain name)
  local name=$1 project=$2 s=$3
  if [ "$s" = 1 ]; then run "$name" "$project" 2800; return; fi
  sed "s/^  seed: 1\$/  seed: $s/" "$project" > "projects/$name-seed$s.yaml"
  run "$name-seed$s" "projects/$name-seed$s.yaml" 2800
}
variant() { # name sed-expression: the default project, changed, for 15 min (Fig. 4)
  local name=$1; shift
  sed "$@" "$DEFAULT" > "projects/$name.yaml"
  run "$name" "projects/$name.yaml" 1300
}
mu() { variant "mu-$1" -e "s/^    max_propensity: 6000.0 /    max_propensity: $1.0 /"; }
surface() { variant "surface-$1" -e "s/^      dc: 12000.0$/      dc: $1.0/"; }
lane() { # seed: every 40-min condition with this seed
  seeded default "$DEFAULT" "$1"
  for v in dt-5 dt-10 dt-15 rods-1000 no-rods; do seeded "$v" "$P/beltman-2007-topology-$v.yaml" "$1"; done
}
long() { # network seed: 3 h (Fig. 3; measured over the last 40 min), tracks only
  local name=long-$1-s$2 project
  [ -f "$name/done.json" ] && return 0
  if [ "$1" = default ]; then project="$DEFAULT"; else project="$P/beltman-2007-topology-$1.yaml"; fi
  if [ "$2" != 1 ]; then
    sed "s/^  seed: 1\$/  seed: $2/" "$project" > "projects/$1-seed$2.yaml"
    project="projects/$1-seed$2.yaml"
  fi
  "$BIN" "$project" "$name" 11200 --start 400 --names t_cell,t_cell,dc,dc --track t \
    --contacts st --checkpoint-every 1200 >> "$name.log" 2>&1 || echo "FAILED $name" >> "$name.log"
}
( lane 1; mu 0; mu 1000 ) &
( lane 2; mu 2000; mu 3000; surface 8000 ) &
( lane 3; mu 4000; mu 5000; surface 10000 ) &
( variant extensions-only -e "s/^    retraction: true /    retraction: false/"
  for s in 14000 16000 18000 20000 22000 24000; do surface $s; done ) &
wait
for net in default rods-1000 no-rods; do
  for s in 1 2 3; do long "$net" "$s" & done
  wait
done
echo ALL DONE
