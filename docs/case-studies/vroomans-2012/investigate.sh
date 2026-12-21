#!/usr/bin/env bash
# The readings tested for the open deviations (see README.md, "Investigation of the
# open deviations"), four at a time, into results/vroomans-2012/investigate/ (about
# 40 min on four cores). One-hour runs, seed 1, from the default project with one change:
#   decay-  the decay applied per diffusion substep too (d = 0.01 per substep: the
#           gradient falls off over 4.5 µm instead of 32 µm)
#   moore-  a contact is any of the 8 neighbours (diagonals included), for the contact
#           records and for DC-contact desensitization
#   b8-, b20-, b40-  8, 20 or 40 dendrites per DC instead of 4, without chemotaxis
# Rerun to resume. Then:
#   python3 docs/case-studies/vroomans-2012/investigate.py \
#       docs/case-studies/vroomans-2012 results/vroomans-2012/investigate
set -u
ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
cargo build --release -q -p tissue-sim-core --example vroomans_2012 --manifest-path "$ROOT/Cargo.toml"
OUT="$ROOT/results/vroomans-2012/investigate"
mkdir -p "$OUT/bin"
cp "$ROOT/target/release/examples/vroomans_2012" "$OUT/bin/"
cd "$OUT"
P="$ROOT/projects/vroomans-2012/vroomans-2012-2d.yaml"
cp "$P" default.yaml
sed -e 's/^      decay: 0.0002 .*/      decay: 0.01/' "$P" > decay.yaml
sed -e 's/^    bonds: face .*/    bonds: all/' "$P" > moore.yaml
for b in 8 20 40; do sed -e "s/^    bundles: 4 .*/    bundles: $b/" "$P" > b$b.yaml; done
{
  echo "decay-random decay.yaml 3700 --seed 1 --chemotaxis 0 --tracks"
  echo "decay-nd0.5 decay.yaml 3700 --seed 1 --chemotaxis 0.5 --no-desensitization"
  echo "decay-nd2 decay.yaml 3700 --seed 1 --chemotaxis 2 --no-desensitization --tracks"
  for m in 0.5 1 2 2.5; do echo "decay-dc900-$m decay.yaml 3700 --seed 1 --chemotaxis $m"; done
  echo "default-nd2 default.yaml 3700 --seed 1 --chemotaxis 2 --no-desensitization --tracks"
  echo "default-dc900-2 default.yaml 3700 --seed 1 --chemotaxis 2 --tracks"
  echo "moore-random moore.yaml 3700 --seed 1 --chemotaxis 0 --contacts all"
  echo "moore-nd0.5 moore.yaml 3700 --seed 1 --chemotaxis 0.5 --no-desensitization --contacts all"
  echo "moore-nd2 moore.yaml 3700 --seed 1 --chemotaxis 2 --no-desensitization --contacts all"
  echo "moore-dc900-0.5 moore.yaml 3700 --seed 1 --chemotaxis 0.5 --contacts all"
  echo "moore-dc900-2 moore.yaml 3700 --seed 1 --chemotaxis 2 --contacts all"
  for b in 8 20 40; do echo "b$b-random b$b.yaml 3700 --seed 1 --chemotaxis 0 --images 3700"; done
} > runs.txt
xargs -P 4 -L 1 bash -c 'name=$0; proj=$1; shift; [ -f "$name/done.json" ] && exit 0
  ./bin/vroomans_2012 "$proj" "$name" "$@" > "$name.log" 2>&1 || echo "FAILED $name" >> "$name.log"' < runs.txt
echo ALL DONE
