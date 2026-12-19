#!/usr/bin/env bash
# The 3D runs of the Vroomans et al. (2012) case study (Fig. 5C, D), six at a time
# (JOBS=n to change; about 3 h, then 7 h for the weak-flow runs), into results/vroomans-2012-3d/. Rerun to resume: finished
# runs are skipped and the others resume from their checkpoints. Then:
#   python3 docs/case-studies/vroomans-2012/analyze_3d.py docs/case-studies/vroomans-2012 results/vroomans-2012-3d
set -u
ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
cargo build --release -q -p tissue-sim-core --example vroomans_2012 --manifest-path "$ROOT/Cargo.toml"
OUT="$ROOT/results/vroomans-2012-3d"
mkdir -p "$OUT/bin"
cp "$ROOT/target/release/examples/vroomans_2012" "$OUT/bin/"
cd "$OUT"
P="$ROOT/projects/vroomans-2012"
cp "$P/vroomans-2012-3d-rare.yaml" free.yaml
cp "$P/vroomans-2012-3d-rare-fixed-dc.yaml" fixed-ret.yaml
cp "$P/vroomans-2012-3d-rare-weak-flow.yaml" slow.yaml
# Persistence on extensions only.
sed 's/retraction: true /retraction: false/' fixed-ret.yaml > fixed-ext.yaml
{
  # Free DCs, the published production.
  for s in 1 2 3; do
    for m in 0 10 30 50; do
      echo "s$s-$m free.yaml 7300 --seed $s --chemotaxis $m"
    done
  done
  # Free DCs, the production times K: "K μc".
  while read -r k m; do
    echo "k$k-s1-$m free.yaml 4900 --seed 1 --chemotaxis $m --secretion-scale $k"
  done <<< "10 10
10 30
50 10
50 20
50 30
50 50"
  # Fixed DCs: persistence also on retractions (ret) or on extensions only (ext).
  while read -r k m; do
    echo "fixed-ret-k$k-$m fixed-ret.yaml 4900 --seed 1 --chemotaxis $m --secretion-scale $k"
    echo "fixed-ext-k$k-$m fixed-ext.yaml 14000 --seed 1 --chemotaxis $m --secretion-scale $k"
  done <<< "1 0
1 50
50 10
50 50"
  # Weak flow, free DCs.
  while read -r k m; do
    echo "slow-k$k-$m slow.yaml 129700 --seed 1 --chemotaxis $m --secretion-scale $k"
  done <<< "1 0
50 50
1 50
50 10
1 10
1 30"
} > runs.txt
xargs -P "${JOBS:-6}" -L 1 bash -c 'name=$0; proj=$1; shift; [ -f "$name/done.json" ] && exit 0
  ./bin/vroomans_2012 "$proj" "$name" "$@" --images 3700 --checkpoint-every 600 >> "$name.log" 2>&1 || echo "FAILED $name" >> "$name.log"' < runs.txt
echo ALL DONE
