#!/bin/sh
# Analyses every run of the case study into data/runs/ and draws the figures.
#
#   sh analyse_all.sh RUNS_DIR
#
# RUNS_DIR holds the run directories written by examples/beltman_2007.rs, named as in
# the job list of the README (default-s1, long-rods0-s1, mu3-s1, ...).
set -e
here=$(cd "$(dirname "$0")" && pwd)
runs=$1
out=$here/data/runs
mkdir -p "$out"
rm -f "$out"/*.json
for r in "$runs"/default-s*; do
    [ -d "$r" ] || continue
    python3 "$here/analyse.py" "$r" "$out/$(basename "$r").json"
done
for n in default rods1000 rods0; do
    python3 "$here/analyse.py" "$runs/long-$n-s1" "$out/long-$n-late-s1.json" --from 60 --to 100
done
for r in "$runs"/dt*-s* "$runs"/exact-*-s* "$runs"/rounded-*-s* "$runs"/mu*-s* "$runs"/surface*-s*; do
    [ -d "$r" ] || continue
    python3 "$here/analyse.py" "$r" "$out/$(basename "$r").json" --fast
done
python3 "$here/plot.py" "$here/figures" "$out" "$runs/default-s1"
