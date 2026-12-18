#!/usr/bin/env bash
# The readings tested for the open deviations of Fig. 2A and Fig. 4D–E (see README.md,
# "Investigation of the open deviations"), four at a time, into
# results/beltman-2007-topology/investigate/ (about 40 min on four cores).
# Every variant is the default project with Δt = 5, 10, 15 or 20 s and one change:
#   A  the default (permutation sweep, stop below 1.5 µm with a restart at μ_max)
#   B  the paper's literal rules: random sweep, no stop rule
#   C  permutation sweep, no stop rule
#   E  C, with displacements between whole-site centres
#   F  A, with on_stop: turn (μ from the turning rule after a stop)
#   G  E, with a random restart at μ_max for a zero displacement
# and A and C at a DC target surface of 24 000 (Fig. 4D–E), with contacts.
# Rerun to resume. Then:
#   python3 docs/case-studies/beltman-2007-topology/investigate.py \
#       docs/case-studies/beltman-2007-topology results/beltman-2007-topology/investigate
set -u
ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
cargo build --release -q -p tissue-sim-core --example beltman_2007 --manifest-path "$ROOT/Cargo.toml"
OUT="$ROOT/results/beltman-2007-topology/investigate"
mkdir -p "$OUT/bin"
cp "$ROOT/target/release/examples/beltman_2007" "$OUT/bin/"
cd "$OUT"
DEFAULT="$ROOT/projects/beltman-2007-topology/beltman-2007-topology.yaml"
nostop=(-e '/^    min_displacement:/d' -e '/^    on_stop:/d')
variant() { # name dt sed-expressions...
  local name=$1 dt=$2; shift 2
  sed -e "s/^    interval_mcs: 20 /    interval_mcs: $dt /" "$@" "$DEFAULT" > "$name.yaml"
}
for dt in 5 10 15 20; do
  variant A$dt $dt
  variant B$dt $dt -e "s/^  sweep: permutation/  sweep: random/" "${nostop[@]}"
  variant C$dt $dt "${nostop[@]}"
  variant E$dt $dt "${nostop[@]}" -e "s/^    retraction: true /    whole_site_centres: true\n    retraction: true /"
  variant F$dt $dt -e "s/^    on_stop: random /    on_stop: turn /"
  variant G$dt $dt -e "s/^    min_displacement: 1.5 /    min_displacement: 0.0 /" \
    -e "s/^    retraction: true /    whole_site_centres: true\n    retraction: true /"
done
variant SA24 20 -e "s/^      dc: 12000.0$/      dc: 24000.0/"
variant SC24 20 -e "s/^      dc: 12000.0$/      dc: 24000.0/" "${nostop[@]}"
{
  for v in A B C E F G; do for dt in 5 10 15 20; do echo "$v$dt 1900"; done; done
  echo "SA24 1300 --contacts t --contact-every 10"
  echo "SC24 1300 --contacts t --contact-every 10"
} > runs.txt
xargs -P 4 -L 1 bash -c 'name=$0; until=$1; shift; [ -f "$name/done.json" ] && exit 0
  ./bin/beltman_2007 "$name.yaml" "$name" "$until" --start 400 --names t_cell,t_cell,dc,dc \
    --track t "$@" > "$name.log" 2>&1 || echo "FAILED $name" >> "$name.log"' < runs.txt
echo ALL DONE
