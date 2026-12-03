# Case study: Glazier & Graner (1993)

A reproduction of J. A. Glazier & F. Graner, *Simulation of the differential adhesion
driven rearrangement of biological cells*, Phys. Rev. E **47**, 2128 (1993), with the
projects in [`projects/glazier-graner-1993/`](../../../projects/glazier-graner-1993/).

* [`experiments.md`](experiments.md): the 14 simulated experiments of the article, their
  parameters, the project for each, and what TissueSim cannot express yet.
* [`reproduction.md`](reproduction.md): results and comparison with the article. 12 of
  the 14 experiments are expressible, and 11 of those are reproduced (some with
  caveats); engulfment and vacancy nucleation need new engine features.
* [`run_all.sh`](run_all.sh): runs all 33 simulations and writes the tables.
* [`analyze_snapshots.py`](analyze_snapshots.py): mismatched-bond counts, μ₂–μ₄,
  clusters and detached cells from saved snapshots (Python 3 + NumPy).
* [`sweep_table.py`](sweep_table.py): observables at chosen times for several runs.

The article's observations of real tissue (Figs. 6, 10, 11, 17) are not simulations and
are not reproduced.

## Projects

| Project | Article | T | Length |
|---|---|---|---|
| `glazier-graner-1993-equilibration` | Figs. 2–5 | 5 | 700 MCS |
| `glazier-graner-1993-checkerboard` | Figs. 7–9, Table I | 10 | 2000 MCS |
| `glazier-graner-1993-cell-sorting` | Figs. 12–16, Tables II–III | 10 | 13 500 MCS |
| `glazier-graner-1993-position-reversal` | Figs. 20–21 | 10 | 10 000 MCS |
| `glazier-graner-1993-partial-sorting` | Figs. 22–24 | 5 | 2000 MCS |
| `glazier-graner-1993-light-dispersal` | Fig. 25 | 5 | 480 MCS |
| `glazier-graner-1993-light-dark-dispersal` | Fig. 26 | 5 | 2000 MCS |
| `glazier-graner-1993-extreme-partial-sorting` | Fig. 27 | 5 | 2000 MCS |

All use 1024 cells of target area 40 on a 300 × 300 periodic lattice, seed 42. The
temperature and λ series of Figs. 9, 15 and 16 are runs of these projects with
`--temperature` and `--lambda`. They live in a subfolder of `projects/`, so they are
not among the web app's built-in examples; import any of them with *New project →
Import*.

## Run it

```bash
cargo build --release
docs/case-studies/glazier-graner-1993/run_all.sh results/gg93 4   # ≈ 25 min on 4 cores

# or one experiment
tissue-sim run projects/glazier-graner-1993/glazier-graner-1993-checkerboard.yaml --output results/checkerboard
tissue-sim run projects/glazier-graner-1993/glazier-graner-1993-checkerboard.yaml --temperature 40 --output results/checkerboard-t40
python3 docs/case-studies/glazier-graner-1993/analyze_snapshots.py results/checkerboard
```

## Files

Every file in `figures/` and `data/` is unedited output of `run_all.sh` (seed 42), with
the run label prefixed to the name the CLI writes:

| Here | Written as |
|---|---|
| `figures/<experiment>_snapshots.svg` | `<experiment>/figures/snapshots.svg` (`_raw` for the unannealed panel) |
| `figures/<experiment>_boundaries_{internal,edge}.svg` | `<experiment>/figures/boundaries_{internal,edge}.svg` |
| `data/<experiment>_{measurements_annealed.csv,metadata.json,fits.json}` | `<experiment>/…` |
| `data/snapshot_statistics.json`, `data/annealing_statistics.tsv` | `analyze_snapshots.py` on the run directories |
| `data/{checkerboard_temperature,sorting_temperature,sorting_lambda}.tsv` | `sweep_table.py` on the sweep runs |

The `git_commit` in the metadata files is the commit the binary was built from; the
projects and scripts were added on top of it, uncommitted at the time of the run.
