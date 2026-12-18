# Case study: Glazier & Graner (1993)

A reproduction of J. A. Glazier & F. Graner, *Simulation of the differential adhesion
driven rearrangement of biological cells*, Phys. Rev. E **47**, 2128 (1993), with the
projects in [`projects/glazier-graner-1993/`](../../../projects/glazier-graner-1993/).

* [`experiments.md`](experiments.md): the 14 simulated experiments of the article, their
  parameters, the project for each, and what is still not covered.
* [`reproduction.md`](reproduction.md): results and comparison with the article. 12 of
  the 14 experiments are reproduced, global equilibration partly (the aggregate rounds
  more slowly), and the sorting series fails only at T = 80. Vacancy nucleation needs a
  nucleation rate the article does not give; with p = 0.2 it matches Fig. 28.
* [`run_all.sh`](run_all.sh): runs all 38 simulations and writes the tables.
* [`analyze_snapshots.py`](analyze_snapshots.py): clusters, detached cells and cavities
  from saved snapshots (Python 3 + NumPy). It also recomputes the mismatched-bond counts
  and μ₂–μ₄, which the CLI now writes at every sample time (`bonds_*`, `neighbor_mu*`,
  `*_moore`), with a type–type correlation function in `type_correlation_*.csv`.
* [`sweep_table.py`](sweep_table.py): observables at chosen times for several runs.

The article's observations of real tissue (Figs. 6, 10, 11, 17) are not simulations and
are not reproduced.

## Projects

| Project | Article | T | Length |
|---|---|---|---|
| `glazier-graner-1993-equilibration` | Figs. 2–5 | 5 | 700 MCS |
| `glazier-graner-1993-checkerboard` | Figs. 7–9, Table I | 10 | 2000 MCS |
| `glazier-graner-1993-cell-sorting` | Figs. 12–16, Tables II–III | 10 | 13 500 MCS |
| `glazier-graner-1993-engulfment` | Figs. 18–19 | 10 | 10 000 MCS |
| `glazier-graner-1993-position-reversal` | Figs. 20–21 | 10 | 10 000 MCS |
| `glazier-graner-1993-partial-sorting` | Figs. 22–24 | 5 | 2000 MCS |
| `glazier-graner-1993-light-dispersal` | Fig. 25 | 5 | 480 MCS |
| `glazier-graner-1993-light-dark-dispersal` | Fig. 26 | 5 | 2000 MCS |
| `glazier-graner-1993-extreme-partial-sorting` | Fig. 27 | 5 | 2000 MCS |
| `glazier-graner-1993-vacancy-nucleation` | Fig. 28 | 5 | 200 MCS |

All use 1024 cells of target area 40 (light cells 20 in vacancy nucleation) on a
300 × 300 periodic lattice, seed 42, and all start from the same equilibrated aggregate,
as in the article: each project equilibrates it with the article's parameters
(J = 2, J(cell, M) = 8, T = 5, λ = 1), not its own. The temperature and λ series of
Figs. 9, 15 and 16 are runs of these projects with `--temperature` and `--lambda`, and
share that initial pattern too. They live in a subfolder of `projects/`, so they are
not among the web app's built-in examples; import any of them with *New project →
Import*.

## Run it

```bash
cargo build --release
docs/case-studies/glazier-graner-1993/run_all.sh results/gg93 4   # ≈ 30 min on 4 cores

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
| `figures/<experiment>_snapshots.svg` | `<experiment>/figures/snapshots.svg` (`_raw` for the unannealed panel; `vacancy-nucleation-p0.3` is the p sweep) |
| `figures/<experiment>_boundaries_{internal,edge}.svg` | `<experiment>/figures/boundaries_{internal,edge}.svg` |
| `data/<experiment>_{measurements_annealed.csv,metadata.json,fits.json}` | `<experiment>/…` |
| `data/snapshot_statistics.json`, `data/annealing_statistics.tsv` | `analyze_snapshots.py` on the run directories |
| `data/{checkerboard_temperature,sorting_temperature,sorting_lambda}.tsv` | `sweep_table.py` on the sweep runs |

The `git_commit` in the metadata files (`5f4929a…-dirty`) is the commit the binary was
built from; the engine changes it ran with were committed afterwards, unchanged, as
`00ed073`. Rerunning two projects at that engine gave identical final-state digests
(see the end of the [report](reproduction.md#10-reproduce)).
