# Case study: Graner & Glazier (1992)

A reproduction of F. Graner & J. A. Glazier, *Simulation of Biological Cell Sorting
Using a Two-Dimensional Extended Potts Model*, Phys. Rev. Lett. **69**, 2013 (1992),
with the project
[`projects/graner-glazier-1992.yaml`](../../../projects/graner-glazier-1992.yaml).

* [`reproduction.md`](reproduction.md): results, comparison with the article,
  discrepancies and the investigation of them.
* [`figures/`](figures): the snapshot panel (the article's Figure 1) and the internal
  and edge boundary fractions (Fig. 2a and 2b), for seed 42 and for seeds 42–46.
* [`data/`](data): the sweep summaries (CSV/JSON), and the fits, metadata and annealed
  measurement series of seed 42.

Every file in `figures/` and `data/` is unedited output of the commands in
[§1 of the report](reproduction.md#1-what-was-run), run with the project files in
`projects/`. File names add the seed or seed range to the names the CLI writes:

| Here | Written by the CLI as |
|---|---|
| `figures/snapshots_seed42.svg` | `seed-42/figures/snapshots.svg` |
| `figures/boundaries_internal_seed42.svg`, `figures/boundaries_edge_seed42.svg` | `seed-42/figures/boundaries_{internal,edge}.svg` |
| `figures/boundaries_{internal,edge}_seeds42-46.svg` | `boundaries_{internal,edge}_seeds.svg` (1024-cell sweep) |
| `figures/boundaries_edge_seeds42-46_400cells.svg` | `boundaries_edge_seeds.svg` (400-cell sweep) |
| `data/metadata_seed42.json`, `data/fits_seed42.json`, `data/measurements_annealed_seed42.csv` | `seed-42/metadata.json`, `seed-42/fits.json`, `seed-42/measurements_annealed.csv` |
| `data/summary_*.csv`, `data/summary_1024cells_seeds42-46.json` | `summary.csv`, `summary.json` of each sweep |

## Run it

```bash
# One run, all outputs: CSV, snapshots, PNG, figures, fits, metadata
tissue-sim run projects/graner-glazier-1992.yaml --output results/gg-seed42

# Run-to-run variability
tissue-sim sweep projects/graner-glazier-1992.yaml --seeds 42,43,44,45,46 --output results/gg-sweep

# A variation: change any parameter on the command line, or copy the project and edit it
tissue-sim run projects/graner-glazier-1992.yaml --seed 7 --temperature 5 --output results/gg-t5
```

In the web app, open `graner-glazier-1992` in the project list, or
`graner-glazier-1992-400-cells`, which is quicker. The Charts view draws this case
study's curves under the run's and counts the samples identical to it; with seed 42
the browser run matches `data/measurements_annealed_seed42.csv` exactly.

## Parameters

| Parameter | Value | Source |
|---|---|---|
| T | 10 | paper |
| λ | 1 | paper |
| A | 40 | paper |
| J(d,d), J(d,l), J(l,l), J(d,M), J(l,M) | 2, 11, 14, 16, 16 | paper |
| Neighbourhood | Moore (8) | paper |
| Attempts per site per MCS | 16 | paper |
| Equilibration | 400 MCS | paper |
| Annealing before measurement | 2 MCS at T = 0 | paper |
| Duration, snapshots | 10 000 MCS; 0, 1, 100, 1000, 4000, 10 000 | paper |
| Fit window | 5–4000 MCS | paper |
| Lattice | 300 × 300, periodic | implementation assumption |
| Cells | 1024 | estimated from the paper's figures |
| Dark fraction | 0.5 | implementation assumption |
| Equilibration cell type | dark | implementation assumption, chosen on evidence |
| Seed | 42 | — |
