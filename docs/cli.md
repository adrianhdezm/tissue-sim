# Command-line usage

```bash
tissue-sim new my.yaml                       # a project with default parameters
tissue-sim validate my.yaml                  # check it and print a one-line summary
tissue-sim validate my.yaml --resolved       # print it with every default filled in

tissue-sim run projects/quick-demo.yaml                       # → results/quick-demo-seed7/
tissue-sim run projects/graner-glazier-1992.yaml --seed 43 --output results/gg-43
tissue-sim sweep projects/graner-glazier-1992.yaml --seeds 42,43,44,45,46   # → results/graner-glazier-1992-sweep/

tissue-sim figures results/gg-43             # regenerate fits and figures from saved outputs
tissue-sim summarize results/graner-glazier-1992-sweep
tissue-sim summarize results/graner-glazier-1992-sweep --analysis other.yaml   # re-analyse with another project's `analysis`

tissue-sim export results/cube-seed42                         # every snapshot → .vti (ParaView)
tissue-sim export results/cube-seed42/snapshots/t01000_raw.tsnap --format pif --output start.pif
```

`validate`, `run` and `sweep` accept overrides that are applied on top of the
project: `--name`, `--width`, `--height`, `--seed`, `--temperature`, `--lambda`,
`--target-area`, `--cells`, `--dark-fraction`, `--equilibration-mcs`, `--mcs`
(run length), `--annealing-mcs`, `--samples-per-decade`, `--sample-interval`,
`--snapshots 0,1,100`, `--neighborhood` and `--boundary`. The run directory records
the project as it was actually run.

Each run directory contains:

| File | Content |
|---|---|
| `project.yaml` | The complete project as run, overrides included. Rerun it with `tissue-sim run` |
| `metadata.json` | Version, git commit, project name and reference, seed, conventions, the lattice (dimension, per-axis boundary conditions, neighbour orders, lookup, initial condition), final-state digest, timings |
| `measurements_raw.csv`, `measurements_annealed.csv` | Every observable at every sample time (column reference below) |
| `type_correlation_raw.csv`, `type_correlation_annealed.csv` | Type–type correlation C(r) for r = 1…32 sites (at most half the lattice) at every sample time: `mcs,c_1,…,c_32`. Only for projects with more than one cell type |
| `snapshots/tNNNNN_{raw,annealed}.{json,png}` | Lattices at the snapshot times. 3D runs write `.tsnap` (binary: a JSON header line and little-endian `u32` ids), and the PNG shows the middle xy layer |
| `snapshots/tNNNNN_{raw,annealed}_{xz,yz}.png`, `figures/slices.svg`, `figures/projections.svg` | 3D runs: middle slices, and each type alone seen along z (deeper sites paler) |
| `figures/cross_sections.svg` | 3D morphogenesis runs: four slices perpendicular to the growth axis |
| `initial.pif` | The PIF initial condition, when the project starts from one |
| `fits.json` | Logarithmic fits with slope, R² and n (only when the project has `analysis.log_fits`) |
| `figures/snapshots*.svg`, `boundaries_internal*.svg`, `boundaries_edge*.svg` | Snapshot panel and boundary-fraction plots |
| `morphogenesis.csv` | Domain length, density, divisions, differentiations, activator range, SAM and haptotaxis energy at every sample time (morphogenesis projects only) |
| `snapshots/tNNNNN_{activator,sam}.png`, `figures/morphogenesis.svg` | The fields at the snapshot times, and a panel of cells, SAM and activator (morphogenesis projects only) |

A sweep writes one such directory per seed (`seed-42/`, …) plus `summary.csv`,
`summary.json` and the per-seed boundary plots. The summary lists the fits and the
boundary fractions at the `analysis.summary_mcs` times, each snapped to the nearest
sample time (default: every decade and the end of the run). A 10 000-MCS run of the 1024-cell
project takes about 4 minutes on an Apple M3 Pro; see
[performance.md](performance.md).

## Observables beyond the boundary lengths

Besides energies, cell counts, areas and the Crofton boundary lengths (`boundary_*`,
`fraction_*`), the measurement files carry the statistics that Glazier & Graner (1993)
report:

| Columns | Meaning |
|---|---|
| `bonds_<a>_<b>`, `bonds_total` | Mismatched bonds: unordered neighbour site pairs (8 neighbours in 2D, 26 in 3D) in different cells, per type pair, unweighted. The article's "total boundary length" (Figs. 5a, 8a, 13a) |
| `interior_cells`, `mean_neighbors`, `neighbor_mu2`, `neighbor_mu3`, `neighbor_mu4` | Cells with no medium contact, and the mean and central moments μ₂–μ₄ of their number of distinct neighbouring cells, counting cells that share an edge (face in 3D) |
| `interior_cells_moore`, `mean_neighbors_moore`, `neighbor_mu2_moore` … `neighbor_mu4_moore` | The same with corner contacts too (any of the 8 or 26 neighbours): the convention of the case study's tables |

The type–type correlation C(r) compares pairs of sites `r` apart along a lattice axis
that lie in different cells: C = (P_same − Σ f_t²) / (1 − Σ f_t²), with P_same the
fraction of such pairs of one type and f_t the fraction of non-medium sites of type t.
C = 0 for random typing, C < 0 for a checkerboard-like arrangement, C → 1 inside sorted
domains larger than r.

