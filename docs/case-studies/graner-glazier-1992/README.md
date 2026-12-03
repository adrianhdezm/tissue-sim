# Case study: Graner & Glazier (1992)

A reproduction of F. Graner & J. A. Glazier, *Simulation of Biological Cell Sorting
Using a Two-Dimensional Extended Potts Model*, Phys. Rev. Lett. **69**, 2013 (1992),
with the project
[`projects/graner-glazier-1992.yaml`](../../../projects/graner-glazier-1992.yaml).

* [`reproduction.md`](reproduction.md): results, comparison with the article,
  discrepancies and the investigation of them.
* [`figures/`](figures): Figure 1 and Figure 2 regenerated from simulation output, for
  seed 42 and for seeds 42–46.
* [`data/`](data): the sweep summaries (CSV/JSON), fits, metadata and the annealed
  measurement series of seed 42.

These results were computed with TissueSim 0.1.0. The project file reproduces them:
its parameters are the ones in `data/metadata_seed42.json`.

## Run it

```bash
# One run, all outputs: CSV, snapshots, PNG, figures, fits, metadata
tissue-sim run projects/graner-glazier-1992.yaml --output results/gg-seed42

# Run-to-run variability
tissue-sim sweep projects/graner-glazier-1992.yaml --seeds 42,43,44,45,46 --output results/gg-sweep

# A variation: change any parameter on the command line, or copy the project and edit it
tissue-sim run projects/graner-glazier-1992.yaml --seed 7 --temperature 5 --output results/gg-t5
```

In the web app, choose `graner-glazier-1992` from the examples menu, or
`graner-glazier-1992-400-cells`, which is quicker.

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
