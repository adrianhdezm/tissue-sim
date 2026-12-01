# Experiment: graner-glazier-1992

A reproduction of F. Graner & J. A. Glazier, *Simulation of Biological Cell Sorting
Using a Two-Dimensional Extended Potts Model*, Phys. Rev. Lett. **69**, 2013 (1992).

* [`config.json`](config.json): the experiment definition. It is identical to the
  built-in preset, which a test checks. Print it with
  `tissue-sim preset graner-glazier-1992`.
* [`reproduction.md`](reproduction.md): results, comparison with the paper,
  discrepancies and the investigation of them.
* [`figures/`](figures): Figure 1 and Figure 2 regenerated from simulation output, for
  seed 42 and for seeds 42–46.
* [`data/`](data): the sweep summaries (CSV/JSON), fits, metadata and the annealed
  measurement series of seed 42.

## Run it

```bash
# One run, all outputs: CSV, snapshots, PNG, Figures 1 and 2 as SVG, fits, metadata
tissue-sim reproduce --experiment graner-glazier-1992 --seed 42 --output results/run-001

# Run-to-run variability
tissue-sim sweep --experiment graner-glazier-1992 --seeds 42,43,44,45,46 --output results/sweep-001

# The same protocol from this file, with overrides
tissue-sim run --config experiments/graner-glazier-1992/config.json --seed 7 --output results/run-seed7
```

A run that changes any published parameter (T, λ, A, J, the neighbourhood, 16
attempts/site/MCS, 400-MCS equilibration, 2 annealing MCS or the fit range) is labelled
`"mode": "exploration"` in `metadata.json`, and the changed parameters are listed.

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
