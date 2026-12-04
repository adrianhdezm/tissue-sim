# Case study: Izaguirre et al. (2004), avian limb patterning

An application of the CompuCell multi-model approach of J. A. Izaguirre, R. Chaturvedi,
C. Huang, T. Cickovski, J. Coffland, G. Thomas, G. Forgacs, M. Alber, G. Hentschel,
S. A. Newman & J. A. Glazier, *COMPUCELL, a multi-model framework for simulation of
morphogenesis*, Bioinformatics **20**, 1129 (2004), with the project
[`projects/izaguirre-2004/izaguirre-2004-limb.yaml`](../../../projects/izaguirre-2004/izaguirre-2004-limb.yaml).

* [`reproduction.md`](reproduction.md): what was run, the results, the comparison
  with the article's Sec. 4 and Fig. 2, and why they differ.
* [`figures/`](figures): for seeds 1–4, the cells, the SAM field and the activator
  field at 0, 3000, 5000, 7000 and 10 000 MCS.
* [`data/`](data): the morphogenesis time series of seeds 1–4 and the metadata of
  seed 1.

Every file in `figures/` and `data/` is unedited output of

```bash
tissue-sim sweep projects/izaguirre-2004/izaguirre-2004-limb.yaml --seeds 1,2,3,4 --output results/limb-sweep
```

renamed as follows:

| Here | Written by the CLI as |
|---|---|
| `figures/morphogenesis_seed{1,2,3,4}.svg` | `seed-N/figures/morphogenesis.svg` |
| `data/morphogenesis_seed{1,2,3,4}.csv` | `seed-N/morphogenesis.csv` |
| `data/metadata_seed1.json` | `seed-1/metadata.json` |

## Run it

```bash
# One run (about 2 minutes): morphogenesis.csv, field PNGs, figures/morphogenesis.svg
tissue-sim run projects/izaguirre-2004/izaguirre-2004-limb.yaml --output results/limb

# A variation: copy the project and edit, e.g., the threshold or the gamma bands
```

In the web app, import the project file (New project → Import). The run panel then
offers two extra colour modes: **Activator** and **SAM**.

## What the article's model is, in TissueSim terms

The CPM part of CompuCell (contact energies, area constraint, Metropolis dynamics at
temperature T) is the model TissueSim already implemented for Graner & Glazier (1992).
The article adds a reaction–diffusion (RD) pre-pattern, a secreted extracellular matrix
(SAM) with haptotaxis, cell growth and division, cell differentiation, and a growing
domain. All of these are in the optional `simulation.morphogenesis` block; see
[`docs/compucell-comparison.md`](../../compucell-comparison.md) for the component-by-
component comparison and [`docs/mathematical-model.md` §9](../../mathematical-model.md#9-morphogenesis-izaguirre-et-al-2004)
for the equations and every assumption.

## Parameters

| Parameter | Value | Source |
|---|---|---|
| T, λ, A | 7, 3, 16 | paper (Table 2) |
| J(condensing, condensing), J(non-condensing, any cell), J(medium, any cell) | 0.5, 7, 0.2 | paper |
| μ (haptotaxis of condensing cells) | 25 | paper |
| SAM secretion by condensing cells | 0.005 per MCS | paper (“per step”) |
| a, b, d (Schnakenberg) | 0.017, 1.015, 7.1 | paper |
| γ by third of the limb (proximal, middle, distal) | 80, 200, 800 | paper |
| Doubling time of non-condensing cells | 85 MCS | paper |
| Target cell density | 60 % | paper |
| Lattice | 100 × 300, non-periodic | chosen (paper: 400 × 1200) |
| RD grid | 50 × 150, dx = 0.02, dt = 1e-5, 200 steps per MCS | chosen (paper: 100 × 300, dx = 0.01, dt = 2e-6) |
| Initial RD noise | 5 % | chosen |
| Differentiation threshold | 1.27 | chosen (paper: 0.75, below the steady state) |
| Condensing cells divide | no | chosen |
| Domain: initial length, growth, start | 30 sites, 0.0482 sites/MCS, 3000 MCS | chosen |
| Active zone, apical zone | 12, 10 sites | chosen |

## Result in one paragraph

With every published parameter that can be used as published, the run produces the
article's proximo-distal *increase* in the number of skeletal elements from the middle
third (2 elements) to the distal third (3–4 elements), on all four seeds. It does not
produce the single proximal element (humerus): with γ = 80 the activator pattern
saturates at a lower amplitude (max 1.26) than in the distal bands (max 1.32), below
the chosen threshold. The article's own threshold, 0.75, cannot select anything: it is
below the homogeneous steady state u* = a + b = 1.032, so every cell would condense at
once. [`reproduction.md`](reproduction.md) gives the details.
