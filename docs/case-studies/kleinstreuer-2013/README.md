# Case study: Kleinstreuer et al. (2013), disruption of blood-vessel development

N. Kleinstreuer, D. Dix, M. Rountree, N. Baker, N. Sipes, D. Reif, R. Spencer &
T. Knudsen, *A Computational Model Predicting Disruption of Blood Vessel Development*,
PLoS Computational Biology **9**(4), e1002996 (2013),
doi:10.1371/journal.pcbi.1002996, and its supplements S1–S8 (the AngioTool tables) and
S5 (`Vasculo_Code_2012`, the CompuCell3D XML and Python steppables, CC0).

The article grows an embryonic capillary plexus in a cellular Potts model. Endothelial
stalk cells, endothelial tip cells, inflammatory cells (macrophages) and mural cells
(pericytes) are seeded at random over a square box and organise themselves into a
polygonal network under seven diffusing signals: the matrix-bound and the soluble VEGF
isoforms, the chemokines CCL2 and CXCL10, the decoy receptor sVEGFR1, proteases that
release VEGF from the matrix, and TIE2. Cells grow, divide, switch between the tip and
the stalk phenotype and apoptose according to the signals they sit in and to how much of
their border they share with other vessel cells. The article then perturbs the model
with 5HPP-33, a thalidomide analog, at two concentrations, by changing parameters the way
the ToxCast high-throughput assays say the compound changes them (Table 5), and scores
the resulting networks with AngioTool.

Every value in the projects carries a tag: **[P]** published in the article, **[S]** read
from the supplementary code, **[I]** our reading of a detail the code leaves open, **[C]**
chosen here. The plan, with the model and every parameter, is
[docs/plans/vascular-plexus.md](../../plans/vascular-plexus.md); the engine's side is
[mathematical model §21](../../mathematical-model.md#21-the-vascular-plexus-coupled-fields-contact-rules-and-the-hexagonal-lattice-kleinstreuer-et-al-2013).

## Projects and runs

| Project | What it is |
|---|---|
| [`kleinstreuer-2013-control`](../../../projects/kleinstreuer-2013/kleinstreuer-2013-control.yaml) | the control model: 625 cells on a 300 × 300 hexagonal lattice, 10 000 MCS ≈ 3 h |
| [`kleinstreuer-2013-5hpp33-low`](../../../projects/kleinstreuer-2013/kleinstreuer-2013-5hpp33-low.yaml) | 5HPP-33 at 4.44 µM: the parameter changes of Table 5 |
| [`kleinstreuer-2013-5hpp33-high`](../../../projects/kleinstreuer-2013/kleinstreuer-2013-5hpp33-high.yaml) | 5HPP-33 at 40 µM |

[`run.py`](run.py) runs every experiment, four at a time:

| Set | Runs |
|---|---|
| `exposure` | 30 seeds × 10 000 MCS for each of the three conditions, as the article's Fig. 8 |
| `lattice` | the control on the square lattice, 5 seeds, for the lattice comparison |
| `coupled` | the control with the published `CouplingTerm`s switched on, 1 seed × 2000 MCS |

```bash
cargo build --release
python3 docs/case-studies/kleinstreuer-2013/run.py                    # about 5 h on four cores
python3 docs/case-studies/kleinstreuer-2013/analyze.py \
    docs/case-studies/kleinstreuer-2013 results/kleinstreuer-2013 \
    --paper /path/to/pcbi.1002996.pdf                                 # the Fig. 1 comparison
```

`analyze.py` writes `figures/`, `data/` and [figures/summary.md](figures/summary.md).
With `--paper` it crops the six panels of the article's Fig. 1 out of the PDF (which is
not in the repository; it needs `pdftoppm`), scores them with the same measures as our
snapshots, and puts the two side by side.

[`metrics.py`](metrics.py) computes AngioTool's measures from a snapshot rather than from
an image: the explant outline, the vessel area and what percentage of the explant it is,
the junctions and their density, the skeleton's length, the end points, the vessel
segments and the lacunarity. Two of AngioTool's conventions matter and are followed: a
measure is taken **inside the explant**, the filled convex outline of the vessel mask, not
over the whole lattice; and lacunarity is `⟨S²⟩/⟨S⟩² − 1` averaged over box sizes.
Before the thinning the mask is opened at one cell radius and its specks and pinholes
dropped, which stands for AngioTool's vessel-diameter filtering — without it the skeleton
of a lattice mask sprouts a spur at every rough edge and the junction count doubles.

## What the engine gained

| Part | Where |
|---|---|
| the 2D hexagonal lattice (`lattice: hexagonal`), with CompuCell3D's length, surface and volume factors | [§21.5](../../mathematical-model.md#215-the-two-dimensional-hexagonal-lattice) |
| bilinear field coupling (`coupling`) | [§21.1](../../mathematical-model.md#211-coupled-fields) |
| sources applied once per MCS instead of once per solver step (`secretion_once_per_mcs`) | [§21.2](../../mathematical-model.md#212-secretion-once-per-monte-carlo-step) |
| secretion where two types touch, `no_diffuse_to`, `no_decay_in` | [§21.3](../../mathematical-model.md#213-secretion-on-contact-and-sites-a-field-stays-out-of) |
| behaviour conditioned on the shared border and on sums of fields, on a steppable stride | [§21.4](../../mathematical-model.md#214-shared-surface-in-bonds-own-surface-in-surface-units) |
| the uniform box initializer, cycled or shuffled | [§21.6](../../mathematical-model.md#216-seeding-a-box-uniformly) |

Tests: [`tests/vasculogenesis.rs`](../../../crates/tissue-sim-core/tests/vasculogenesis.rs)
(15) and [`tests/hexagonal.rs`](../../../crates/tissue-sim-core/tests/hexagonal.rs) (9).

## The plexus over time (Fig. 1)

![The control over time, ours above and the article's Fig. 1 below](figures/fig1-plexus.png)

The six panels of the article's Fig. 1 were cropped from the PDF, reduced to the model's
300 × 300 lattice, classified by colour and scored with the same code as our snapshots,
so the two columns below are the same measure of the same thing. At 0 MCS the seeding is
625 separate cells, which is not a network, so the skeleton measures start at 500.

| MCS | vessels % (ours) | vessels % (paper) | length mm (ours) | length mm (paper) | junctions (ours) | junctions (paper) | lacunarity (ours) | lacunarity (paper) |
|---|---|---|---|---|---|---|---|---|
| 500 | 37.9 | 38.8 | 4.08 | 6.55 | 40 | 68 | 0.486 | 0.502 |
| 1000 | 43.1 | 44.6 | 5.14 | 6.74 | 60 | 70 | 0.435 | 0.456 |
| 3000 | 50.8 | 50.6 | 6.18 | 6.99 | 75 | 70 | 0.382 | 0.411 |
| 10000 | 54.9 | 51.9 | 5.73 | 6.79 | 82 | 63 | 0.367 | 0.406 |

The plexus closes at the article's rate and settles where the article's settles: the
cords coarsen, the lacunae open and then stop changing after about 3000 MCS. Ours is
slightly denser at the end (54.9 % against 51.9 %) and the skeleton is shorter and has
more junctions, which says our cords are a little thicker and a little more tangled than
theirs at the same vessel area.

## The seven signals (Fig. 2)

The article's Fig. 2 prints a colour bar for each field. Ours, at about 5000 MCS:

| Field | ours: highest | paper: highest |
|---|---|---|
| VEGF165 (`vegf_ext`) | 0.400 | 0.371 |
| VEGF121 (`vegf_sol`) | 0.523 | 0.563 |
| CCL2 | 0.305 | 0.350 |
| CXCL10 | 0.198 | 0.225 |
| sVEGFR1 (`sol_flt1`) | 0.108 | 0.113 |
| Protease | 0.496 | 0.496 |
| TIE2 | 0.205 | 0.210 |

Every one is within 13 % of the published range, with no field fitted: the secretion
rates, diffusion constants and decay constants are the article's Table 4 throughout.
This is what settled the secretion reading of [§21.2](../../mathematical-model.md#212-secretion-once-per-monte-carlo-step):
applying the sources on every solver step instead puts the same seven fields 1.6 to 4.0
times over these colour bars.

## 5HPP-33 (Fig. 8)

![The three exposures, ours above and the article's Fig. 8A below](figures/fig8a-exposures.png)

![Our 30 seeds per condition against the article's](figures/fig8-exposure.png)

30 seeds per condition, scored at 10 000 MCS, beside the article's own AngioTool table
(supplement S1–S4, 30 runs per condition):

| Measure | control (ours) | control (paper) | low 4.44 µM (ours) | low (paper) | high 40 µM (ours) | high (paper) |
|---|---|---|---|---|---|---|
| Vessels percentage area | 55.1 ± 1.3 | 57.5 ± 1.8 | 53.4 ± 1.3 | 62.3 ± 1.4 | 25.5 ± 1.2 | 28.7 ± 2.1 |
| Total number of junctions | 79.2 ± 6.9 | 51.4 ± 8.2 | 81.1 ± 7.9 | 64.4 ± 6.5 | 6.3 ± 2.6 | 65.8 ± 11 |
| Total number of end points | 40.2 ± 5.2 | 21.7 ± 5.3 | 40.7 ± 5.8 | 14.0 ± 2.9 | 75.6 ± 11 | 160 ± 17 |
| Number of vessel segments | 2.2 ± 1.1 | ≈ 2 | 4.1 ± 2.0 | ≈ 2 | 237 ± 14 | ≈ 58 |
| Average lacunarity | 0.355 ± 0.021 | 0.0878 ± 0.0095 | 0.372 ± 0.022 | 0.0658 ± 0.0074 | 0.741 ± 0.072 | 0.251 ± 0.041 |

The article's headline result reproduces. At the high concentration the plexus does not
form: the vessel density falls to 25.5 % of the explant against the article's 28.7 %, the
network breaks into hundreds of disconnected pieces where the control is one, the end
points multiply and the lacunarity doubles. The explant itself is larger, as in the
article, because the cells disperse instead of joining up. Nothing here was fitted: the
only differences between the three projects are the parameter changes of the article's
Table 5.

Three things do not match, and the figures keep them visible rather than hiding them:

* **The low concentration.** The article reports a denser, more branched plexus than the
  control (62.3 % against 57.5 %, p < 0.001). Ours is flat to slightly thinner (53.4 %
  against 55.1 %), though the junctions do rise. The low-dose file changes eleven
  parameters at once, and one of them is a change of rule: both exposure steppables count
  the shared surface against stalk cells only, where the control counts stalk, tip and
  mural cells. We keep each file as published and report what it does.
* **Junctions in the broken network.** The article's junction count *rises* at the high
  concentration (65.8 against 51.4); ours collapses to 6.3. Both describe the same
  picture. Hundreds of isolated cell-sized pieces have no junctions at all once the
  segmentation drops features smaller than a cell, which is what our `cleaned` mask does;
  AngioTool, thinning a rendered image, skeletonises each blob and counts the branch
  points inside it. The disagreement is in the measure, not in the plexus.
* **Absolute areas, lengths and lacunarity.** The article's AngioTool table is on another
  scale than ours: its explant areas imply a pixel of about 5 µm rather than the model's
  3 µm site, and its lacunarity runs four times lower than the gliding-box value here.
  Scoring the article's own Fig. 1 panels with our code gives our numbers, not AngioTool's
  (`data/fig1-digitised.csv`), so these are calibration and definition differences. Only
  the dimensionless measures are compared above; `figures/fig8-exposure.png` marks the
  two panels where the paper's scale is not comparable.

## What the hexagonal lattice and the coupling are worth

| Variant | vessels % area | junctions | end points | segments | average lacunarity |
|---|---|---|---|---|---|
| the model (hexagonal, coupled; n = 30) | 55.1 | 79 | 40 | 2.2 | 0.355 |
| the same on a square lattice (n = 5) | 63.5 | 92 | 43 | 3.4 | 0.313 |
| the same without the coupling terms (n = 30) | 57.4 | 92 | 37 | 2.0 | 0.326 |
| the article (n = 30) | 57.5 | 51 | 22 | ≈ 2 | 0.088 |

The lattice is not cosmetic here. A compact cell of V sites has ≈ 6.93·√V face bonds on a
hexagonal lattice and ≈ 4·√V on a square one, so the article's quiescence threshold of 26
shared bonds is two thirds of a 30-site cell's border on the first and more than its whole
border on the second: on a square lattice the brake on growth never engages, and the
plexus comes out denser (63.5 % against 55.1 %).

![VEGF165 with the coupling terms, without them, and with the sources on every solver step](figures/coupling.png)

The two `CouplingTerm`s on VEGF165 are a mild net sink: sVEGFR1 sequesters more than the
proteases release, the mean field is about half the uncoupled one, and the plexus is
within a couple of percent either way. They are also the sharpest check on the secretion
reading. Applied on every solver step, the same two published terms take VEGF165 past
10⁴⁸ within 1500 MCS:

| Run | at 1500 MCS: mean | highest | at 10 000 MCS: mean | highest |
|---|---|---|---|---|
| the model (coupled, sources once per MCS) | 0.0493 | 0.351 | 0.0598 | 0.325 |
| no coupling | 0.0913 | 0.469 | 0.117 | 0.544 |
| coupled, sources on every solver step | 2.7e+45 | 2.2e+48 | — | — |

## Still open

* The low concentration does not thicken the plexus the way the article reports.
* Our cords carry about 1.5 times the article's junctions and end points at the same
  vessel area, on the article's own panels as well as on our runs, so part of this is our
  skeleton and part is a slightly more tangled plexus.
* AngioTool's settings are not recorded in the article, so the vessel-diameter filtering
  here (an opening at one cell radius) is a reading, and the absolute scale of its table
  cannot be reconciled with a 3 µm site.
