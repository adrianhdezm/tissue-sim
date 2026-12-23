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
