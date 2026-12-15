# Case study: Beltman et al. (2007), the lymph node T cell area

J. B. Beltman, A. F. M. Marée, J. N. Lynch, M. J. Miller & R. J. de Boer, "Lymph node
topology dictates T cell migration behavior", *J. Exp. Med.* **204**, 771–780 (2007).

The paper models naive T cells and dendritic cells (DCs) in a 100 µm periodic cube
packed with a static reticular network (RN) of rods, with a three-dimensional Cellular
Potts Model. T cells have one rule beyond adhesion and volume: a *target direction*
that biases where they extend, renewed every Δt from their own displacement. The paper
shows that this rule, in the crowded node, gives the observed motility (persistent
over minutes, a random walk beyond, large velocity fluctuations) without any internal
clock, predicts small turbulent T cell streams, and estimates scanning rates.

<!-- RESULTS -->

## Model

[`projects/beltman-2007/beltman-2007.yaml`](../../../projects/beltman-2007/beltman-2007.yaml)
holds every value; the comments mark each as given by the paper **[P]**, chosen **[A]**
or corrected **[C]**. 1 site = 1 µm³, 1 MCS = 1 s.

| Paper | TissueSim |
|---|---|
| 100³ µm torus, J summed over the 26 neighbours | `width/height/depth: 100`, `periodic`, `neighbor_order: 3` |
| T = 5 × 10⁵, θ = 0 (acceptance 1 if ΔH < −θ, else e^−(ΔH+θ)/T) | `temperature: 5e5`; θ = 0 is the Metropolis rule (ΔH = 0 is accepted in both) |
| 1 MCS (every position considered once) = 1 s | `attempts_per_site_per_mcs: 1` |
| Table I energies; ECM is the medium | `adhesion_matrix` (J_DC,T corrected, below) |
| λ_v = 5 × 10⁵, V = 150 (T), 2200 (DC) | `volume_constraint`, `target_cell_areas` |
| DC surface: λ_p = 600, P = 12 000, surface = non-DC Moore neighbours summed over DC sites | `surface_constraint` with `lambda_by_type: {dc: 600}` (the bond count over the 26 neighbours is that sum) |
| ΔH = −μ cos α, μ = μ_max e^−ρ(1−cos β), μ_max = 6 × 10⁶, Δt = 20 s, ρ = 3 | `persistence` ([model §17.1](../../mathematical-model.md#171-persistence)) |
| Static RN: 3000 rods, radius 1 µm, height 20 µm, random position and orientation (≈ 17 % of space) | `initialization.scatter.rods` and `frozen_types: [rn]`; the rods hold 17.2 % of the sites |
| 30 + 3000 T cells, 10 + 135 DCs, placed as 27 µm³ blocks that grow | `initialization.scatter: {side: 3, counts: {t_cell: 3030, dc: 145}}` |
| Measurements start after 400 s; centres every 10 s | the runner below |

Labelled and unlabelled cells differ only in labelling; every observable here uses all
T cells and DCs.

### What the paper gets wrong or leaves open

* **J_DC,T.** Table I prints J_DC,T = 5.03 × 10⁶. The same table gives the surface
  tension γ_T,DC = J_DC,T − (J_T,T + J_DC,DC)/2 = −2 × 10³, and the text says T cells
  "have a small preference to adhere to DCs". Only J_DC,T = 5.03 × 10⁵ satisfies both
  (5.03 × 10⁶ would give γ = +4.5 × 10⁶, a strong repulsion). The project uses
  5.03 × 10⁵ **[C]**.
* **Scanning rates in the text and in Fig. 4.** The text's "DCs scan 3000 T cells per
  hour (2000 unique) … T cells scan 150 DCs per hour (100 unique)" are twice Fig. 4B–C
  at the default μ_max. They are the values of Fig. 4D–E at a DC surface of 24 000: the
  sentence before them is about DCs with "a realistic surface area to volume ratio …
  approximately threefold larger than a spherical cell", while the default surface,
  12 000, is 1.58 times a sphere's. The comparison below uses Fig. 4 at each surface.
* **Retractions.** The paper describes the bias for *extensions* ("Extensions of
  lattice sites that are approximately in this direction are more likely than other
  extensions"), and calls α the angle to "the considered displacement vector (the
  vector given by the coordinate of the position whose modification is considered and
  the mean position of the cell)". Whether a T cell that *loses* a site is biased too
  is not said, here or in the later papers of the group that reuse the model (Vroomans
  et al. 2012, *PLoS Comput. Biol.* 8, e1002763). TissueSim offers both
  (`retractions: false | true`); the experiments below decide.
* **Not stated:** how contacts are sampled (every MCS or every 10 s), whether "at least
  one direct neighbor" means a face or any of the 26 neighbours, the neighbour set of
  copy proposals, whether the Hamiltonian's double sum counts a bond once or twice, the
  run lengths of Figs. 2, 3 and 4A, and the random seeds.

## Running it

```bash
cargo build --release -p tissue-sim-core --example beltman_2007
# one run: tracks, contacts and views in OUT_DIR (≈ 8 min for the 40-min default on one core)
./target/release/examples/beltman_2007 projects/beltman-2007/beltman-2007.yaml OUT_DIR [--seed N] [--mcs N]
python3 docs/case-studies/beltman-2007/analyse.py OUT_DIR data/default-s1.json
python3 docs/case-studies/beltman-2007/plot.py figures/ data/
```

[`make_variants.py`](make_variants.py) writes the variant projects of
[`projects/beltman-2007/variants/`](../../../projects/beltman-2007/variants/) (Δt,
network density, μ_max and DC surface sweeps). [`data/paper.json`](data/paper.json)
holds the paper's values, read from its figures.

## Calibration: the rules the paper leaves open

The first full-scale runs (extension-only bias, the default parameters) matched the
paper's contact durations and total scanning rates, but T cells crawled at 3.8 µm/min
instead of about 11, with M ≈ 9 µm²/min instead of 102. Their direction was not the
problem: successive 20-s displacements kept cos β = 0.87 on average, so μ stayed at
0.75 μ_max. The cells were persistent but slow, so the drive per MCS was too weak.
Each open rule was then tested alone (Δt = 20 s, 15-min runs, seed 1):

| Variant | Speed (µm/min) | M (µm²/min) | Mean contact (min) | DC scans/h, total / unique |
|---|---|---|---|---|
| extensions only, 26-neighbour proposals | 3.8 | 8–9 | 1.31 | 1508 / 400 |
| extensions only, 18-neighbour proposals | 3.8 | 8–10 | 1.12 | 1556 / 544 |
| extensions only, face proposals | 3.8 | 8–9 | 1.17 | 1466 / 525 |
| extensions only, each bond counted twice | 0.8 | 0 | 0.83 | 600 / 188 |
| **extensions and retractions** | **9.4** | **52–60** | 0.86 | 2644 / 1353 |
| paper | ≈ 11 | 102 | 1.3 | 1580 / 1240 |

Counting each bond twice (the Hamiltonian's double sum read literally) doubles every J
and freezes the cells, so the paper's J are per bond, counted once. The proposal
neighbourhood changes nothing. Biasing retractions as well, the reading in which every
copy is weighed by the shift of the cell's centre it causes, is the one change that
gives the paper's motility.

<!-- CALIBRATION -->
