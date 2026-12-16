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

## Summary

TissueSim reproduces most of the paper with its published parameters plus one fitted
value, once four details the paper does not state are settled by experiment:

* an MCS is a **sweep** over all sites in random order ("after which all positions in
  the lattice have been considered for updating"), not N draws with replacement;
* the bias −μ cos α acts on **retractions** as well as extensions;
* the target direction and β come from the displacement between **exact centres**;
* a cell that moved **less than 1.5 µm** in Δt has stopped and takes a **new random
  direction** at full μ_max (the restart is Artistoo's re-implementation rule; the
  threshold is the one value fitted, to Fig. 2A).

With them, the default model (`beltman-2007.yaml`) gives, as in the paper:

* **Fig. 2A at Δt = 5, 15 and 20 s.** At Δt = 5 s the cells barely persist (19 µm in
  25 min, paper 19.5); at Δt = 15 and 20 s they walk persistently (82 and 97 µm, paper
  82 and 108). The paper's 30-cell means are uncertain by about ±15 % (2 standard
  errors), so 97 against 108 is within it. Speed 11.3 µm/min (paper ≈ 11), persistence
  time 1.9 min (≈ 2).
* **Speed rising smoothly with μ_max (Fig. 4B)**, from 0.5 µm/min at μ = 0 to 11.2 at
  6 × 10⁶, within 0.5 µm/min of the paper at every μ_max. Exact centres with no stop
  rule match the paper at every point (0.5 … 10.9 against 0.4 … 11.0).
* **Streams in the default network (Fig. 3)**, within about 7°.
* **Contacts (Fig. 4A)**: mean 1.08 min (paper 1.3), 1.88 min for those longer than a
  minute (1.9), longest about 9 min (≈ 10), and the hump of the duration histogram.
  Unique scanning rates at the default parameters within 5 % (1304 T cells per DC and
  62 DCs per T cell per hour; paper 1240 and 59). A DC with three times a sphere's
  surface touches 77 T cells at a time over 39 % of its surface (paper: 75 and about
  40 %).

Not reproduced:

* **Δt = 10 s** (Fig. 2A) lies between the two branches: 60 µm in 25 min against the
  paper's 24. A weaker restart fixes it (32 µm) but freezes Δt = 5 s; no rule tried
  gets all four intervals.
* **M at Δt = 20 s** is 74 µm²/min (paper 102; the text gives "50–100"). M = ⟨x⟩²/6t
  squares the 10 % gap in displacement.
* **Streams in sparser networks** (1000 rods, no rods) are about 10° stronger in time
  than the paper's: at the paper's lower μ_max for those runs, our cells move at 10.9
  and 12.2 µm/min.
* **Total scanning rates** run about 20 % above the paper's at the same speed, and
  **large DCs scan too much**: above the default DC surface, T cells speed up (to
  13.7 µm/min at 24 000) and every rate rises faster than the paper's.

| Figure | Default model | Comparison models |
|---|---|---|
| Fig. 1 (snapshots) | Reproduced qualitatively ([fig1.png](figures/fig1.png)) | – |
| Fig. 2A (displacement, Δt) | **Δt = 5, 15, 20 s reproduced** (19, 82, 97 µm; paper 19.5, 82, 108); Δt = 10 s 60 µm (24) | Rounded centres: 23, 52, 73, 88 µm. Exact centres, no stop: no switch (72, 83, 91, 99) |
| Fig. 2C (tracks) | Reproduced qualitatively | – |
| Fig. 3 (streams) | 3000 rods within about 7°; 1000 and no rods: space within about 9°, time about 10° too correlated | – |
| Fig. 4A (contact durations) | Mean 1.08 min (paper 1.3), over 1 min 1.88 (1.9); hump at 80–100 s | – |
| Fig. 4B, C (scanning against speed) | Speed within 0.5 µm/min at every μ_max; unique rates within about 10 % from 3 × 10⁶ up, totals about 20 % high | Exact centres: **speed against μ_max reproduced** at every point |
| Fig. 4D, E (scanning against DC surface) | Unique within about 5 % up to the default surface, totals 15–20 % high; above it too high | – |
| Fig. 5 (velocity fluctuations) | Reproduced qualitatively ([fig5.png](figures/fig5.png)); speeds fluctuate more slowly than the paper's | – |
| Text: DC with three times a sphere's surface | 77 T cells at a time (paper 75), 39 % of its surface (paper 40 %) | – |

What matches, and what does not, at a glance (drawn by
[`summary_figures.py`](summary_figures.py); open circles are the paper's values):

![What TissueSim reproduces](figures/matches.png)

![What TissueSim does not reproduce](figures/mismatches.png)

The figures of each panel of the paper follow.

![Figs. 1 and 2C](figures/fig1.png)

![Fig. 2A](figures/fig2.png)

![Fig. 3](figures/fig3.png)

![Fig. 4](figures/fig4.png)

![Fig. 5](figures/fig5.png)

## Results

All tables are generated by [`tables.py`](tables.py) from the analysed runs in
[`data/runs/`](data/runs/); the paper's values are in parentheses or in their own
column, read from its figures ([`data/paper.json`](data/paper.json)).

<!-- TABLES (generated by tables.py) -->

### Default model (3 seeds, 40 min each; mean ± s.d. over seeds)

| Observable | TissueSim | Paper |
|---|---|---|
| Mean speed over 10-s steps (µm/min) | 11.3 ± 0.0 | ≈ 11 (Fig. 4B at μ_max = 6 × 10⁶) |
| 10-s speeds, 5th–95th percentile (µm/min) | 4 – 20 | 0–25 (text), peaks to 30 (Fig. 5B) |
| Motility coefficient M, slope of ⟨x⟩ against √t (µm²/min) | 74 ± 7 | 102 (Fig. 2A); 50–100 (text) |
| Motility coefficient M, ⟨x²⟩/6t at 10–25 min (µm²/min) | 69 ± 1 | – |
| Persistence time P, Fürth fit (min) | 1.9 ± 0.5 | ≈ 2 (text) |
| Mean displacement at 25 min (µm) | 97 ± 2 | 108 (Fig. 2A) |
| Mean contact duration (min) | 1.08 ± 0.00 | 1.3 (text) |
| Mean of contacts longer than 1 min (min) | 1.88 ± 0.01 | 1.9 (text) |
| Longest contact (min) | 9.0 ± 1.3 | ≈ 10 (text) |
| T cells touching a DC at a time (26 neighbours) | 40 ± 0 | – |
| Share of DC surface on T cells | 0.43 ± 0.00 | – |

### Fig. 2A: the target-direction interval Δt (mean displacement at 25 min, µm; Δt = 20 s is the default model)

| Δt | default model | rounded centres | exact centres | paper | M (µm²/min), default / rounded / exact / paper | speed (µm/min), default / rounded / exact |
|---|---|---|---|---|---|---|
| 5 s | 19 ± 0 | 23 ± 0 | 72 ± 1 | 19.5 | 2 / 3 / 37 / 3 | 9.4 / 8.4 / 13.8 |
| 10 s | 60 ± 1 | 52 ± 1 | 83 ± 1 | 24 | 25 / 20 / 49 / 4 | 12.6 / 9.6 / 12.2 |
| 15 s | 82 ± 0 | 73 ± 1 | 91 ± 1 | 82 | 50 / 40 / 65 / 55 | 11.7 / 9.9 / 11.3 |
| 20 s | 97 ± 2 | 88 ± 1 | 99 ± 1 | 108 | 74 / 62 / 77 / 102 | 11.3 / 10.0 / 10.9 |

The default model: displacements between exact centres, and a cell that moved less than 1.5 µm in Δt has stopped and takes a random direction. Rounded centres: the displacement between centres rounded to sites, a zero displacement a stop (the previous default). Exact centres: no stop rule. All use the paper's μ_max and the permutation sweep; mean ± s.d. over seeds. The displacement of single cells at 25 min spreads by 38 µm (s.d.), so a mean over the paper's 30 labelled cells is uncertain by about ±7 µm.

### Fig. 3: streams, minutes 60–100 of 100-min runs (angle between displacement vectors, °)

| Network | 0.8 diam. | 1.0 diam. | 1.5 diam. | 2.0 diam. | 3.0 diam. | 5.0 diam. | 10.0 diam. | 1 min | 2 min | 3 min | 5 min | 10 min | 14 min |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 3000 rods, 145 DCs | 81 (78) | 83 (79) | 87 (83) | 88 (86) | 89 (89) | 90 (90) | 90 (90) | 75 (72) | 83 (80) | 85 (84) | 87 (82) | 88 (83) | 89 (86) |
| 1000 rods, 195 DCs | 52 (51) | 53 (52) | 59 (58) | 61 (60) | 63 (61) | 64 (63) | 65 (64) | 51 (64) | 55 (68) | 57 (71) | 58 (72) | 60 (71) | 61 (70) |
| no rods, 220 DCs | 21 (25) | 22 (24) | 25 (29) | 27 (31) | 28 (33) | 29 (35) | 29 (38) | 22 (34) | 25 (37) | 26 (40) | 27 (41) | 27 (41) | 27 (40) |

TissueSim (paper, read from the figure).

### Fig. 4B, C: scanning against T cell speed (μ_max = 0 … 6 × 10⁶, 15 min)

| μ_max (10⁶) | speed (µm/min) | T cells per DC per h, total / unique | paper | DCs per T cell per h, total / unique | paper |
|---|---|---|---|---|---|
| 0 | 0.5 (0.4) | 158 / 30 | 120 / 20 | 8 / 1 | 6 / 1 |
| 1 | 1.1 (0.6) | 230 / 53 | 160 / 45 | 11 / 3 | 8 / 2 |
| 2 | 2.8 (2.3) | 486 / 154 | 330 / 200 | 23 / 7 | 16 / 10 |
| 3 | 5.0 (4.5) | 842 / 378 | 600 / 410 | 40 / 18 | 28 / 19 |
| 4 | 7.0 (6.5) | 1198 / 663 | 900 / 650 | 57 / 32 | 43 / 31 |
| 5 | 9.1 (8.8) | 1538 / 977 | 1230 / 930 | 74 / 47 | 59 / 45 |
| 6 | 11.2 (11.0) | 1896 / 1304 | 1580 / 1240 | 91 / 62 | 75 / 59 |

Means over 3 seeds.


### Fig. 4D, E: scanning against the DC target surface (15 min)

| DC surface | speed (µm/min) | T cells per DC per h, total / unique | paper | DCs per T cell per h, total / unique | paper |
|---|---|---|---|---|---|
| 8000 | 10.7 | 1265 / 968 | 1080 / 920 | 61 / 46 | 52 / 44 |
| 10000 | 10.9 | 1496 / 1089 | 1290 / 1060 | 72 / 52 | 61 / 51 |
| 12000 | 11.2 | 1896 / 1304 | 1580 / 1240 | 91 / 62 | 75 / 59 |
| 14000 | 11.7 | 2310 / 1525 | 1880 / 1450 | 111 / 73 | 90 / 69 |
| 16000 | 12.2 | 2772 / 1776 | 2030 / 1520 | 133 / 85 | 97 / 73 |
| 18000 | 12.7 | 3325 / 2051 | 2410 / 1770 | 159 / 98 | 115 / 85 |
| 20000 | 13.1 | 3942 / 2328 | 2530 / 1760 | 189 / 111 | 121 / 84 |
| 22000 | 13.5 | 4592 / 2585 | 2850 / 1940 | 220 / 124 | 137 / 93 |
| 24000 | 13.7 | 5280 / 2815 | 3230 / 2120 | 253 / 135 | 154 / 101 |

Means over 3 seeds.


### Speed against μ_max: the three models (15 min)

| μ_max (10⁶) | default model (µm/min) | rounded centres | exact centres | paper | unique T cells per DC per h, default / exact centres | paper |
|---|---|---|---|---|---|---|
| 0 | 0.5 ± 0.0 | 0.5 ± 0.0 | 0.5 ± 0.0 | 0.4 | 30 / 31 | 20 |
| 1 | 1.1 ± 0.0 | 0.9 ± 0.0 | 0.6 ± 0.0 | 0.6 | 53 / 46 | 45 |
| 2 | 2.8 ± 0.0 | 2.0 ± 0.0 | 2.4 ± 0.0 | 2.3 | 154 / 243 | 200 |
| 3 | 5.0 ± 0.0 | 3.4 ± 0.0 | 4.5 ± 0.0 | 4.5 | 378 / 466 | 410 |
| 4 | 7.0 ± 0.0 | 5.4 ± 0.0 | 6.6 ± 0.0 | 6.5 | 663 / 711 | 650 |
| 5 | 9.1 ± 0.0 | 7.7 ± 0.0 | 8.7 ± 0.0 | 8.8 | 977 / 977 | 930 |
| 6 | 11.2 ± 0.0 | 10.0 ± 0.0 | 10.9 ± 0.0 | 11.0 | 1304 / 1281 | 1240 |

### The text's "realistic" DC (surface 24 000, three times a sphere's)

| Observable | TissueSim | Paper (text) |
|---|---|---|
| T cells touching a DC at a time | 77 | 75 |
| Share of DC surface on T cells | 0.39 | 0.4 |
| T cells per DC per hour, total / unique | 5280 / 2815 | 3000 / 2000 |
| DCs per T cell per hour, total / unique | 253 / 135 | 150 / 100 |

<!-- /TABLES -->

## How each observable is measured

[`analyse.py`](analyse.py) follows the paper's Methods: centres every 10 s from 400 s
on; the mean displacement from the starting position against √t (Fig. 2A); M from the
slope s of that line between 9 and 25 min (M = s²/6, the paper's "M = ⟨x⟩²/6t") and
from ⟨x²⟩/6t; the angle between the 10-s displacement vectors of every two T cells
against their distance (Fig. 3A, bins of 0.05 cell diameters of 6.6 µm); the same
between samples that pass within 3 µm of a fixed location (the T cells' positions at
the start), against their time difference (Fig. 3B, bins of 10 s); speeds over 10-s
steps and their autocorrelation (Fig. 5).

**Contacts.** A T cell and a DC are in contact while they share a face, checked every
10 s; a contact seen in k samples lasts 10k s. Scans and durations count the contacts
that begin within the window: a contact already present at its start began at an
unknown time (it would credit a still DC with every T cell it touches at t = 0). The runner also records contacts over
all 26 neighbours and every second; of the four definitions, faces every 10 s comes
closest to the paper on every measure (mean duration, histogram, scanning rates at all
speeds), and it is the natural reading of "at least one direct neighbor" with positions
"registered each 10 s". Checked every second, brief flickering contacts double the
total scanning rates and halve the mean duration (0.9 min).

**Steady state.** Without the network, T cells organise into one global stream
gradually: their polarisation (the length of the mean unit displacement) grows from
0.03 to 0.76 over the first 40 minutes. Fig. 3 is therefore compared on minutes 60–100
of 100-minute runs; the default network stays at a polarisation of 0.13 throughout
(local streams only). The paper does not give its run lengths.

## Deviations, and what they show

* **Δt = 10 s.** The paper's slow curves for Δt = 5 and 10 s are nearly the same
  (M = 3 and 4), as if its cells kept near-full speed but re-randomised their direction
  at every update. Here a fast cell moves about 1.9 µm in 10 s, and its displacements
  spread too widely for a threshold to stop it at 10 s but not at 15 s: about half the
  cells keep moving persistently at Δt = 10 s (60 µm in 25 min). The simulated cells'
  speeds also decorrelate more slowly than the paper's (Fig. 5): their motion is
  smoother over seconds, which points the same way.
* **The fast branch.** At Δt = 20 s the default model reaches 97 µm in 25 min and
  M = 74 µm²/min (paper 108 and 102). No rule tried goes above the exact-centre level
  of about 100 µm. Single cells' 25-min displacements spread by about 40 % of their
  mean, so the paper's mean over 30 labelled cells is uncertain by about ±15 %
  (2 standard errors), and 97 against 108 lies within it. With rounded centres, the
  previous default, the gap was outside it (88 µm, M = 62): rounding adds about 10° of
  noise to the 20-s direction and costs 10 % of the speed (second follow-up, below).
* **Streams in sparser networks.** The paper lowers μ_max for 1000 rods and no rods
  (4.5 and 4 × 10⁶), presumably to keep the speed. Here those runs move at 10.9 and
  12.2 µm/min, and their streams are about 10° more persistent in time than the
  paper's. Rounded centres, about 1 µm/min slower, came within about 8°.
* **Scanning.** Unique rates match within about 10 % at the paper's speeds, but total
  rates run about 20 % high at the same speed: our T cells touch the same DC again more
  often. T cells also speed up as the DC surface grows (10.7 to 13.7 µm/min), because
  large DCs spread into thin, soft tentacles (J_DC,ECM is tiny) that T cells cross
  easily; this drives most of the excess scanning above the default surface. The paper
  gives no speeds for those runs. At the smallest target, 8000, a DC settles near
  10 500, the minimum for 2200 sites among packed cells.
* **Fragments and lost cells.** Cells may fragment (as in the paper, there is no
  connectivity constraint); about 9 % of T cells carry a site or two left behind,
  mostly held in pockets of the frozen network. The engine rebuilds the centres of
  motile cells every MCS, so a fragment far away cannot corrupt them (§17.1 of the
  model). In 9 of the 63 runs of the default model and its variants, one T cell of
  3030 was squeezed out.

## Model

[`projects/beltman-2007/beltman-2007.yaml`](../../../projects/beltman-2007/beltman-2007.yaml)
holds every value; the comments mark each as given by the paper **[P]**, chosen **[A]**,
corrected **[C]** or fitted to Fig. 2A **[F]**. 1 site = 1 µm³, 1 MCS = 1 s.

| Paper | TissueSim |
|---|---|
| 100³ µm torus, J summed over the 26 neighbours | `width/height/depth: 100`, `periodic`, `neighbor_order: 3` |
| T = 5 × 10⁵, θ = 0 (acceptance 1 if ΔH < −θ, else e^−(ΔH+θ)/T) | `temperature: 5e5`; θ = 0 is the Metropolis rule (ΔH = 0 is accepted in both) |
| 1 MCS ("after which all positions in the lattice have been considered for updating") = 1 s | `attempts_per_site_per_mcs: 1` and `sweep: permutation`: every site once per MCS, in a new random order ([model §17.2](../../mathematical-model.md#172-permutation-sweep)) |
| Table I energies; ECM is the medium | `adhesion_matrix` (J_DC,T corrected, below) |
| λ_v = 5 × 10⁵, V = 150 (T), 2200 (DC) | `volume_constraint`, `target_cell_areas` |
| DC surface: λ_p = 600, P = 12 000, surface = non-DC Moore neighbours summed over DC sites | `surface_constraint` with `lambda_by_type: {dc: 600}` (the bond count over the 26 neighbours is that sum) |
| ΔH = −μ cos α, μ = μ_max e^−ρ(1−cos β), μ_max = 6 × 10⁶, Δt = 20 s, ρ = 3 | `persistence` ([model §17.1](../../mathematical-model.md#171-persistence)) with the paper's values, `retractions: true`, `on_stop: random`, `restart: 1` **[A]** and `min_displacement: 1.5` **[F]** (the `rounded-*` variants: `lattice_positions: true` and no threshold; the `exact-*` variants: no threshold) |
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
* **Positions.** Whether the "mean position of the cell", whose displacement renews
  the target direction, is exact or held in integer lattice coordinates is not said.
  It decides whether Fig. 2A has its switch (below).
* **Not stated:** how contacts are sampled (every MCS or every 10 s), whether "at least
  one direct neighbor" means a face or any of the 26 neighbours, the neighbour set of
  copy proposals, whether the Hamiltonian's double sum counts a bond once or twice, the
  run lengths of Figs. 2, 3 and 4A, and the random seeds.

## How the model was settled

This section records the experiments in the order they were run. Until the follow-up
at its end, the model drew sites with replacement and μ_max was calibrated (to
7.5 × 10⁶) to make up the speed; the follow-up showed the permutation sweep accounts for
that deficit, and the default model now uses the paper's μ_max.

The first full-scale runs (extension-only bias, the default parameters) matched the
paper's contact durations and total scanning rates, but T cells crawled at 3.8 µm/min
instead of about 11, with M ≈ 9 µm²/min instead of 102. Their direction was not the
problem: successive 20-s displacements kept cos β = 0.87 on average, so μ stayed at
0.75 μ_max. The cells were persistent but slow, so the drive per MCS was too weak.
Each open rule was then tested alone (Δt = 20 s, 15-min runs, seed 1):

| Variant | Speed (µm/min) | M (µm²/min) | Mean contact (min)¹ | DC scans/h, total / unique¹ |
|---|---|---|---|---|
| extensions only, 26-neighbour proposals | 3.8 | 8–9 | 1.31 | 1508 / 400 |
| extensions only, 18-neighbour proposals | 3.8 | 8–10 | 1.12 | 1556 / 544 |
| extensions only, face proposals | 3.8 | 8–9 | 1.17 | 1466 / 525 |
| extensions only, each bond counted twice | 0.8 | 0 | 0.83 | 600 / 188 |
| **extensions and retractions** | **9.4** | **52–60** | 0.86 | 2644 / 1353 |
| paper | ≈ 11 | 102 | 1.3 | 1580 / 1240 |

¹ Contacts over the 26 neighbours, checked every second (the definition used before the
comparison of definitions below); the paper's values are for its own definition.

Counting each bond twice (the Hamiltonian's double sum read literally) doubles every J
and freezes the cells, so the paper's J are per bond, counted once. The proposal
neighbourhood changes nothing. Biasing retractions as well, the reading in which every
copy is weighed by the shift of the cell's centre it causes, is the one change that
gives the paper's motility.

**The switch with Δt.** With exact centres and biased retractions, M rises smoothly
with Δt (30, 42, 52, 63 µm²/min for Δt = 5, 10, 15, 20 s) where the paper's jumps
between 10 and 15 s (3, 4, 55, 102). The μ diagnostics showed why: a cell follows a new
direction within a few seconds, so its displacement over any Δt agrees with its target
and μ never collapses (median μ ≈ 0.8 μ_max at every Δt). A switch needs short-period
displacements that disagree with the target: measured between centres rounded to sites,
as a program holding positions as integers would, a cell that moves about a site in 5–10
s gets a coarse or zero displacement, μ collapses and the cell stops; over 15–20 s the
rounding no longer matters. Counting bonds twice with biased retractions gave no switch
(M = 5–9 at every Δt).

With rounded centres the switch's position depends on the speed (it falls where a
cell moves about 2 µm per Δt) and its sharpness on what happens to a cell whose rounded
displacement is zero. The rules tried (25-min runs, seed 1; M from the slope of ⟨x⟩
against √t at Δt = 5, 10, 15, 20 s; paper 3, 4, 55, 102):

| Zero displacement | Previous direction missing | μ_max | M | ⟨x⟩ at 25 min (µm) |
|---|---|---|---|---|
| direction kept | – | 6 × 10⁶ | 0, 1, 18, 41 | 3, 14, 48, 69 |
| direction kept | – | 7 × 10⁶ | 0, 11, 48, 82 | 5, 38, 77, 97 |
| direction kept | – | 7.5 × 10⁶ | 0, 20, 62, 116 | 7, 51, 88, 114 |
| **no direction** | **μ = μ_max e^−3 (a right angle)** | **7.5 × 10⁶** | **0, 0, 48, 97** | **1, 1, 77, 107** |
| no direction | μ = μ_max (no turn) | 6 × 10⁶ | 0, 8, 25, 44 | 2, 34, 58, 73 |
| no direction | μ = μ_max (no turn) | 7.5 × 10⁶ | 2, 30, 61, 109 | 18, 65, 92, 111 |
| no direction | μ = μ_max ⟨e^−ρ(1−cos β)⟩ over the sphere | 7.5 × 10⁶ | 0, 0, 60, 94 | 1, 2, 84, 108 |
| no direction, and the centre in ΔH rounded too | μ_max e^−3 | 6 × 10⁶ | 0, 1, 17, 35 | 3, 14, 46, 66 |

**The frozen slow branch.** Two further experiments addressed the slow curves (Δt = 5
and 10 s), where the default model's cells move 1 µm in 25 min and the paper's 19.5 and
24 µm. First, starting the measurements with moving cells (a Δt = 20 s warm-up, then
the shorter interval) does not help: the fast fraction falls from 0.42 to 0 within 9 min
at Δt = 10 s and at once at 5 s, while at 15 s it settles at 0.55. Trapping is
dynamic and, once every cell is stuck, absorbing, because no fast neighbour is left to
push the others loose. Second, a cell that regains a direction after a stop was given
μ = w μ_max (a fitted wake-up strength; ⟨x⟩ at 25 min, paper 19.5, 24 and 82 µm):

| w | Δt = 5 s | Δt = 10 s | Δt = 15 s |
|---|---|---|---|
| e^−3 ≈ 0.05 (the default) | 1 | 1 | 77 |
| 0.35 | 1 | 32 | 90 |
| 0.5 | 1 | 55 | 91 |
| 1 | 18 | 65 | 92 |

Δt = 5 s unfreezes only at w = 1, which overshoots Δt = 10 s 2.7 times; w ≈ 0.35 brings
Δt = 10 s close (32 µm, starting on the paper's curve) but leaves 5 s frozen. The
paper's two slow curves are nearly the same (M = 3 and 4), as if its cells kept
near-full speed but re-randomised their direction at every update; in every rule tried
here a 10-s displacement (about 1.8 µm) carries much more directional information than
a 5-s one, so Δt = 10 s is always distinctly more persistent. Matching both needs more
short-term direction noise than rounding gives, for which the paper offers no basis;
the default keeps w = e^−3 without a fitted parameter.

Keeping the direction lets slow cells escape too easily (Δt = 10 s is half fast); giving
a cell without a direction full μ_max makes Δt = 10 s fast. Clearing the direction and
treating its absence as a right-angle turn (the default, in bold) gives the switch
between 10 and 15 s with the paper's fast branch; averaging over the unknown direction
matches the fast branch even more closely but changes nothing else. In all of them a
trapped cell escapes only when its neighbours push it, which is why the slow branch and
the low-μ speeds stay frozen.

Two observables of the runs fix two further open choices: face contacts sampled every
10 s (see *How each observable is measured*) and a steady-state window for Fig. 3.

### Follow-up: the MCS, the stop rule and how contacts are counted

Six further steps tested what could still close the gaps; the runs are listed in
[`data/experiments.csv`](data/experiments.csv) (25-min runs, seed 1 unless noted).

1. **Sources.** The paper's supplement (Figs. S1–S5), the companion paper (Beltman,
   Marée & de Boer 2007, *Immunol. Cell Biol.* 85, 306) and Beltman's thesis were not
   reachable from this environment (their hosts are outside its network allowlist),
   and no original code is public. Artistoo, a later re-implementation of the rule by
   another group, gives a cell whose displacement is zero a new random direction
   ("the cell hasn't moved and has lost its persistent memory").
2. **The MCS.** The paper's MCS is the step "after which all positions in the lattice
   have been considered for updating". Read as a sweep (every site once per MCS, in a
   random order; `sweep: permutation`) rather than N draws with replacement, it moves
   cells faster per MCS, by exactly the factor the calibration of μ_max had made up for:
   with exact centres and the paper's μ_max = 0 … 6 × 10⁶, the speeds are 0.5, 0.6,
   2.4, 4.5, 6.6, 8.6 and 10.8 µm/min (paper 0.4, 0.6, 2.3, 4.5, 6.5, 8.8, 11.0).
   With the sweep, no parameter is calibrated.
3. **Short-term noise.** The default model's 10-s speeds span 1–26 µm/min (1st–99th
   percentile; the paper: "fluctuations from 0 to 25"), but their autocorrelation
   decays slowly (0.56, 0.34 and 0.30 at 10, 20 and 30 s) where the paper's Fig. 5B
   loses it within one or two lags: the simulated cells move more smoothly over
   seconds. Copy proposals over 6 or 18 neighbours instead of 26 change nothing that
   matters (the slow branch stays frozen; faces only slow the fast branch).
4. **Stop rules on the permutation sweep, at the paper's μ_max** (⟨x⟩ at 25 min for
   Δt = 5, 10, 15 s; paper 20, 24, 82):

   | Zero displacement | μ / μ_max at the restart | Δt = 5 s | 10 s | 15 s |
   |---|---|---|---|---|
   | no direction | e^−3 (a right angle) | 1 | 1 | 24 |
   | no direction | 0.35 | 1 | 4 | 68 |
   | no direction | 1 | 12 | 48 | 72 |
   | random direction | 0.2 | 2 | 31 | 67 |
   | random direction | 0.5 | 12 | 45 | 71 |
   | **random direction** | **1** | **23** | **51** | **75** |

   A random new direction at full μ_max (Artistoo's rule) gives the paper's slow
   branch at Δt = 5 s and its Δt = 15 s, and Δt = 20 s gives 87 µm (paper 108); speed
   then rises smoothly with μ_max (0.5, 0.9, 2.0, 3.4, 5.4, 7.6, 10.0 µm/min), with
   no switch. Δt = 10 s stays about twice the paper's (51 µm, seed 2: 53) under every
   rule that unfreezes Δt = 5 s. This model was the default until the second
   follow-up (below); its runs are kept as the `rounded-*` variants.
5. **Counting scans.** A scan rate counts the contacts that begin during the window. A
   contact present at its start began at an unknown time; counting it credits a DC
   with every T cell it touches at t = 0, about 30, i.e. 120 per hour over a 15-min
   window even when T cells do not move. Counting only new contacts gives, for still T
   cells, 28 distinct T cells per DC per hour (paper 20) instead of 133, and the whole
   of Fig. 4B, C within about 15 %.
6. **Large DCs.** DCs reach their target surfaces (except 8000, below the minimum for
   2200 sites among packed cells, where they settle near 10 500), and T cells speed up
   as the DC surface grows (9.0 to 11.4 µm/min with exact centres), because large DCs
   spread into thin, soft tentacles (J_DC,ECM is tiny) that T cells cross easily. That
   is about half of the overshoot of Fig. 4D, E at large surfaces; the paper gives no
   speeds for those runs.

### Second follow-up: the fast branch

With rounded centres the fast branch fell short: 88 µm at 25 min for Δt = 20 s (paper
108) and M = 62 µm²/min (102). The curve of mean displacement against √t locates the
loss. The paper's is nearly straight from 1 min on (10, 34, 57, 83, 108 µm at 1, 4, 9,
16, 25 min), as a Fürth walk with v = 11 µm/min and P = 2.5 min gives. With exact
centres TissueSim follows it to 9 min (9.9, 32.1, 55.5) and ends at 99 µm. With
rounded centres it is short from the first minute (9.0, 28.6, 48.7). Rounding puts
about 0.4 µm of noise on each axis of a 20-s displacement of 3–4 µm: about 10° on the
direction. That lowers μ (mean 4.20 against 4.52 × 10⁶) and with it the speed (10.0
against 10.9 µm/min).

The same noise makes the switch: with exact displacements and the rounded stop test
only, Δt = 5 s walks off (58 µm). So the direction should come from exact centres,
and something else must stop a cell at short Δt. A fast cell moves 0.9, 1.8, 2.8 and
3.7 µm in 5, 10, 15 and 20 s, so a displacement threshold can separate the intervals.
`min_displacement: m` treats a displacement shorter than m µm as a stop. Exact
centres, a random new direction at a stop, 25 min, seed 1 (3 seeds where marked);
⟨x⟩ at 25 min for Δt = 5, 10, 15, 20 s (paper 19.5, 24, 82, 108):

| Stop | μ / μ_max at a stop | Δt = 5 s | 10 s | 15 s | 20 s |
|---|---|---|---|---|---|
| rounded displacement zero (previous default, 3 seeds) | 1 | 23 | 52 | 73 | 88 |
| rounded displacement zero, direction from exact centres | 1 | 58 | 80 | 90 | 99 |
| none (exact centres, 3 seeds) | – | 72 | 83 | 91 | 99 |
| < 1.0 µm | 1 | 37 | 77 | 90 | 99 |
| < 1.0 µm | 0.5 | 5 | 75 | 87 | 101 |
| < 1.25 µm | 0.5 | 3 | 58 | 85 | 97 |
| **< 1.5 µm (3 seeds)** | **1** | **19** | **60** | **82** | **97** |
| < 1.5 µm (3 seeds) | 0.5 | 4 | 32 | 77 | 94 |
| < 1.5 µm | 0.7 | 8 | 52 | 81 | 97 |
| < 2.0 µm | 1 | 16 | 43 | 70 | 90 |
| < 2.5 µm | 1 | 15 | 34 | 58 | 79 |

A stop below 1.5 µm followed by a random direction at full μ_max gives the paper's
Δt = 5 and 15 s and raises Δt = 20 s to the exact-centre level, 97–99 µm. It also
gives speeds closer to Fig. 4B (2.8, 5.0, 7.0 µm/min at μ_max = 2, 3, 4 × 10⁶; paper
2.3, 4.5, 6.5). It is the default now. The threshold is the one value fitted to
Fig. 2A, marked **[F]** in the project. Two limits remain:

* **No rule gets Δt = 10 s with the rest.** A weaker restart makes the stopped state
  stick (32 µm at Δt = 10 s with μ = μ_max / 2), but it also freezes Δt = 5 s (4 µm
  against 19.5). The fast cells' displacements spread too widely for a threshold to
  separate 10 s from 15 s sharply.
* **Nothing exceeds about 100 µm at Δt = 20 s.** Exact centres with no stop rule are
  the ceiling (99 µm, M = 77). The paper's 108 averages 30 labelled cells. Single cells'
  25-min displacements spread by about 38 µm, so that mean is uncertain by about ±7 µm
  (1 standard error), and the gap is within 2. M = ⟨x⟩²/6t squares the gap: 74
  against 102.

## Running it

Everything below runs from the repository root. A 40-minute run of the default model
takes about 9 minutes on one core.

```bash
cargo build --release -p tissue-sim-core --example beltman_2007
# one run: tracks, contacts, mu and views in OUT_DIR
./target/release/examples/beltman_2007 projects/beltman-2007/beltman-2007.yaml OUT_DIR [--seed N] [--mcs N]
```

The runs of this case study, by name (`--mcs` is the end of the run; measurements start
at 400; 129 runs, about 3.5 hours on four cores):

| Runs | Project | `--seed`, `--mcs` |
|---|---|---|
| `default-s{1,2,3}` | `beltman-2007.yaml` | 1–3, 2800 |
| `long-default-s1`, `long-rods1000-s1`, `long-rods0-s1` | `beltman-2007.yaml`, `variants/rods1000.yaml`, `variants/rods0.yaml` | 1, 6400 |
| `dt{5,10,15}-s{1,2,3}`, `exact-dt{5,10,15,20}-s{1,2,3}`, `rounded-dt{5,10,15}-s{1,2,3}` | `variants/dt*.yaml`, `variants/exact-dt*.yaml`, `variants/rounded-dt*.yaml` | 1–3, 1900 |
| `rounded-dt20-s{1,2,3}` | `variants/rounded-dt20.yaml` | 1–3, 2800 |
| `mu{0..6}-s{1,2,3}`, `exact-mu{0..6}-s{1,2,3}`, `rounded-mu{0..6}-s{1,2,3}`, `surface{8000..24000}-s{1,2,3}` | `variants/mu*.yaml`, `variants/exact-mu*.yaml`, `variants/rounded-mu*.yaml`, `variants/surface*.yaml` | 1–3, 1300 |

Then, with every run directory in RUNS_DIR:

```bash
sh docs/case-studies/beltman-2007/analyse_all.sh RUNS_DIR   # data/runs/*.json and figures/
python3 docs/case-studies/beltman-2007/tables.py            # the tables above
python3 docs/case-studies/beltman-2007/summary_figures.py   # figures/matches.png, mismatches.png
```

[`make_variants.py`](make_variants.py) writes the variant projects of
[`projects/beltman-2007/variants/`](../../../projects/beltman-2007/variants/) from the
default project. The analysis needs Python 3 with numpy and matplotlib. The runs of
the default model and its variants (`default`, `long-*`, `dt*`, `mu*`, `surface*`) come
from one build of commit fee6f8d. The comparison runs (`rounded-*`, `exact-*`) come from
a build of commit 352e44a, when the rounded model was the default. They were run as
`default` (for `rounded-dt20`), `dt*` and `mu*`. Their projects are unchanged, and
two of them rerun on the newer build give bit-identical digests. Each run's `run.json`
records its configuration and final state digest. The experiments of *How the model was
settled* used earlier builds and are listed in
[`data/experiments.csv`](data/experiments.csv).
