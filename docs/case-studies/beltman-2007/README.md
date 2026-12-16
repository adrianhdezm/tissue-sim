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

The reproduction rests on two models that differ in one implementation detail the
paper does not give: whether a cell's displacement, which renews its target direction,
is measured between exact centres of mass or between centres rounded to lattice sites.

* **The default model** (`beltman-2007.yaml`) rounds the centres and calibrates μ_max
  to the paper's T cell speed, as the paper itself does ("we use the directional
  propensity of T cells to adjust the average velocity of T cells to realistic
  values"). It reproduces Fig. 2A, including the switch with Δt: cells stay put for
  Δt = 5 and 10 s and walk persistently for Δt = 15 and 20 s, with M = 48 and
  97 µm²/min (paper 55 and 102) and mean displacements at 25 min of 77 and 107 µm
  (paper 82 and 108). Speed 10.9 µm/min (paper ≈ 11), persistence 2.3 min (paper ≈ 2).
* **Exact centres at the paper's μ_max** (`exact-*` variants) reproduce the smooth rise
  of T cell speed with μ_max of Fig. 4B, C (0.4, 0.5, 2.1, 4.0, 5.7, 7.5, 9.4 µm/min
  against 0.4, 0.6, 2.3, 4.5, 6.5, 8.8, 11) but have no switch with Δt (M rises
  smoothly from 30 to 63 µm²/min between Δt = 5 and 20 s).

In both, as in the paper:

* T cells walk persistently for about 2 minutes and randomly beyond (Fig. 2A, C), with
  large velocity fluctuations over 10-s steps (2–21 µm/min, 5th–95th percentile) and
  no periodicity (Fig. 5).
* They form small, turbulent streams in the default network, which become global bulk
  motion without the network (Fig. 3, all three densities, within a few degrees).
* Contacts with DCs last about 1.1–1.3 min (paper 1.3; 1.96 min for those longer than
  a minute, paper 1.9), with the paper's hump in the duration histogram, and the
  scanning rates follow the paper's against T cell speed (Fig. 4B, C).
* A DC with three times a sphere's surface touches 78 T cells at a time over 40 % of
  its surface (paper: 75 and about 40 %).

No single model reproduces both Fig. 2A and the speed–μ curve of Fig. 4B. With rounded
centres a slow cell's displacements round to zero, it loses its direction and stays
slow; the trapped state is absorbing, so the speed switches with μ_max as it does with
Δt. The paper's two figures together imply trapped cells that escape at an
intermediate rate (its slow curves of Fig. 2A fit a mixture with about a fifth of the
cells still fast), through a detail that the text does not give; the rules tried for it
are listed below.

| Figure | Default model (rounded centres) | Exact centres, paper's μ_max |
|---|---|---|
| Fig. 1 (snapshots) | Reproduced qualitatively ([fig1.png](figures/fig1.png)) | – |
| Fig. 2A (displacement, Δt) | **Reproduced, switch included**; the slow curves (Δt ≤ 10 s) lie at 1 µm, the paper's at 20–24 µm | Smooth in Δt, no switch; Δt = 20 s: M 63, 87 µm at 25 min |
| Fig. 2C (tracks) | Reproduced qualitatively | – |
| Fig. 3 (streams) | Reproduced for 3000, 1000 and no rods in steady state | Reproduced likewise |
| Fig. 4A (contact durations) | Mean 1.11 min (paper 1.3); hump at 60–80 s (paper 80–100) | Mean 1.26 min; hump at 80–100 s |
| Fig. 4B, C (scanning against speed) | Rates follow the paper against speed, but speed switches with μ_max (0.4 µm/min up to 4 × 10⁶) | **Speed against μ_max reproduced** (85–100 %); rates within about 15 % above 4 µm/min |
| Fig. 4D, E (scanning against DC surface) | Within 10–20 % up to the default surface; above it faster than the paper's (unique 1.5 times at 24 000) as T cells speed up with the DC surface | Within 10 % up to the default surface; unique 1.2 times at 24 000 |
| Fig. 5 (velocity fluctuations) | Reproduced qualitatively ([fig5.png](figures/fig5.png)) | Reproduced qualitatively |
| Text: DC with three times a sphere's surface | 78 T cells at a time (paper 75), 40 % of its surface (paper 40 %) | 77 and 39 % |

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
| Mean speed over 10-s steps (µm/min) | 10.9 ± 0.0 | ≈ 11 (Fig. 4B at μ_max = 6 × 10⁶) |
| 10-s speeds, 5th–95th percentile (µm/min) | 2 – 21 | 0–25 (text), peaks to 30 (Fig. 5B) |
| Motility coefficient M, slope of ⟨x⟩ against √t (µm²/min) | 97 ± 3 | 102 (Fig. 2A); 50–100 (text) |
| Motility coefficient M, ⟨x²⟩/6t at 10–25 min (µm²/min) | 83 ± 1 | – |
| Persistence time P, Fürth fit (min) | 2.3 ± 0.1 | ≈ 2 (text) |
| Mean displacement at 25 min (µm) | 107 ± 1 | 108 (Fig. 2A) |
| Mean contact duration (min) | 1.11 ± 0.01 | 1.3 (text) |
| Mean of contacts longer than 1 min (min) | 1.96 ± 0.01 | 1.9 (text) |
| Longest contact (min) | 29.9 ± 6.1 | ≈ 10 (text) |
| T cells touching a DC at a time (26 neighbours) | 41 ± 0 | – |
| Share of DC surface on T cells | 0.44 ± 0.00 | – |

### Fig. 2A: the target-direction interval Δt (25 min; Δt = 20 s is the default model)

| Δt | M, default model (µm²/min) | M, exact centres | M, paper | ⟨x⟩ at 25 min, default (µm) | exact centres | paper | speed, default / exact (µm/min) |
|---|---|---|---|---|---|---|---|
| 5 s | 0 | 30 | 3 | 1 | 66 | 19.5 | 0.4 / 12.0 |
| 10 s | 0 ± 0 | 42 | 4 | 1 ± 0 | 75 | 24 | 0.5 ± 0.0 / 10.7 |
| 15 s | 48 ± 1 | 52 | 55 | 77 ± 1 | 80 | 82 | 8.7 ± 0.1 / 9.9 |
| 20 s | 97 ± 3 | 63 | 102 | 107 ± 1 | 87 | 108 | 10.9 ± 0.0 / 9.4 |

The default model: centres rounded to sites, μ_max = 7.5 × 10⁶. Exact centres: the paper's μ_max = 6 × 10⁶. Several seeds: mean ± s.d.

### Fig. 3: streams, minutes 60–100 of 100-min runs (angle between displacement vectors, °)

| Network | 0.8 diam. | 1.0 diam. | 1.5 diam. | 2.0 diam. | 3.0 diam. | 5.0 diam. | 10.0 diam. | 1 min | 2 min | 3 min | 5 min | 10 min | 14 min |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 3000 rods, 145 DCs | 80 (78) | 81 (79) | 85 (83) | 86 (86) | 87 (89) | 87 (90) | 87 (90) | 76 (72) | 82 (80) | 83 (84) | 85 (82) | 85 (83) | 86 (86) |
| 1000 rods, 195 DCs | 55 (51) | 56 (52) | 62 (58) | 63 (60) | 65 (61) | 65 (63) | 66 (64) | 55 (64) | 59 (68) | 61 (71) | 62 (72) | 63 (71) | 63 (70) |
| no rods, 220 DCs | 28 (25) | 28 (24) | 32 (29) | 34 (31) | 35 (33) | 36 (35) | 36 (38) | 29 (34) | 32 (37) | 33 (40) | 34 (41) | 34 (41) | 34 (40) |

TissueSim (paper, read from the figure).

### Fig. 4B, C: scanning against T cell speed (μ_max = 0 … 6 × 10⁶ in the paper's units, 15 min)

| μ_max (10⁶, paper's units) | speed (µm/min) | T cells per DC per h, total / unique | paper | DCs per T cell per h, total / unique | paper |
|---|---|---|---|---|---|
| 0 | 0.4 (0.4) | 252 / 133 | 120 / 20 | 12 / 6 | 6 / 1 |
| 1 | 0.4 (0.6) | 270 / 135 | 160 / 45 | 13 / 6 | 8 / 2 |
| 2 | 0.4 (2.3) | 277 / 131 | 330 / 200 | 13 / 6 | 16 / 10 |
| 3 | 0.4 (4.5) | 298 / 133 | 600 / 410 | 14 / 6 | 28 / 19 |
| 4 | 0.8 (6.5) | 350 / 172 | 900 / 650 | 17 / 8 | 43 / 31 |
| 5 | 6.8 (8.8) | 1351 / 861 | 1230 / 930 | 65 / 41 | 59 / 45 |
| 6 | 10.8 (11.0) | 2002 / 1414 | 1580 / 1240 | 96 / 68 | 75 / 59 |

### Fig. 4D, E: scanning against the DC target surface (15 min)

| DC surface | speed (µm/min) | T cells per DC per h, total / unique | paper | DCs per T cell per h, total / unique | paper |
|---|---|---|---|---|---|
| 8000 | 9.7 | 1229 / 982 | 1080 / 920 | 59 / 47 | 52 / 44 |
| 10000 | 10.0 | 1508 / 1137 | 1290 / 1060 | 72 / 54 | 61 / 51 |
| 12000 | 10.8 | 2002 / 1414 | 1580 / 1240 | 96 / 68 | 75 / 59 |
| 14000 | 11.6 | 2479 / 1687 | 1880 / 1450 | 119 / 81 | 90 / 69 |
| 16000 | 12.4 | 3009 / 1982 | 2030 / 1520 | 144 / 95 | 97 / 73 |
| 18000 | 13.1 | 3610 / 2294 | 2410 / 1770 | 173 / 110 | 115 / 85 |
| 20000 | 13.9 | 4261 / 2613 | 2530 / 1760 | 204 / 125 | 121 / 84 |
| 22000 | 14.3 | 4950 / 2905 | 2850 / 1940 | 237 / 139 | 137 / 93 |
| 24000 | 14.7 | 5679 / 3199 | 3230 / 2120 | 272 / 153 | 154 / 101 |

### Speed against μ_max: the two models (15 min)

| μ_max (10⁶, paper's units) | default model (µm/min) | exact centres (µm/min) | paper (µm/min) | unique T cells per DC per h, exact centres | paper |
|---|---|---|---|---|---|
| 0 | 0.4 | 0.4 | 0.4 | 133 | 20 |
| 1 | 0.4 | 0.5 | 0.6 | 139 | 45 |
| 2 | 0.4 | 2.1 | 2.3 | 278 | 200 |
| 3 | 0.4 | 4.0 | 4.5 | 485 | 410 |
| 4 | 0.8 | 5.7 | 6.5 | 702 | 650 |
| 5 | 6.8 | 7.5 | 8.8 | 938 | 930 |
| 6 | 10.8 | 9.4 | 11.0 | 1207 | 1240 |

### The text's "realistic" DC (surface 24 000, three times a sphere's)

| Observable | TissueSim | Paper (text) |
|---|---|---|
| T cells touching a DC at a time | 78 | 75 |
| Share of DC surface on T cells | 0.40 | 0.4 |
| T cells per DC per hour, total / unique | 5679 / 3199 | 3000 / 2000 |
| DCs per T cell per hour, total / unique | 272 / 153 | 150 / 100 |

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
10 s; a contact seen in k samples lasts 10k s. The runner also records contacts over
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

* **The slow curves of Fig. 2A.** In the default model cells updated every 5 or 10 s
  are trapped already during the 400-s growth phase (mean μ ≈ 0.05 μ_max from the start
  of the measurements) and move about 1 µm in 25 min; the paper's slow curves reach
  19.5 and 24 µm. Those curves are matched by a mixture of about 17–21 % fast cells
  and stuck ones (e.g. at Δt = 5 s: 6.6, 10.5, 15, 19.5 µm at √t = 2–5 against the
  paper's 8, 12, 16, 19.5), which is what the paper's model seems to have.
* **Speed against μ_max with rounded centres.** For the same reason, speed switches
  with μ_max (0.4 µm/min up to 4 × 10⁶ in the paper's units, then 6.8 and 10.8) where
  the paper's rises smoothly; the paper's smooth curve also fits a mixture whose fast
  fraction grows with μ_max. The exact-centre model reproduces it.
* **Calibration of μ_max.** With rounded centres the paper's μ_max = 6 × 10⁶ gives
  7.4 µm/min and puts the switch between Δt = 15 and 20 s; 7.5 × 10⁶ gives the paper's
  speed and its switch. With exact centres the paper's μ_max gives 9.4 µm/min, and the
  whole speed–μ curve sits at 85–100 % of the paper's.
* **Scanning without motility.** At μ_max = 0 the DCs still touch about 133 distinct T
  cells per hour (paper 20): their tentacles, driven by λ_p, sweep over neighbouring T
  cells. At large DC surfaces T cells speed up (14.7 µm/min at 24 000 in the default
  model) and the rates grow faster than the paper's.
* **Long contacts.** In the default model a few contacts last up to 30 min (paper: up
  to 10): trapped T cells sitting next to a DC.
* **Fragments and lost cells.** Cells may fragment (as in the paper, there is no
  connectivity constraint), and about 9 % of T cells carry a site or two left behind,
  mostly held in pockets of the frozen network. The engine rebuilds the centres of
  motile cells every MCS, so a fragment far away cannot corrupt them (§17.1 of the
  model). In 9 of the 31 runs one T cell of 3030 was squeezed out entirely.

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
| ΔH = −μ cos α, μ = μ_max e^−ρ(1−cos β), μ_max = 6 × 10⁶, Δt = 20 s, ρ = 3 | `persistence` ([model §17.1](../../mathematical-model.md#171-persistence)) with `retractions: true` and `lattice_positions: true` **[A]**; μ_max = 7.5 × 10⁶, calibrated to the paper's speed **[A]** (the `exact-*` variants: exact centres, 6 × 10⁶) |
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

## The calibration in detail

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

## Running it

Everything below runs from the repository root. A 40-minute run of the default model
takes about 8 minutes on one core; the whole set (31 runs, 3 of them 100 minutes long)
about an hour and a half on four.

```bash
cargo build --release -p tissue-sim-core --example beltman_2007
# one run: tracks, contacts, mu and views in OUT_DIR
./target/release/examples/beltman_2007 projects/beltman-2007/beltman-2007.yaml OUT_DIR [--seed N] [--mcs N]
```

The runs of this case study, by name (`--mcs` is the end of the run; measurements start
at 400):

| Runs | Project | `--seed`, `--mcs` |
|---|---|---|
| `default-s1`, `-s2`, `-s3` | `beltman-2007.yaml` | 1–3, 2800 |
| `long-default-s1`, `long-rods1000-s1`, `long-rods0-s1` | `beltman-2007.yaml`, `variants/rods1000.yaml`, `variants/rods0.yaml` | 1, 6400 |
| `dt{5,10,15}-s1`, `dt{10,15}-s2` | `variants/dt*.yaml` | 1 or 2, 1900 |
| `exact-dt{5,10,15,20}-s1` | `variants/exact-dt*.yaml` | 1, 1900 |
| `mu{0..6}-s1`, `exact-mu{0..6}-s1`, `surface{8000..24000}-s1` | `variants/mu*.yaml`, `variants/exact-mu*.yaml`, `variants/surface*.yaml` | 1, 1300 |

Then, with every run directory in RUNS_DIR:

```bash
sh docs/case-studies/beltman-2007/analyse_all.sh RUNS_DIR   # data/runs/*.json and figures/
python3 docs/case-studies/beltman-2007/tables.py            # the tables above
python3 docs/case-studies/beltman-2007/summary_figures.py   # figures/matches.png, mismatches.png
```

[`make_variants.py`](make_variants.py) writes the variant projects of
[`projects/beltman-2007/variants/`](../../../projects/beltman-2007/variants/) from the
default project. The analysis needs Python 3 with numpy and matplotlib. The data and
figures here come from one build of commit e43f90d, except the `exact-mu*` runs, which
come from a build of a072e0d; the two differ only in a rule that exact centres never
trigger, and the `exact-dt*` runs of both builds are identical. Each run's `run.json`
records its configuration and final state digest.
