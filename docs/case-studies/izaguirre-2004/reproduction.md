# Izaguirre et al. (2004): limb patterning, results and comparison

Project: [`projects/izaguirre-2004/izaguirre-2004-limb.yaml`](../../../projects/izaguirre-2004/izaguirre-2004-limb.yaml).
Provenance tags as in [`docs/mathematical-model.md`](../../mathematical-model.md):
**[P]** published, **[A]** assumption where the paper is silent, **[D]** derived,
**[C]** chosen for this case study.

## 1. What was run

```bash
tissue-sim sweep projects/izaguirre-2004/izaguirre-2004-limb.yaml --seeds 1,2,3,4 --output results/limb-sweep
```

Four seeds, 10 000 MCS each, 480 000 copy attempts per MCS (16 per site), about
130 s per run on one core (≈ 38 M attempts/s on average; the rate falls from ≈ 90 to
≈ 40 M attempts/s as the tissue fills the lattice, because attempts between two medium
sites are rejected cheaply).

The time line of one run:

| t (MCS) | What happens |
|---|---|
| 0 | 113 non-condensing (light) cells tile the proximal band of 100 × 30 sites; RD state u*, v* with 5 % noise |
| 0–3000 | Domain fixed at 30 sites. The RD integrates the active zone, sites 8–20 from the proximal edge (12 sites, ending 10 sites below the tip); a γ = 80 pattern forms there. Growth is paused: density ≥ 60 % |
| 3000–8600 | The domain grows by 0.0482 sites/MCS. The cells divide to keep the density at 60 % (≈ 680 divisions in all). The active zone moves distally with the tip; rows it leaves are frozen |
| ≈ 4700 | The active zone enters the γ = 200 third (100 sites from the proximal edge) |
| 5000–6000 | The first activator peaks exceed the threshold; condensing cells appear, secrete SAM and gather on it |
| ≈ 6700 | The active zone enters the γ = 800 third |
| 8600–10 000 | The domain fills the lattice; condensations finish forming |

## 2. Results

Figures: [`figures/morphogenesis_seed1.svg`](figures/morphogenesis_seed1.svg) (and seeds
2–4). Each row is one time; the columns are the cells (dark = condensing), the SAM field
and the activator field (black = the maximum over all the snapshots of the run).
Proximal is at the bottom.

From [`data/morphogenesis_seed{1..4}.csv`](data), at t = 10 000 MCS:

| Seed | Divisions | Differentiations | Cell density | Max activator | Total SAM |
|---|---|---|---|---|---|
| 1 | 676 | 416 | 0.631 | 1.323 | 1.28 × 10⁵ |
| 2 | 674 | 381 | 0.625 | 1.317 | 1.23 × 10⁵ |
| 3 | 695 | 371 | 0.624 | 1.317 | 1.12 × 10⁵ |
| 4 | 684 | 403 | 0.626 | 1.316 | 1.22 × 10⁵ |

Skeletal elements (condensations) counted on the final snapshots, by third of the limb:

| Third (γ) | Seeds 1–4 | Article (Fig. 2) |
|---|---|---|
| Proximal (80) | 0, 0, 0, 0 | 1 (humerus) |
| Middle (200) | 2, 2, 2, 2 (one central, one at a wall) | 2 (radius, ulna) |
| Distal (800) | 3–4 on every seed (three stripes; walls sometimes add a partial element) | 3 (digits) |

The domain length, the number of divisions and the density are nearly identical across
seeds; the positions of the elements differ: which wall the edge element of the middle
third sits on, and whether the proximal activator maximum is central or at the walls,
depend on the initial noise.

## 3. Comparison with the article

**Reproduced.** The CPM, SAM and haptotaxis parameters of Table 2 are used as published
**[P]**, as are a, b, d and the three γ values. Under them, an RD pre-pattern laid down
in a moving active zone and frozen behind it, read out by differentiation and amplified
by SAM haptotaxis, gives elements whose number increases proximo-distally, as in the
article's Fig. 2. The mechanism, not just the picture, is the article's: the number of
elements in a band is set by γ through the Turing band of the Schnakenberg system.

**Not reproduced.** The proximal element. And the counts are not exactly 1 : 2 : 3.

### 3.1 Linear stability: what γ selects

Linearising eq. (5) about u* = a + b = 1.032, v* = b/(a + b)² = 0.953 **[D]**, with
lateral modes cos(mπx) on the limb width 1 (no-flux walls), the growth rates σ(m) are
**[D]**:

| γ | Unstable range of m | σ(m) of the unstable modes |
|---|---|---|
| 80 | 1.50 – 2.09 | m = 2: 1.34 |
| 200 | 2.38 – 3.30 | m = 3: 5.95 |
| 800 | 4.75 – 6.61 | m = 5: 14.9, m = 6: 23.8 |

* γ = 800 selects m = 6: −cos(6πx) has three maxima, at 1/6, 1/2 and 5/6 of the width:
  three digits. ✓
* γ = 200 selects m = 3: ±cos(3πx) has one interior maximum and one at a wall: two
  elements, one of them at the edge, which is what the runs show. The article's Fig. 2
  shows two symmetric interior elements, which is m = 4; m = 4 is stable at γ = 200
  (σ = −28.7).
* γ = 80 selects m = 2, but σ = 1.34 is small and the band 1.50 < m < 2.09 is narrow: the
  pattern grows slowly and saturates at a small amplitude (activator max 1.26 by
  t = 3000, against 1.32 in the distal bands). With cos(2πx) the maxima are at the walls
  and the middle; with −cos(2πx) at 1/4 and 3/4. Neither is a single central element
  except through the phase the noise happens to pick. A single humerus would need m = 1,
  which is stable for every γ here (σ(1) < 0).

### 3.2 The differentiation threshold

The article uses a threshold of 0.75 on the activator concentration **[P]**. The
homogeneous steady state is u* = 1.032, and the pattern oscillates around it, so with
0.75 nearly every cell would differentiate at the first step, pattern or not. Either the
article's concentrations are scaled differently, or the threshold applies to another
quantity; the paper does not say. TissueSim compares the **mean activator over a cell's
sites** with the threshold **[A]**, and the case study uses 1.27 **[C]**: above the
maximum the γ = 80 pattern reaches (1.26) and below the maxima of the γ = 200 and 800
patterns (1.32). With a lower threshold the proximal band condenses too, but along the
m = 2 pattern (with seed 1, two elements at the walls), not as one humerus (see §4).

### 3.3 Other ambiguities

* **CPM:RD time ratio.** Table 2 gives 1 : 5, the text 1 : 50 RD steps per MCS **[P]**,
  with dt = 2e-6, i.e. 1e-5 to 1e-4 RD time units per MCS. A mode grows from 5 % noise
  to saturation in about ln 20 / σ time units **[D]**: 0.5 at γ = 200, 2.2 at γ = 80,
  i.e. 5 × 10³–5 × 10⁴ and 2 × 10⁴–2 × 10⁵ MCS at the published rates, while in this
  project the active zone crosses a third of the limb in about 2000 MCS. The case study
  uses 2e-3 RD time units per MCS **[C]** (dt = 1e-5, 200 steps): about 250 MCS at
  γ = 200 and 1100 MCS at γ = 80, so the patterns form while the active zone passes.
* **Grid.** The paper's RD grid is 100 × 300 with dx = 0.01 on a 400 × 1200 CPM lattice
  (4 sites per grid cell). The case study uses a quarter-size CPM lattice, 100 × 300,
  and a 50 × 150 grid with dx = 0.02 (2 sites per grid cell) **[C]**: the RD domain is
  still 1 × 3 units, so the selected modes are the paper's, at 1/16 of the cost.
* **Domain growth, active zone and apical zone** are described qualitatively in the
  article; their rates and sizes are **[C]**.
* **Condensing cells divide?** The article gives one doubling time. If condensing cells
  keep growing and dividing at 85 MCS, condensations turn into blobs that fill the
  middle third; the case study lets only non-condensing cells divide **[C]**.
* **SAM** is secreted at 0.005 per site per MCS **[A]** (“units per step” **[P]**) and does
  not decay **[A]**.

## 4. Sensitivity: a lower threshold

The same project with `threshold: 1.2` (seed 1; not included in `figures/`, run it by
copying the project and changing the threshold) differs only in the proximal third:

| t (MCS) | 3000 | 5000 | 7000 | 10 000 |
|---|---|---|---|---|
| Differentiations, threshold 1.27 | 0 | 0 | 144 | 416 |
| Differentiations, threshold 1.2 | 15 | 15 | 239 | 457 |

The 15 cells that condense before t = 3000 sit at the two walls of the proximal band:
seed 1 picks the cos(2πx) phase, whose maxima there are at the walls (and a weaker one
in the middle, which stays below 1.2). They form two small edge condensations, not a
central humerus. The middle and distal thirds look as with 1.27. No threshold turns the
m = 2 pattern into a single element.

## 5. Verdict

The multi-model machinery of CompuCell is reproduced, coupled the way the article
couples it, with every Table 2 parameter that is meaningful as published. The case
study reproduces the increase of the number of elements from the middle to the distal
third, with the number set by γ as in the article, and does not reproduce the proximal
element: under linear stability theory, γ = 80 with a = 0.017, b = 1.015, d = 7.1 on a
domain of width 1 does not select a single central element, and the article's threshold
cannot be used as published. Both points would need information the article does not
give.
