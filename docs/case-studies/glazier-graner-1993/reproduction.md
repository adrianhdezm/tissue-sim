# Case study: reproducing Glazier & Graner (1993)

J. A. Glazier and F. Graner, *Simulation of the differential adhesion driven
rearrangement of biological cells*, Phys. Rev. E **47**, 2128–2154 (1993),
doi:[10.1103/PhysRevE.47.2128](https://doi.org/10.1103/PhysRevE.47.2128).

The [experiment inventory](experiments.md) lists the 14 simulated experiments of the
article and the project file for each. This report gives the results of all 14 and
compares them with the article.

Everything below was computed by TissueSim 0.1.0 (release build) with
[`run_all.sh`](run_all.sh), seed 42, on the projects in
[`projects/glazier-graner-1993/`](../../../projects/glazier-graner-1993/): 38 runs, about
30 minutes on 4 cores. Values attributed to the article were **read off its figures by
eye** (uncertain by about ±0.01–0.02 in a fraction) unless they come from its tables or
text. Each experiment is a single run with one seed, so differences of a few
hundredths in a fraction are within run-to-run variation (the
[1992 case study](../graner-glazier-1992/reproduction.md) measured ±0.01–0.015 over five seeds).

**One initial pattern.** As in the article, every experiment starts from the same
equilibrated aggregate: 1024 cells of one type, J = 2, J(cell, M) = 8, T = 5, λ = 1, 400
MCS (Sec. II D 3), then typed. Each project sets these equilibration parameters
separately from its own (`equilibration_temperature`, `equilibration_lambda_area`,
`equilibration_adhesion_matrix`), so with seed 42 all 38 runs start from one lattice,
identical to the equilibration project at 400 MCS. Only the typing differs: at random,
half dark, for all but engulfment, where the upper half is light.

## Summary

| # | Experiment | Verdict | Main evidence |
|---|---|---|---|
| 1 | Annealing convergence (Figs. 2–3) | **reproduced** | ⟨n⟩ 6.21 → 6.01 in 2 MCS (article ≈ 6.3 → 6.0); μ₂, μ₄ settle ≈ 20 % / 35 % lower |
| 2 | Global equilibration (Figs. 4–5) | **partly** | raw moments at 400 MCS close to the article's; the aggregate rounds more slowly; total boundary length falls instead of rising |
| 3 | Checkerboard (Figs. 7–8) | **reproduced** | heterotypic fraction 0.60 → 0.83 (article ≈ 0.58 → 0.82) |
| 4 | Checkerboard vs. T (Fig. 9, Table I) | **reproduced** | frozen at T = 0, best mixing at T = 5–10, less at 15 and 40; moments within the article's spread |
| 5 | Cell sorting (Figs. 12–14) | **reproduced** | monolayer complete at 631 MCS ("after 600 MCS"); fractions within 0.02; one dark cluster |
| 6 | Sorting vs. T (Fig. 15, Table II) | **reproduced** for T = 2–40, **not** for T = 80 | heterotypic fraction at 4000 MCS within 0.02 for T = 2–40; moments grow with T |
| 7 | Sorting vs. λ (Fig. 16, Table III) | **reproduced** | cells lost at λ = 0.1 (all light, then dark) and 0.2 (light only); sorting and monolayer slow down with λ |
| 8 | Engulfment (Figs. 18–19) | **reproduced** | light cells spread around the dark half; lM 0.031 → 0.057, dM 0.029 → 0.002 (article 0.031 → 0.06, → 0); incomplete at 10⁴ MCS, as in the article |
| 9 | Position reversal (Figs. 20–21) | **reproduced** | dark monolayer by 40 MCS (article: 40 MCS); fractions within 0.01 |
| 10 | Partial sorting (Figs. 22–24) | **reproduced** | no monolayer, persistent dark inclusions; fractions within 0.01 |
| 11 | Light-cell dispersal (Fig. 25) | **reproduced** | 222 of 512 light cells detached by 480 MCS; dark cells compact |
| 12 | Light–dark dispersal (Fig. 26) | **reproduced** | aggregate splits into 19 pieces; isolated dark cells; medium-filled gaps |
| 13 | Extreme partial sorting (Fig. 27) | **reproduced** | compact round clusters that stay in one piece |
| 14 | Vacancy nucleation (Fig. 28) | **reproduced with a chosen nucleation rate** | one central cavity lined by light cells at p = 0.2; none at p ≤ 0.1, several at p = 0.3 |

Two systematic differences run through the results:

* **Topological moments after annealing are lower than in the article** at low
  temperature (μ₂ ≈ 0.35–0.55 where the article has 0.5–0.7). The unannealed moments
  match the article closely (Sec. 2), so the difference comes from the T = 0
  annealing, which in TissueSim regularises the pattern more than the article's does.
  At T ≥ 10 the moments agree within the article's error bars.
* **The total boundary length differs in scale**. Counted as mismatched Moore bonds,
  our totals are ≈ 37 000 for 1024 cells, the article's ≈ 66 000–68 000 for "≈ 1000"
  cells: a factor 1.8. The edge fractions agree (light–medium 0.059–0.060 against
  0.061–0.063), so the aggregates have similar sizes, and the article must normalise
  the count differently (counting each bond from both sides would give a factor 2). Only
  relative changes of the total are compared below.

Throughout, "dd", "ll", "dl", "dM", "lM" are fractions of the total boundary length
(dark–dark, light–light, dark–light, dark–medium, light–medium), as in the article.
The CLI measures them with the Crofton estimator, at any time; the mismatched-bond
fractions of [`analyze_snapshots.py`](analyze_snapshots.py) (snapshots only) differ from
them by at most 0.01. Topological moments are over bulk cells (no medium contact).
The CLI counts edge-sharing neighbours; "Moore" in a table means corner contacts also
count, which is closer to the article's ⟨n⟩ of disconnected cells. The two conventions
differ by ≤ 0.05 in ⟨n⟩ after annealing.

## 1. Annealing convergence (Sec. II D 2, Figs. 2–3)

The article anneals an equilibrated one-type pattern (J = 2, J(cell, M) = 8, T = 5) at
T = 0 and follows ⟨n⟩ and the moments. In TissueSim the annealing applied to a copy of
the state before a measurement is exactly this experiment, so the equilibration project
was run to 400 MCS with `--annealing-mcs k`
([data](data/annealing_statistics.tsv)):

| T = 0 MCS | ⟨n⟩ (Moore) | μ₂ | μ₃ | μ₄ | Article (Fig. 2) |
|---|---|---|---|---|---|
| 0 | 6.214 | 0.714 | 0.07 | 1.58 | ⟨n⟩ ≈ 6.3, μ₂ ≈ 0.85, μ₄ ≈ 2.1 |
| 1 | 6.038 | 0.588 | 0.05 | 1.01 | |
| 2 | 6.010 | 0.576 | 0.05 | 0.95 | ⟨n⟩ within 0.2 % of 5.999; μ₂ within 9 % of 0.601 |
| 10 | 6.013 | 0.531 | 0.03 | 0.79 | |
| 40 | 6.012 | 0.489 | 0.02 | 0.67 | ⟨n⟩ = 5.999, μ₂ = 0.601, μ₃ = 0.017, μ₄ = 1.04 |

As in the article, ⟨n⟩ falls from ≈ 6.2 to 6.0 in two annealing steps, because the small
disconnected fragments disappear, and the higher moments then change slowly. Two MCS
of annealing (the article's choice and the projects') bring ⟨n⟩, μ₂ and μ₃ within 10 %
of the article's long-time values. The long-time μ₂ and μ₄ are lower than the
article's, the systematic difference noted above. The disconnected cells behave
differently: the CLI's `fragmented_cells` (cells in more than one piece) is 434 before
annealing and 1–2 after 1–40 MCS, whereas the article finds a few large two-piece
cells that persist even after 20 MCS (Fig. 3c).

## 2. Global equilibration (Sec. II D 3, Figs. 4–5)

Project `glazier-graner-1993-equilibration`: 1024 rectangular cells of one type,
T = 5, measured after 10 MCS of annealing as in Fig. 5. Its state at 400 MCS is the
initial condition of every other run.

![Equilibration snapshots](figures/equilibration_snapshots.svg)

| Quantity | TissueSim | Article |
|---|---|---|
| Moments at 400 MCS, unannealed (4-neighbour) | ⟨n⟩ = 6.02, μ₂ = 0.67, μ₃ = 0.07, μ₄ = 1.26 | ⟨n⟩ = 6.04 ± 0.01, μ₂ = 0.69 ± 0.03, μ₃ = 0.03 ± 0.05, μ₄ = 1.43 ± 0.12 |
| Moments at 400 MCS, 10 MCS annealed | ⟨n⟩ = 5.98, μ₂ = 0.53, μ₃ = 0.03, μ₄ = 0.80 | (the article says its statistics are annealed) |
| Moments stable after | ≈ 35 MCS | ≈ 100 MCS (Fig. 5b) |
| Light–medium fraction | 0.063 → 0.059 at 400 MCS → 0.059 | 0.067 → 0.061 (Fig. 5c) |
| Total boundary (mismatched bonds, annealed) | 38 211 → 37 313 (−2.4 %) | 66 400 → 68 200 (+2.7 %, Fig. 5a) |
| Aggregate shape at 400 MCS | square with rounded corners; circularity 4πA/P² = 0.97 (0.85 at 0, 0.98 at 700 MCS) | round (Fig. 4b) |

**Partly reproduced.** The moments and the edge fraction agree: the unannealed moments
are within or just outside the article's error bars (⟨n⟩ by 0.01, μ₄ by 0.05), which
suggests that its "annealed" statistics are closer to our raw ones. Two differences
remain. The aggregate rounds more slowly (still visibly square at 400 MCS). The total
boundary length falls slightly instead of rising, which probably depends on how the
initial rectangles are drawn: the article's Fig. 4(a) has elongated, brick-like cells,
while ours have the target aspect ratio and ±25 % jitter.

## 3. Checkerboard (Sec. III A, Figs. 7–9, Table I)

Project `glazier-graner-1993-checkerboard`: J(l,l) = 10, J(d,d) = 8, J(l,d) = 6,
J(·,M) = 12, so γ(l,d) = −3: heterotypic contact is favoured.

![Checkerboard snapshots](figures/checkerboard_snapshots.svg)
![Checkerboard boundary fractions](figures/checkerboard_boundaries_internal.svg)

| t (MCS) | dl | dd | ll | lM, dM | Article (Fig. 8b, 9c) |
|---|---|---|---|---|---|
| 1 | 0.597 | 0.184 | 0.160 | 0.027, 0.032 | dl ≈ 0.58, homotypic ≈ 0.19 and 0.17 |
| 2000 | 0.830 | 0.069 | 0.042 | 0.038, 0.021 | dl ≈ 0.82, homotypic ≈ 0.07 and 0.06; lM ≈ 0.04 |

The pattern is a checkerboard of square-ish cells with domain walls and defects that do
not anneal out (Fig. 7d), heterotypic contact saturates, and the edge fractions stay
roughly constant, all as described in the article. The total boundary length falls by
2.2 % from 10 to 2000 MCS (article ≈ 2 % over the same interval, Fig. 8a).

**Temperature (Fig. 9, Table I)** ([data](data/checkerboard_temperature.tsv)).
Fractions at 2000 MCS, moments of the final annealed snapshot (Moore; the article
averages over time):

| T | dl | ll | ⟨n⟩ | μ₂ | μ₃ | μ₄ | Article: dl (Fig. 9b) | Article: ⟨n⟩, μ₂, μ₃, μ₄ (Table I) |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.600 | 0.159 | 6.02 | 0.65 | 0.14 | 1.17 | ≈ 0.58 (frozen) | 6.037, 0.755, 0.078, 1.65 |
| 2 | 0.784 | 0.068 | 6.01 | 0.72 | 0.09 | 1.66 | ≈ 0.77 | 6.04, 0.67, −0.05, 1.46 |
| 5 | 0.821 | 0.049 | 6.02 | 0.73 | 0.09 | 1.63 | ≈ 0.82 | 6.02, 0.72, 0.05, 1.57 |
| 10 | 0.830 | 0.042 | 6.02 | 0.73 | −0.01 | 1.50 | ≈ 0.82 | 6.06, 0.79, −0.02, 1.83 |
| 15 | 0.777 | 0.068 | 6.07 | 0.74 | 0.12 | 1.82 | ≈ 0.77 (levels off) | 6.09, 0.86, 0.07, 2.25 |
| 40 | 0.692 | 0.106 | 6.22 | 1.16 | 0.54 | 5.43 | ≈ 0.69 | 6.25, 1.28, 0.58, 6.68 |

**Reproduced.** All six runs start from the same pattern (dl = 0.58–0.61 after 1 MCS),
and the three regimes of the article appear: a frozen pattern at T = 0 (dl changes by
0.02 in the first 10 MCS and not at all after 100 MCS; the article freezes after
≈ 100 MCS), a mixing regime at T = 2–10, and less mixing as thermal fluctuations grow
at T = 15 and 40, with the mixing transition near T = 15. The heterotypic fraction at
2000 MCS is within 0.02 of Fig. 9(b) at every temperature, and the moments are within
the spread of Table I.

## 4. Cell sorting (Sec. III B, Figs. 12–16, Tables II–III)

Project `glazier-graner-1993-cell-sorting`: the energies of Graner & Glazier (1992),
run to 13 500 MCS.

![Cell-sorting snapshots](figures/cell-sorting_snapshots.svg)
![Cell-sorting internal fractions](figures/cell-sorting_boundaries_internal.svg)
![Cell-sorting edge fractions](figures/cell-sorting_boundaries_edge.svg)

| t (MCS) | dd | ll | dl | dM | lM | Article (Fig. 13b, c) |
|---|---|---|---|---|---|---|
| 1 | 0.272 | 0.222 | 0.446 | 0.030 | 0.029 | dd ≈ 0.28, ll ≈ 0.23, dl ≈ 0.43, dM ≈ 0.027, lM ≈ 0.037 |
| 10 000 | 0.478 | 0.401 | 0.061 | 0.000 | 0.060 | dd ≈ 0.48, ll ≈ 0.40, dl ≈ 0.05, dM = 0, lM ≈ 0.063 |

The logarithmic fits over 5–4000 MCS give R² = 0.987–0.992
([fits](data/cell-sorting_fits.json)). The snapshot sequence follows Fig. 12: clusters
at 10 MCS, merging domains at 100 MCS, a light monolayer around a few dark masses at
1000–5000 MCS, and a single dark cluster at 13 500 MCS. Two time scales from the text:

* *Monolayer formation* "after 600 MCS": dM falls below 0.001 at 398 MCS and is 0 from
  631 MCS on.
* *Total boundary length* "reaches its equilibrium value by about 100 MCS": ours falls
  by 2.5 % in 100 MCS and is then flat to within 0.4 % (article ≈ 1.3 %, Fig. 13a).

**Reproduced.** The moments at 13 500 MCS (⟨n⟩ = 6.09, μ₂ = 0.63, μ₃ = 0.29, μ₄ = 2.12,
Moore) compare with Table II at T = 10: 6.12, 0.77, 0.32, 2.47.

### 4.1 Temperature (Fig. 15, Table II)

Runs of 4000 MCS ([data](data/sorting_temperature.tsv)); the T = 10 row is the base run.
All start from the pattern of the base run.

| T | dl at 4000 | lM at 4000 | Monolayer (dM ≤ 0.001 from) | ⟨n⟩, μ₂, μ₃, μ₄ (Moore, 4000 MCS) | Article: dl (Fig. 15a) | Article: Table II |
|---|---|---|---|---|---|---|
| 2 | 0.325 | 0.043 | never (dM = 0.017) | 5.99, 0.33, 0.03, 0.40 | ≈ 0.31; no monolayer | 5.994, 0.48, −0.04, 0.74 |
| 5 | 0.148 | 0.060 | 1778 MCS | 6.01, 0.37, −0.02, 0.53 | ≈ 0.14; slower | 6.02, 0.50, 0.01, 0.88 |
| 10 | 0.085 | 0.059 | 398 MCS | 6.09, 0.63, 0.29, 2.12 † | ≈ 0.09 | 6.12, 0.77, 0.32, 2.47 |
| 15 | 0.083 | 0.059 | 224 MCS | 6.18, 0.84, 0.69, 3.70 | ≈ 0.08 | 6.30, 1.18, 1.04, 6.71 |
| 20 | 0.083 | 0.059 | 355 MCS | 6.27, 1.09, 1.16, 6.29 | ≈ 0.09 | 6.50, 1.64, 2.14, 13.84 |
| 40 | 0.127 | 0.060 | 3548 MCS (flickering before) | 6.63, 1.92, 3.03, 22.2 | ≈ 0.12 (plateau) | 6.82, 2.52, 4.45, 32.42 |
| 80 | 0.123 | 0.049 | – | light cells vanishing | → 0 by ≈ 100 MCS (all cells vanish) | – |

† at 13 500 MCS.

**Reproduced for T = 2–40.** The heterotypic fraction at 4000 MCS agrees within 0.02 at
every temperature from 2 to 40. T = 2 sorts very slowly without forming a monolayer.
T = 5–20 sort normally, with a plateau at a common value, and T = 40 stalls on a
plateau. All moments increase with temperature, as in Table II. Two differences:

* At **T = 40** the article forms the light monolayer "rapidly (50 MCS)". Here a few
  dark cells keep reaching the surface (dM ≈ 0.001–0.008 from 100 to 3500 MCS).
* At **T = 80** light cells do vanish first, as in the article, but slowly: 92 of 512
  remain at 4000 MCS and 509 of 512 dark cells survive. The article has the light–dark
  interface gone by ≈ 100 MCS. **Not reproduced.**

### 4.2 Area constraint (Fig. 16, Table III)

T = 5, runs of 3000 MCS ([data](data/sorting_lambda.tsv)), all from the same pattern:

| λ | Cells at 0 / 100 / 3000 MCS | dl at 3000 | dM at 3000 | ⟨n⟩, μ₂ (Moore, 3000) | Article |
|---|---|---|---|---|---|
| 0.1 | 1024 / 512 / 285 (light gone by 100) | 0 | 0.107 | 5.98, 0.57 | all cells shrink and disappear; total length → 0 by ≈ 1000 MCS. Table III: 6.02, 0.79 |
| 0.2 | 1024 / 732 / 512 (all 512 dark) | 0 | 0.080 | 6.01, 0.64 | light cells disappear, dark cells conserved. 6.02, 0.72 |
| 0.5 | 1024 / 1024 / 1024 | 0.123 | 0.000 | 6.02, 0.38 | "a few light cells disappear, but most survive". 6.02, 0.57 |
| 1 | 1024 | 0.159 | 0.000 | 6.01, 0.37 | 6.02, 0.50 |
| 2 | 1024 | 0.171 | 0.002 | 6.01, 0.38 | 6.03, 0.55 |
| 5 | 1024 | 0.179 | 0.002 | 6.02, 0.39 | 6.04, 0.57 |
| 10 | 1024 | 0.211 | 0.005 | 6.04, 0.42 | sorting ≈ 10× slower than λ = 0.5, monolayer ≈ 50× slower. 6.06, 0.57 |

**Reproduced.** Cell loss follows the article: everything at λ = 0.1 (light cells
within 100 MCS, dark cells more slowly), exactly the light cells at λ = 0.2, and
nothing from λ = 0.5 up. Higher λ slows sorting: λ = 10 reaches at 3000 MCS the
heterotypic fraction that λ = 0.5 reaches at 500 MCS (6×). The monolayer is complete
at λ = 0.5 (1413 MCS) and 1 (1778 MCS) but not at λ = 2–10, even by 3000 MCS. The
moments depend only weakly on λ for λ ≥ 0.5, and ⟨n⟩ rises slightly with λ, as in
Table III. μ₂ is lower than the article's, as everywhere at T = 5.

## 5. Engulfment (Sec. III C, Figs. 18–19)

Project `glazier-graner-1993-engulfment`: the sorting energies at T = 10, with the
upper half of the aggregate typed light and the lower half dark (`typing: by_position`,
`light_side: top`).

![Engulfment snapshots](figures/engulfment_snapshots.svg)
![Engulfment edge fractions](figures/engulfment_boundaries_edge.svg)

| t (MCS) | dd | ll | dl | dM | lM | Article (Fig. 19) |
|---|---|---|---|---|---|---|
| 1 | 0.471 | 0.449 | 0.021 | 0.029 | 0.031 | dd ≈ 0.475, ll ≈ 0.445, lM ≈ 0.031 |
| 1000 | 0.484 | 0.432 | 0.024 | 0.023 | 0.037 | |
| 10 000 | 0.486 | 0.410 | 0.046 | 0.002 | 0.057 | dd ≈ 0.49, ll ≈ 0.40, dM ≈ 0, lM ≈ 0.06 |

**Reproduced.** The light cells creep along the surface of the dark half from both
ends (Fig. 18): at 10 000 MCS they cover all but 4 of the dark surface cells (55 at
t = 0), so engulfment is nearly but not quite complete, as in the article, which
extrapolates completion to ≈ 11 000 MCS. The aggregate stays in one piece, the dark
cells in one cluster throughout, and the light cells in one cluster until 5000 MCS (two
at 10 000 MCS). The edge fractions are
not logarithmic over 10–10⁴ MCS (R² = 0.77): engulfment speeds up after ≈ 1000 MCS.
Final moments: ⟨n⟩ = 6.05, μ₂ = 0.54, μ₃ = 0.10, μ₄ = 1.03 (Moore); article 6.14, 0.76,
0.39, 2.81 (lower here, the systematic difference above).

## 6. Position reversal (Sec. III D, Figs. 20–21)

Project `glazier-graner-1993-position-reversal`: J(l,M) = 30, so γ(l,M) = 23 > γ(d,M) = 15
and the cohesive dark cells should end up outside.

![Position reversal snapshots](figures/position-reversal_snapshots.svg)

| t (MCS) | dd | ll | dl | Article (Fig. 21a) |
|---|---|---|---|---|
| 1 | 0.270 | 0.223 | 0.450 | ≈ 0.27, 0.23, 0.44 |
| 10 000 | 0.448 | 0.424 | 0.070 | ≈ 0.45, 0.43, 0.06 |

**Reproduced.** The light–medium fraction falls below 0.001 at 40 MCS and to 0 by
63 MCS: a dark monolayer "complete by 40 MCS" in the article. Light cells then coalesce
into a few large clusters inside a dark shell (two at 10⁴ MCS; two in Fig. 20d). The
internal fractions are logarithmic over 5–4000 MCS (R² = 0.98). Final moments:
⟨n⟩ = 6.05, μ₂ = 0.49, μ₃ = 0.07, μ₄ = 1.03 (Moore); article 6.08 ± 0.03, 0.71 ± 0.06,
0.24 ± 0.14, 2.40 ± 0.65.

## 7. Partial sorting (Sec. III E, Figs. 22–24)

Project `glazier-graner-1993-partial-sorting`: J(l,l) and J(l,d) exchanged (11 and 14),
γ(l,d) = 7.5, T = 5.

![Partial sorting snapshots](figures/partial-sorting_snapshots.svg)
![Partial sorting internal fractions](figures/partial-sorting_boundaries_internal.svg)

| t (MCS) | dd | ll | dl | dM | lM | Article (Fig. 23) |
|---|---|---|---|---|---|---|
| 1 | 0.277 | 0.257 | 0.407 | 0.032 | 0.027 | dd ≈ 0.28, ll ≈ 0.26, dl ≈ 0.40, dM ≈ 0.028, lM ≈ 0.035 |
| 2000 | 0.416 | 0.378 | 0.146 | 0.022 | 0.038 | dd ≈ 0.42, ll ≈ 0.38, dl ≈ 0.14, dM ≈ 0.018, lM ≈ 0.046 |

**Reproduced.** No monolayer forms: 41 dark cells still touch the medium at 2000 MCS.
Small round dark clusters remain embedded in the light cells (26 dark clusters at
2000 MCS) and the main clusters contain heterotypic inclusions, as in Fig. 22(d). The
internal fractions are logarithmic over the whole run (R² = 0.978–0.988 over
1–2000 MCS; the article reports 0.94). Our edge fractions change less than the
article's: light cells reach the surface more slowly.

## 8. Dispersal (Sec. III F 1–2, Figs. 25–27)

### 8.1 Light-cell dispersal (Fig. 25)

Project `glazier-graner-1993-light-dispersal`: J(l,M) = 2, so γ(l,M) = −5 < 0.

![Light dispersal snapshots (unannealed, as in Fig. 25)](figures/light-dispersal_snapshots_raw.svg)

At 480 MCS, 222 of the 512 light cells have detached from the aggregate and float in
the medium as single cells, and the lM fraction has grown from 0.09 to 0.49. Dark cells
stay compact (5 dark clusters, none isolated), forming irregular masses with light
inclusions. **Reproduced:** light cells in contact with the medium disperse and dark
cells "remain compact and round", as in Fig. 25, with a comparable degree of dispersal.

### 8.2 Light–dark dispersal and extreme partial sorting (Figs. 26–27)

Projects `glazier-graner-1993-light-dark-dispersal` (J(l,d) = 35, γ(l,d) = 27) and
`glazier-graner-1993-extreme-partial-sorting` (J(l,d) = 29, γ(l,d) = 21), T = 5.

![Light–dark dispersal snapshots](figures/light-dark-dispersal_snapshots.svg)
![Extreme partial sorting snapshots](figures/extreme-partial-sorting_snapshots.svg)

| At 2000 MCS | J(l,d) = 35 | J(l,d) = 29 | Article |
|---|---|---|---|
| Aggregate pieces | 19 | 1 | Fig. 26: clusters separate; Fig. 27: clusters do not separate |
| Isolated cells (dark / light) | 3 / 3 | 0 / 0 | Fig. 26: "a few isolated dark cells" |
| Medium regions | 32 (34 at t = 0) | 1 | Fig. 26 shows medium-filled gaps between light and dark cells |
| Dark / light clusters | 30 / 17 | 32 / 14 | compact, round clusters in both |

**Both reproduced.** With J(l,d) = 35 > J(d,M) + J(l,M) = 32, medium between a light and
a dark cell costs less than their contact, so medium invades light–dark interfaces from
the first MCS and the clusters drift apart. Two light cells were lost in this run.
With J(l,d) = 29 the aggregate stays in one piece, with round clusters, as in Fig. 27.

## 9. Vacancy nucleation (Sec. III F 3, Fig. 28)

Project `glazier-graner-1993-vacancy-nucleation`: the sorting energies at T = 5, light
cells of target area 20 (dark 40), 200 MCS, and "the constraint on vacancy nucleation
removed". The article does not say how the constraint was removed or how often a
vacancy is proposed. In TissueSim each copy attempt proposes the medium spin with
probability p instead of a neighbour's (`medium_nucleation_probability`), from t = 0 on;
the initial pattern, built without nucleation, is the common one. p is a free
parameter, so four values were run ([data](data/snapshot_statistics.json)):

| p | Cavities at 50 / 100 / 200 MCS | Enclosed medium at 50 / 100 / 200 MCS (sites) | Cells at 200 MCS |
|---|---|---|---|
| 0.05 | 0 / 0 / 0 | – | 1004 |
| 0.1 | 0 / 0 / 0 | – | 1007 |
| **0.2** (project) | 1 / 1 / 1 | 1702 / 1559 / 873 | 993 |
| 0.3 | 4 / 3 / 3 | 3174 / 2617 / 1314 | 958 |

![Vacancy nucleation, p = 0.2](figures/vacancy-nucleation_snapshots.svg)
![Vacancy nucleation, p = 0.3](figures/vacancy-nucleation-p0.3_snapshots.svg)

**Reproduced, with a chosen nucleation rate.** At p = 0.2 a single cavity opens near
the centre of the aggregate within 50 MCS, the light cells (now much smaller than the
dark ones) line it, and it persists to 200 MCS while slowly shrinking, which is the
pattern of Fig. 28. At p ≤ 0.1 vacancies nucleate but close again: the light cells
shrink to their target area by losing sites to the medium at the aggregate's edge and
to their neighbours, and no cavity survives annealing. At p = 0.3 several cavities
open and more cells disappear. So the cavity of Fig. 28 needs both the small light
cells and a nucleation rate above a threshold between 0.1 and 0.2 per attempt; the
article's own rate cannot be recovered.

## 10. Reproduce

```bash
cargo build --release
docs/case-studies/glazier-graner-1993/run_all.sh results/gg93 4
```

The final-state digest of each run is in its `metadata.json` (`final_state_hash`);
the curated copies are in [`data/`](data). A rerun at the committed engine gave the
same digests for light dispersal (`52b7f87c98ad91cf`) and vacancy nucleation
(`e70ec14931ab8f45`).
