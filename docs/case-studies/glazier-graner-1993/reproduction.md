# Case study: reproducing Glazier & Graner (1993)

J. A. Glazier and F. Graner, *Simulation of the differential adhesion driven
rearrangement of biological cells*, Phys. Rev. E **47**, 2128–2154 (1993),
doi:[10.1103/PhysRevE.47.2128](https://doi.org/10.1103/PhysRevE.47.2128).

The [experiment inventory](experiments.md) lists the 14 simulated experiments of the
article and the project file for each. This report gives the results of the 12 that
TissueSim can express, and compares them with the article.

Everything below was computed by TissueSim 0.1.0 (release build) with
[`run_all.sh`](run_all.sh), seed 42, on the projects in
[`projects/glazier-graner-1993/`](../../../projects/glazier-graner-1993/): 33 runs, about
25 minutes on 4 cores. Values attributed to the article were **read off its figures by
eye** (uncertain by about ±0.01–0.02 in a fraction) unless they come from its tables or
text. Each experiment is a single run with one seed, so differences of a few
hundredths in a fraction are within run-to-run variation (the
[1992 case study](../graner-glazier-1992/reproduction.md) measured ±0.01–0.015 over five seeds).

## Summary

| # | Experiment | Verdict | Main evidence |
|---|---|---|---|
| 1 | Annealing convergence (Figs. 2–3) | **reproduced** | ⟨n⟩ 6.27 → 6.02 in 2 MCS (article ≈ 6.3 → 6.0); μ₂, μ₄ settle ≈ 25 % / 50 % lower |
| 2 | Global equilibration (Figs. 4–5) | **partly** | raw moments at 400 MCS match the article; the aggregate rounds more slowly; total boundary length falls instead of rising |
| 3 | Checkerboard (Figs. 7–8) | **reproduced** | heterotypic fraction 0.59 → 0.84 (article ≈ 0.58 → 0.82); Table I moments at T = 10 within error |
| 4 | Checkerboard vs. T (Fig. 9, Table I) | **reproduced** (with a caveat on the initial condition) | frozen at T = 0, best mixing at T = 5–10, less at 15 and 40 |
| 5 | Cell sorting (Figs. 12–14) | **reproduced** | fractions at 1 and 10⁴ MCS within 0.02; light monolayer; one dark cluster |
| 6 | Sorting vs. T (Fig. 15, Table II) | **reproduced** for T = 2–40, **not** for T = 80 | heterotypic fraction at 4000 MCS within 0.01 for T = 2–40; moments grow with T |
| 7 | Sorting vs. λ (Fig. 16, Table III) | **reproduced** | cells lost at λ = 0.1 (all) and 0.2 (light only); sorting and monolayer slow down with λ |
| 8 | Engulfment (Figs. 18–19) | **not expressible** | no half/half typing |
| 9 | Position reversal (Figs. 20–21) | **reproduced** | dark monolayer by 35 MCS (article: 40 MCS); fractions within 0.015 |
| 10 | Partial sorting (Figs. 22–24) | **reproduced** | no monolayer, persistent dark inclusions; fractions within 0.01 |
| 11 | Light-cell dispersal (Fig. 25) | **reproduced qualitatively** | 100 light cells detached by 480 MCS; dark cells compact; dispersal less complete than in the figure |
| 12 | Light–dark dispersal (Fig. 26) | **reproduced** | aggregate splits into 21 pieces; isolated dark cells; medium-filled gaps |
| 13 | Extreme partial sorting (Fig. 27) | **reproduced** | compact round clusters that stay in one piece |
| 14 | Vacancy nucleation (Fig. 28) | **not expressible** | one target area for all cells |

Two systematic differences run through the results:

* **Topological moments after annealing are lower than in the article** at low
  temperature (μ₂ ≈ 0.35–0.5 where the article has 0.5–0.7). The unannealed moments
  match the article closely (Sec. 1), so the difference comes from the T = 0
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
The CLI measures them with the Crofton estimator; the mismatched-bond fractions of
[`analyze_snapshots.py`](analyze_snapshots.py) differ from them by at most 0.002 in
every snapshot. Topological
moments are over bulk cells (no medium contact). The CLI counts edge-sharing
neighbours; "Moore" in a table means corner contacts also count, which is closer to
the article's ⟨n⟩ of disconnected cells. The two conventions differ by ≤ 0.05 in ⟨n⟩
after annealing.

## 1. Annealing convergence (Sec. II D 2, Figs. 2–3)

The article anneals an equilibrated one-type pattern (J = 2, J(cell, M) = 8, T = 5) at
T = 0 and follows ⟨n⟩ and the moments. In TissueSim the annealing applied to a copy of
the state before a measurement is exactly this experiment, so the equilibration project
was run to 400 MCS with `--annealing-mcs k`
([data](data/annealing_statistics.tsv)):

| T = 0 MCS | ⟨n⟩ (Moore) | μ₂ | μ₃ | μ₄ | Article (Fig. 2) |
|---|---|---|---|---|---|
| 0 | 6.269 | 0.733 | 0.08 | 1.62 | ⟨n⟩ ≈ 6.3, μ₂ ≈ 0.85, μ₄ ≈ 2.1 |
| 1 | 6.021 | 0.546 | 0.03 | 0.88 | |
| 2 | 6.017 | 0.532 | 0.03 | 0.80 | ⟨n⟩ within 0.2 % of 5.999; μ₂ within 9 % of 0.601 |
| 10 | 5.999 | 0.482 | 0.02 | 0.65 | |
| 40 | 6.003 | 0.449 | 0.02 | 0.54 | ⟨n⟩ = 5.999, μ₂ = 0.601, μ₃ = 0.017, μ₄ = 1.04 |

As in the article, ⟨n⟩ falls from ≈ 6.3 to 6.0 in two annealing steps, because the small
disconnected fragments disappear, and the higher moments then change slowly. Two MCS
of annealing (the article's choice and the projects') bring ⟨n⟩ and μ₃ to their
long-time values. The long-time μ₂ and μ₄ are lower than the article's, the systematic
difference noted above. The disconnected cells behave differently: the CLI's
`fragmented_cells` (cells in more than one piece) is 442 before annealing, 3–4 after
1–2 MCS and 0 after 10 MCS, whereas the article finds a few large two-piece cells that
persist even after 20 MCS (Fig. 3c).

## 2. Global equilibration (Sec. II D 3, Figs. 4–5)

Project `glazier-graner-1993-equilibration`: 1024 rectangular cells of one type,
T = 5, measured after 10 MCS of annealing as in Fig. 5.

![Equilibration snapshots](figures/equilibration_snapshots.svg)

| Quantity | TissueSim | Article |
|---|---|---|
| Moments at 400 MCS, unannealed (4-neighbour) | ⟨n⟩ = 6.04, μ₂ = 0.68, μ₃ = 0.03, μ₄ = 1.36 | ⟨n⟩ = 6.04 ± 0.01, μ₂ = 0.69 ± 0.03, μ₃ = 0.03 ± 0.05, μ₄ = 1.43 ± 0.12 |
| Moments at 400 MCS, 10 MCS annealed | ⟨n⟩ = 5.98, μ₂ = 0.48, μ₃ = 0.02, μ₄ = 0.64 | (the article says its statistics are annealed) |
| Moments stable after | ≈ 35 MCS | ≈ 100 MCS (Fig. 5b) |
| Light–medium fraction | 0.064 → 0.060 at 400 MCS → 0.059 | 0.067 → 0.061 (Fig. 5c) |
| Total boundary (mismatched bonds, annealed) | 38 211 → 37 365 (−2.2 %) | 66 400 → 68 200 (+2.7 %, Fig. 5a) |
| Aggregate shape at 400 MCS | square with rounded corners; circularity 4πA/P² = 0.94 (0.98 at 700 MCS) | round (Fig. 4b) |

**Partly reproduced.** The moments and the edge fraction agree. The unannealed moments
match the article's published values to within its error bars, which suggests that its
"annealed" statistics are closer to our raw ones. Two differences remain. The
aggregate rounds more slowly (still visibly square at 400 MCS). The total boundary
length falls slightly instead of rising, which probably depends on how the initial
rectangles are drawn: the article's Fig. 4(a) has elongated, brick-like cells, while
ours have the target aspect ratio and ±25 % jitter.

## 3. Checkerboard (Sec. III A, Figs. 7–9, Table I)

Project `glazier-graner-1993-checkerboard`: J(l,l) = 10, J(d,d) = 8, J(l,d) = 6,
J(·,M) = 12, so γ(l,d) = −3: heterotypic contact is favoured.

![Checkerboard snapshots](figures/checkerboard_snapshots.svg)
![Checkerboard boundary fractions](figures/checkerboard_boundaries_internal.svg)

| t (MCS) | dl | dd | ll | lM, dM | Article (Fig. 8b, 9c) |
|---|---|---|---|---|---|
| 1 | 0.586 | 0.188 | 0.163 | 0.035, 0.027 | dl ≈ 0.58, homotypic ≈ 0.19 and 0.17 |
| 2000 | 0.839 | 0.064 | 0.038 | 0.035, 0.024 | dl ≈ 0.82, homotypic ≈ 0.07 and 0.06; lM ≈ 0.04 |

The pattern is a checkerboard of square-ish cells with domain walls and defects that do
not anneal out (Fig. 7d), heterotypic contact saturates, and the edge fractions stay
roughly constant, all as described in the article. The total boundary length falls by
1.7 % from 10 to 2000 MCS (article ≈ 2 % over the same interval, Fig. 8a). Our first
10 MCS differ because our initial pattern was equilibrated as one type with these
energies, not with the article's.

**Temperature (Fig. 9, Table I)** ([data](data/checkerboard_temperature.tsv)).
Fractions at 2000 MCS, moments of the final annealed snapshot (Moore; the article
averages over time):

| T | dl | ll | ⟨n⟩ | μ₂ | μ₃ | μ₄ | Article: dl (Fig. 9b) | Article: ⟨n⟩, μ₂, μ₃, μ₄ (Table I) |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.543 | 0.190 | 6.05 | 0.44 | 0.03 | 0.57 | ≈ 0.58 (frozen) | 6.037, 0.755, 0.078, 1.65 |
| 2 | 0.776 | 0.068 | 6.01 | 0.65 | 0.08 | 1.32 | ≈ 0.77 | 6.04, 0.67, −0.05, 1.46 |
| 5 | 0.837 | 0.042 | 6.02 | 0.80 | 0.08 | 1.83 | ≈ 0.82 | 6.02, 0.72, 0.05, 1.57 |
| 10 | 0.839 | 0.038 | 6.02 | 0.86 | −0.04 | 1.88 | ≈ 0.82 | 6.06, 0.79, −0.02, 1.83 |
| 15 | 0.786 | 0.062 | 6.07 | 0.68 | 0.00 | 1.31 | ≈ 0.77 (levels off) | 6.09, 0.86, 0.07, 2.25 |
| 40 | 0.700 | 0.103 | 6.22 | 1.17 | 0.65 | 5.56 | ≈ 0.69 | 6.25, 1.28, 0.58, 6.68 |

**Reproduced.** The three regimes of the article appear: a frozen pattern at T = 0 (hardly any
change after 10 MCS; the article freezes after ≈ 100 MCS), a mixing regime at
T = 2–10, and less mixing as thermal fluctuations grow at T = 15 and 40, with the
mixing transition near T = 15. The moments agree with Table I for T = 2–10 and 40.
**Caveat:** our runs do not share one initial pattern, because the initial aggregate is
equilibrated at the run's temperature. At T = 0 the aggregate never rounds, which
explains the different T = 0 moments ([limitation 3](experiments.md#what-the-model-cannot-express-yet)).

## 4. Cell sorting (Sec. III B, Figs. 12–16, Tables II–III)

Project `glazier-graner-1993-cell-sorting`: the parameters of Graner & Glazier (1992),
run to 13 500 MCS.

![Cell-sorting snapshots](figures/cell-sorting_snapshots.svg)
![Cell-sorting internal fractions](figures/cell-sorting_boundaries_internal.svg)
![Cell-sorting edge fractions](figures/cell-sorting_boundaries_edge.svg)

| t (MCS) | dd | ll | dl | dM | lM | Article (Fig. 13b, c) |
|---|---|---|---|---|---|---|
| 1 | 0.287 | 0.225 | 0.429 | 0.026 | 0.033 | dd ≈ 0.28, ll ≈ 0.23, dl ≈ 0.43, dM ≈ 0.027, lM ≈ 0.037 |
| 10 000 | 0.477 | 0.398 | 0.067 | 0.000 | 0.059 | dd ≈ 0.48, ll ≈ 0.40, dl ≈ 0.05, dM = 0, lM ≈ 0.063 |

The logarithmic fits over 5–4000 MCS give R² = 0.987–0.990
([fits](data/cell-sorting_fits.json)). The snapshot sequence follows Fig. 12: clusters
at 10 MCS, merging domains at 100 MCS, a light monolayer and a C-shaped dark mass at
1000–5000 MCS, and a single off-centre dark cluster at 13 500 MCS. Two time scales from
the text:

* *Monolayer formation* "after 600 MCS": dM is 0.0013 at 631 MCS and reaches 0 by
  3000 MCS; one or two dark cells linger at the surface between 300 and 1000 MCS.
* *Total boundary length* "reaches its equilibrium value by about 100 MCS": ours falls
  by 4.0 % in 100 MCS and is then flat to within 0.3 % (article ≈ 1.3 %, Fig. 13a).

**Reproduced.** The Table II moments at T = 10 (⟨n⟩ = 6.12, μ₂ = 0.77, μ₃ = 0.32,
μ₄ = 2.47) compare with 6.09, 0.66, 0.45, 2.78 (Moore, 13 500 MCS).

### 4.1 Temperature (Fig. 15, Table II)

Runs of 4000 MCS ([data](data/sorting_temperature.tsv)); the T = 10 row is the base run.

| T | dl at 4000 | lM at 4000 | Monolayer (dM ≤ 0.001) | ⟨n⟩, μ₂, μ₃, μ₄ (Moore, 4000 MCS) | Article: dl (Fig. 15a) | Article: Table II |
|---|---|---|---|---|---|---|
| 2 | 0.300 | 0.044 | never (dM = 0.019) | 5.99, 0.32, −0.01, 0.33 | ≈ 0.31; no monolayer | 5.994, 0.48, −0.04, 0.74 |
| 5 | 0.143 | 0.060 | ≈ 1600 MCS | 6.01, 0.35, 0.01, 0.51 | ≈ 0.14; slower | 6.02, 0.50, 0.01, 0.88 |
| 10 | 0.090 | 0.060 | ≈ 1000 MCS | 6.09, 0.66, 0.45, 2.78 † | ≈ 0.09 | 6.12, 0.77, 0.32, 2.47 |
| 15 | 0.078 | 0.060 | ≈ 320 MCS | 6.21, 1.01, 0.94, 5.12 | ≈ 0.08 | 6.30, 1.18, 1.04, 6.71 |
| 20 | 0.089 | 0.059 | ≈ 700 MCS | 6.35, 1.31, 1.98, 12.5 | ≈ 0.09 | 6.50, 1.64, 2.14, 13.84 |
| 40 | 0.116 | 0.060 | ≈ 2500 MCS | 6.54, 2.06, 4.70, 29.6 | ≈ 0.12 (plateau) | 6.82, 2.52, 4.45, 32.42 |
| 80 | 0.127 | 0.059 | – | light cells vanishing | → 0 by ≈ 100 MCS (all cells vanish) | – |

† at 13 500 MCS.

**Reproduced for T = 2–40.** The heterotypic fraction at 4000 MCS agrees within 0.01 at
every temperature from 2 to 40. T = 2 sorts very slowly without forming a monolayer.
T = 5–20 sort normally, with a plateau at a common value, and T = 40 stalls on a
plateau. All moments increase with temperature, as in Table II. Two differences:

* At **T = 40** the article forms the light monolayer "rapidly (50 MCS)". Here a few
  dark cells keep reaching the surface (dM ≈ 0.002–0.004 from 300 to 2000 MCS) until
  ≈ 2500 MCS.
* At **T = 80** light cells do vanish first, as in the article, but slowly: 115 of 512
  remain at 4000 MCS and dark cells survive. The article has the light–dark interface
  gone by ≈ 100 MCS. **Not reproduced.**

The initial pattern of each run was equilibrated at that run's temperature (see the
caveat in Sec. 3). It is visibly squarer at T = 2 and 5 than at T = 10.

### 4.2 Area constraint (Fig. 16, Table III)

T = 5, runs of 3000 MCS ([data](data/sorting_lambda.tsv)):

| λ | Cells at 0 / 100 / 3000 MCS | dl at 3000 | dM at 3000 | ⟨n⟩, μ₂ (Moore, 3000) | Article |
|---|---|---|---|---|---|
| 0.1 | 1015 / 509 / 277 (light gone by 100) | 0 | 0.109 | 5.97, 0.59 | all cells shrink and disappear; total length → 0 by ≈ 1000 MCS. Table III: 6.02, 0.79 |
| 0.2 | 1024 / 675 / 512 (all 512 dark) | 0 | 0.080 | 5.99, 0.55 | light cells disappear, dark cells conserved. 6.02, 0.72 |
| 0.5 | 1024 / 1024 / 1024 | 0.126 | 0.000 | 6.02, 0.39 | "a few light cells disappear, but most survive". 6.02, 0.57 |
| 1 | 1024 | 0.148 | 0.000 | 6.03, 0.37 | 6.02, 0.50 |
| 2 | 1024 | 0.160 | 0.000 | 6.02, 0.35 | 6.03, 0.55 |
| 5 | 1024 | 0.174 | 0.006 | 6.04, 0.39 | 6.04, 0.57 |
| 10 | 1024 | 0.208 | 0.005 | 6.05, 0.44 | sorting ≈ 10× slower than λ = 0.5, monolayer ≈ 50× slower. 6.06, 0.57 |

**Reproduced.** Cell loss follows the article: everything at λ = 0.1 (here more slowly,
and 9 cells were already lost during equilibration), exactly the light cells at
λ = 0.2, and nothing from λ = 0.5 up. Higher λ slows sorting: λ = 10 reaches the
heterotypic fraction that λ = 0.5 reaches at ≈ 400 MCS only at 3000 MCS (≈ 7×). The
monolayer is complete at λ = 0.5–2 but not at λ = 5 and 10, even by 3000 MCS. The
moments depend only weakly on λ for λ ≥ 0.5, and ⟨n⟩ rises slightly with λ, as in
Table III. μ₂ is lower than the article's, as everywhere at T = 5.

## 5. Position reversal (Sec. III D, Figs. 20–21)

Project `glazier-graner-1993-position-reversal`: J(l,M) = 30, so γ(l,M) = 23 > γ(d,M) = 15
and the cohesive dark cells should end up outside.

![Position reversal snapshots](figures/position-reversal_snapshots.svg)

| t (MCS) | dd | ll | dl | Article (Fig. 21a) |
|---|---|---|---|---|
| 1 | 0.280 | 0.226 | 0.437 | ≈ 0.27, 0.23, 0.44 |
| 10 000 | 0.443 | 0.424 | 0.075 | ≈ 0.45, 0.43, 0.06 |

**Reproduced.** The light–medium fraction drops below 0.005 by 5 MCS and below 0.001 by
35 MCS: a dark monolayer "complete by 40 MCS" in the article. Light cells then coalesce
into a few large clusters inside a dark shell (three at 10⁴ MCS; two in Fig. 20d).
Final moments: ⟨n⟩ = 6.03, μ₂ = 0.53, μ₃ = 0.16, μ₄ = 1.20 (Moore); article
6.08 ± 0.03, 0.71 ± 0.06, 0.24 ± 0.14, 2.40 ± 0.65.

## 6. Partial sorting (Sec. III E, Figs. 22–24)

Project `glazier-graner-1993-partial-sorting`: J(l,l) and J(l,d) exchanged (11 and 14),
γ(l,d) = 7.5, T = 5.

![Partial sorting snapshots](figures/partial-sorting_snapshots.svg)
![Partial sorting internal fractions](figures/partial-sorting_boundaries_internal.svg)

| t (MCS) | dd | ll | dl | dM | lM | Article (Fig. 23) |
|---|---|---|---|---|---|---|
| 1 | 0.285 | 0.262 | 0.395 | 0.030 | 0.029 | dd ≈ 0.28, ll ≈ 0.26, dl ≈ 0.40, dM ≈ 0.028, lM ≈ 0.035 |
| 2000 | 0.413 | 0.377 | 0.150 | 0.026 | 0.034 | dd ≈ 0.42, ll ≈ 0.38, dl ≈ 0.14, dM ≈ 0.018, lM ≈ 0.046 |

**Reproduced.** No monolayer forms: 43 dark cells still touch the medium at 2000 MCS.
Small round dark clusters remain embedded in the light cells (24 dark clusters at
2000 MCS) and the main clusters contain heterotypic inclusions, as in Fig. 22(d). The
internal fractions are logarithmic over the whole run (R² = 0.991–0.996 over 1–2000 MCS;
the article reports 0.94). Our edge fractions change less than the article's: light
cells reach the surface more slowly.

## 7. Dispersal (Sec. III F, Figs. 25–27)

### 7.1 Light-cell dispersal (Fig. 25)

Project `glazier-graner-1993-light-dispersal`: J(l,M) = 2, so γ(l,M) = −5 < 0.

![Light dispersal snapshots (unannealed, as in Fig. 25)](figures/light-dispersal_snapshots_raw.svg)

At 480 MCS, 100 light cells have detached from the aggregate and float in the medium
as single cells, and the lM fraction has grown from 0.10 to 0.29. Dark cells stay
compact (9 dark clusters, none isolated), forming a ring around the remaining light
core. **Reproduced qualitatively:** the mechanism and the contrast between the two cell
types are those of Fig. 25, where light cells in contact with the medium disperse and
dark cells "remain compact and round". Dispersal is less complete than in the figure,
which shows most light cells dispersed by 480 MCS.

### 7.2 Light–dark dispersal and extreme partial sorting (Figs. 26–27)

Projects `glazier-graner-1993-light-dark-dispersal` (J(l,d) = 35, γ(l,d) = 27) and
`glazier-graner-1993-extreme-partial-sorting` (J(l,d) = 29, γ(l,d) = 21), T = 5.

![Light–dark dispersal snapshots](figures/light-dark-dispersal_snapshots.svg)
![Extreme partial sorting snapshots](figures/extreme-partial-sorting_snapshots.svg)

| At 2000 MCS | J(l,d) = 35 | J(l,d) = 29 | Article |
|---|---|---|---|
| Aggregate pieces | 21 | 1 | Fig. 26: clusters separate; Fig. 27: clusters do not separate |
| Isolated cells (dark / light) | 4 / 4 | 0 / 0 | Fig. 26: "a few isolated dark cells" |
| Medium regions | 6 (64 at t = 0) | 1 | Fig. 26 shows medium-filled gaps between light and dark cells |
| Dark / light clusters | 24 / 16 | 24 / 16 | compact, round clusters in both |

**Both reproduced.** With J(l,d) = 35 > J(d,M) + J(l,M) = 32, medium between a light and
a dark cell costs less than their contact, so medium invades light–dark interfaces from
the first MCS and the clusters drift apart. Five cells were lost in this run. With
J(l,d) = 29 the aggregate stays in one piece, with round clusters, as in Fig. 27.

## 8. Not expressible: engulfment and vacancy nucleation

* **Engulfment (Figs. 18–19)** needs the upper half of the equilibrated aggregate typed
  light and the lower half dark. TissueSim types cells only at random.
* **Vacancy nucleation (Fig. 28)** needs different target areas for light (20) and dark
  (40) cells. TissueSim has one `target_cell_area`.

Both need small, self-contained engine features; see
[experiments.md](experiments.md#what-the-model-cannot-express-yet).

## 9. Reproduce

```bash
cargo build --release
docs/case-studies/glazier-graner-1993/run_all.sh results/gg93 4
```

The final-state digest of each run is in its `metadata.json` (`final_state_hash`);
the curated copies are in [`data/`](data). A rerun of the light-dispersal project gave
the same digest, `5f2263f83ef2d37c`.
