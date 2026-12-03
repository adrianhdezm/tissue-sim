# Case study: reproducing Graner & Glazier (1992)

F. Graner and J. A. Glazier, *Simulation of Biological Cell Sorting Using a
Two-Dimensional Extended Potts Model*, Phys. Rev. Lett. **69**, 2013–2016 (1992),
doi:[10.1103/PhysRevLett.69.2013](https://doi.org/10.1103/PhysRevLett.69.2013).

Everything below was computed by TissueSim 0.1.0 (`tissue-sim sweep`, release build,
Apple M3 Pro, macOS). Figures and tables are generated from simulation output; nothing
was drawn or edited by hand. Values attributed to the paper were **read off its
published figures by eye** and are uncertain by roughly ±0.02 (Fig. 2a) and ±0.005
(Fig. 2b).

## 1. What was run

| Item | Value | Provenance |
|---|---|---|
| Lattice | 300 × 300, periodic | implementation assumption |
| Cells | 1024 (32 bands × 32 rectangles), target area A = 40 | A: paper. Count: estimated from the paper (§4.1) |
| Dark fraction | exactly 512 dark / 512 light | implementation assumption |
| Neighbourhood | Moore (8 neighbours), unit bond weights | paper ("next-nearest-neighbor"); weights assumed |
| J(d,d), J(d,l), J(l,l), J(d,M) = J(l,M) | 2, 11, 14, 16 | paper |
| T, λ | 10, 1 | paper |
| MCS | 16 × sites = 1 440 000 copy attempts | paper |
| T = 0 rule | P = 1, ½, 0 for ΔH < 0, = 0, > 0 | paper |
| Equilibration | 400 MCS, all cells dark, then random typing | 400 MCS: paper. Type during equilibration: assumption (§4.2) |
| Annealing | 2 MCS at T = 0 on a copy before every measurement/snapshot | paper (interpreted as snapshot-only) |
| Duration | 10 000 MCS | paper |
| Boundary lengths | Cauchy–Crofton 8-pair estimator (see `docs/numerical-methods.md`) | assumption |
| Seeds | 42, 43, 44, 45, 46 | — |

Commands:

```bash
tissue-sim sweep projects/graner-glazier-1992.yaml --seeds 42,43,44,45,46 --output results/sweep-gg1992
tissue-sim sweep projects/graner-glazier-1992-400-cells.yaml --seeds 42,43,44,45,46 --output results/sweep-gg1992-small
tissue-sim sweep projects/graner-glazier-1992.yaml --seeds 42,43,44 --dark-fraction 0.6 --output results/sensitivity-dark0.6
tissue-sim sweep projects/graner-glazier-1992.yaml --seeds 42,43,44 --dark-fraction 0.4 --output results/sensitivity-dark0.4
```

The figures in this directory are named after the article's figures. A run writes the
same plots as `figures/snapshots.svg` (Figure 1), `figures/boundaries_internal.svg`
(Fig. 2a) and `figures/boundaries_edge.svg` (Fig. 2b), and a sweep writes
`boundaries_internal_seeds.svg` and `boundaries_edge_seeds.svg`.

Each run of 10 000 MCS took about 6 minutes, with five runs in parallel (42.8 M attempts/s
per run with five concurrent runs; 61 M/s for a single run, see `docs/performance.md`).
The curated outputs are in [`figures/`](figures) and [`data/`](data).

## 2. Figure 1: pattern evolution

![Figure 1, seed 42](figures/figure1_seed42.svg)

Panels (a)–(f) at 0, 1, 100, 1000, 4000 and 10 000 MCS for seed 42. Each panel was
annealed for 2 MCS at T = 0, as in the paper. The qualitative sequence matches the
published figure:

| Published observation | Simulation (5 seeds) | Agreement |
|---|---|---|
| Rapid formation of small same-type clusters in the first MCS | d–l fraction falls from 0.461 (t = 0) to 0.405 by t = 4 MCS. Clusters are visible at 1 MCS | yes |
| Clusters merge into larger ones over time | panels (c)–(d); d–l falls approximately logarithmically | yes |
| Light cells replace dark cells at the medium; a light monolayer surrounds the aggregate after ≈300 MCS | d–M fraction 0.025 → 0.002 ± 0.001 at 316 MCS → 0.000 from 1000 MCS in all seeds | yes |
| A single large dark cluster surrounded by light cells | yes in every seed by 4000–10 000 MCS | yes |
| The dark cluster rounds slowly; light cells can remain trapped ("partial sorting") | seed 42 still has a C-shaped dark cluster enclosing light cells at 10⁴ MCS; other seeds are rounder | yes (seed-dependent) |

The equilibrated aggregate (panel a) is round, with circularity 4πA/P² = 0.965. Two
annealing MCS bring the mean number of neighbours of interior cells to ⟨n⟩ = 6.06,
which agrees with the paper's statement that annealing brings ⟨n⟩ "very close to 6".

## 3. Figure 2: boundary-length fractions

![Fig. 2(a), 5 seeds](figures/figure2a_seeds42-46.svg)
![Fig. 2(b), seed 42](figures/figure2b_seed42.svg)

### 3.1 Logarithmic fits, Fig. 2(a)

The model is fraction = a + b·log₁₀(t/MCS), fitted by least squares to the annealed
samples with 5 ≤ t ≤ 4000 MCS (59 samples per series, 20 per decade). Values are mean ±
sample standard deviation over seeds 42–46:

| Series | Intercept a | Slope b (per decade) | R² (min–max) |
|---|---|---|---|
| dark–light (heterotypic) | 0.489 ± 0.015 | −0.117 ± 0.005 | 0.989 (0.984–0.993) |
| dark–dark | 0.258 ± 0.008 | +0.061 ± 0.003 | 0.987 (0.982–0.991) |
| light–light | 0.194 ± 0.007 | +0.056 ± 0.003 | 0.991 (0.986–0.994) |

**R² > 0.97 in every series of every seed** (minimum 0.982), consistent with the
paper's report of R² > 0.97 over the same interval. Per-seed values are in
[`data/summary_1024cells_seeds42-46.csv`](data/summary_1024cells_seeds42-46.csv).

### 3.2 Comparison with the published curves

| Quantity (annealed) | TissueSim, mean ± sd (5 seeds) | Paper (read off Fig. 2) | Verdict |
|---|---|---|---|
| d–l at 1 MCS | 0.442 ± 0.012 | ≈ 0.43–0.45 | agrees |
| d–d at 1 MCS | 0.282 ± 0.007 | ≈ 0.33–0.35 | **lower** |
| l–l at 1 MCS | 0.218 ± 0.006 | ≈ 0.20 | agrees |
| d–l / d–d crossing | ≈ 15–20 MCS | ≈ 15–25 MCS | agrees |
| d–l slope over 5–4000 MCS | −0.117 / decade | ≈ −0.13 / decade | similar |
| d–d at 10⁴ MCS | 0.471 ± 0.004 | ≈ 0.57 | **lower** |
| l–l at 10⁴ MCS | 0.394 ± 0.004 | ≈ 0.37 | agrees (slightly higher) |
| d–l at 10⁴ MCS | 0.076 ± 0.007 | ≈ 0.03 | **higher** |
| d–M at 1 MCS | 0.025 ± 0.002 | ≈ 0.025 | agrees |
| l–M at 1 MCS | 0.033 ± 0.002 | ≈ 0.03 | agrees |
| d–M reaches ≈ 0 | by ≈ 300 MCS (0.002 at 316 MCS) | ≈ 300 MCS | agrees |
| l–M at 10⁴ MCS | 0.059 ± 0.000 | ≈ 0.06–0.065 | agrees |

## 4. Discrepancies and investigation

### 4.1 System size (resolved in favour of the paper)

The paper does not give the cell count or lattice size. The project specification
proposed 400 cells on 200 × 200. Two independent estimates from the paper point to about
10³ cells instead. First, about 35 cells span the diameter of the aggregate in Fig. 1.
Second, the edge fraction (d–M + l–M) at t = 1 is ≈ 0.055 in Fig. 2(b). For a round
aggregate of N cells this fraction is roughly 2√(πNA) / (N·2√A), which equals 0.055
near N ≈ 1000.

The measured edge fractions support the estimate:

| t = 1 MCS (annealed) | 400 cells (200²) | 1024 cells (300²) | Paper |
|---|---|---|---|
| d–M | 0.041 ± 0.004 | 0.025 ± 0.002 | ≈ 0.025 |
| l–M | 0.050 ± 0.004 | 0.033 ± 0.002 | ≈ 0.03 |
| l–M at 10⁴ MCS | 0.093 | 0.059 | ≈ 0.06 |

The main project therefore uses 1024 cells. The 400-cell system is available as
[`projects/graner-glazier-1992-400-cells.yaml`](../../../projects/graner-glazier-1992-400-cells.yaml). Its sorting is qualitatively identical: R² 0.975–0.997,
with slopes −0.100, +0.056 and +0.044 per decade.

### 4.2 Cell type during equilibration (assumption, chosen on evidence)

The paper equilibrates a "homotypic aggregate" without naming its type. Equilibrating
with **dark** cells yields a round aggregate (circularity 0.965, ⟨n⟩ = 6.06, μ₂ = 0.91
after annealing), matching "the aggregate has become round". Equilibrating with
**light** cells leaves it squarish (circularity 0.82, μ₂ = 0.25), because the stiff
light–light boundaries (J = 14) keep cells rectangular. TissueSim uses dark. The choice
is configurable (`initialization.equilibration_cell_type`).

### 4.3 Dark–dark fraction lower and late heterotypic fraction higher (unresolved)

TissueSim's dark–dark fraction stays about 0.06–0.10 below the published curve, and at
10⁴ MCS the heterotypic fraction is about 0.076 against the published ≈ 0.03. Checks
made so far:

* **Boundary estimator: ruled out.** Recomputing the fractions from saved snapshots with
  the Crofton estimator, an unweighted Moore pair count and a pixel-edge count changes
  every fraction by ≤ 0.005 (e.g. d–d at 10⁴ MCS: 0.477 / 0.477 / 0.473).
* **Measurement code: verified.** An independent Python recomputation from the snapshot
  JSON reproduces the Rust values.
* **Composition: does not explain it.** No single dark fraction fits all curves.
  Seeds 42–44, annealed:

  | dark fraction | d–d at 1 MCS | l–l at 1 MCS | d–d at 10⁴ | l–l at 10⁴ | d–l at 10⁴ |
  |---|---|---|---|---|---|
  | 0.4 | 0.192 | 0.321 | 0.370 | 0.486 | 0.084 |
  | 0.5 (project; seeds 42–46) | 0.282 | 0.218 | 0.471 | 0.394 | 0.076 |
  | 0.6 | 0.391 | 0.142 | 0.560 | 0.288 | 0.093 |
  | paper | ≈ 0.34 | ≈ 0.20 | ≈ 0.57 | ≈ 0.37 | ≈ 0.03 |

  A dark fraction of 0.6 matches d–d at 10⁴ MCS but breaks l–l. The project keeps the
  neutral 0.5 rather than tuning the composition.
* **Partial sorting.** The late heterotypic fraction depends on whether light cells stay
  trapped inside the dark cluster. Seed 42 traps a large light region (d–l = 0.067 at
  10⁴ MCS), and all five seeds end between 0.067 and 0.083. The published run appears to
  have sorted more completely.

Plausible remaining causes, not yet tested: (i) how the published fractions were
normalised (for example, whether same-type boundaries inside one fragmented cell were
counted); (ii) the paper's annealing may have been applied cumulatively to the running
simulation rather than to copies; (iii) the paper does not specify its proposal
distribution, initial cell-size distribution or lattice size; (iv) a single published
realisation versus our 5-seed mean.

### 4.4 Interpretations recorded as assumptions

* **Snapshot-only annealing.** The paper says "displayed patterns and statistics are
  shown after two annealing steps". TissueSim anneals an isolated copy with its own
  random stream, so measuring never alters the primary run. Raw (unannealed) series are
  exported alongside (`measurements_raw.csv`, `figures/boundaries_*_raw.svg`).
* **Proposal distribution.** The target site is uniform over the lattice, and the source
  is drawn uniformly from its 8 neighbour directions.
* **Boundary condition.** Periodic. The aggregate stays at least 36 sites away from its
  periodic images, which exceeds the interaction range of 1 site.

## 5. Variability between runs

Fit coefficients vary by 2–6% (relative standard deviation) between seeds. R² varies by
less than 0.01. Late-time fractions vary by ≤ 0.007 in absolute terms. Snapshots at 10⁴
MCS differ visibly in the shape of the dark cluster, ranging from round to C-shaped. For
the full statistics, see [`data/summary_1024cells_seeds42-46.json`](data/summary_1024cells_seeds42-46.json).

## 6. Verdict

The published model is implemented as specified. Its numerical correctness is verified:
local ΔH matches full recomputation on random states, the energy bookkeeping is exact,
and native and WASM trajectories agree bit-for-bit. Every qualitative behaviour in the
paper is reproduced. The logarithmic internal sorting gives R² > 0.97 in all 15 fits. The
edge-boundary dynamics of Fig. 2(b) match quantitatively. Two quantitative discrepancies
remain open: the absolute dark–dark fraction and the late heterotypic fraction (§4.3).
They are reported here and were not tuned away.
