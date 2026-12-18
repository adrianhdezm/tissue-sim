# Case study: Niculescu, Textor & de Boer (2015), shape-driven cell migration

I. Niculescu, J. Textor & R. J. de Boer, *Crawling and Gliding: A Computational Model for
Shape-Driven Cell Migration*, PLoS Computational Biology **11**, e1004280 (2015),
doi:10.1371/journal.pcbi.1004280.

The paper adds one local rule to the Cellular Potts model, the *Act model*. Every site a
cell gains takes the activity Max_Act, which falls by one per MCS; a copy from a site
whose neighbourhood is more active than the target's is favoured by up to λ_Act. This
positive feedback turns membrane fluctuations into protrusions. Small Max_Act gives
amoeboid cells that extend and retract protrusions and turn often. Large Max_Act gives
broad, gliding keratocyte-like cells that migrate persistently. The paper maps the
(λ_Act, Max_Act) plane (Figs 3–5), adds a chemokine gradient (Figs 6–8), crowds
keratocyte-like cells on a dish (Fig. 9), and lets an amoeboid T cell scan skin tissue
(Figs 10–11).

The authors published their code with the paper (S1 Code: the Tissue Simulation Toolkit
with the Act model, and a JavaScript demo). The engine implements the model from the
paper's text; the code was read afterwards to settle details the text leaves open, and
confirmed the readings below. It holds the keratocyte demo only, not the set-ups of
Figs 9–11. Each value in the projects carries a provenance tag: **[P]** published,
**[I]** our reading of a detail the paper leaves open, **[C]** chosen here, **[S]** a
published value rescaled. The engine gained three blocks for this model
([mathematical model §19](../../mathematical-model.md#19-the-act-model-and-the-connectivity-constraint-niculescu-et-al-2015)):
`act` (the activity field, its decay and its energy term), `connectivity` (Merks's
local connectivity constraint) and a field's `initial_slope` (a prescribed linear
gradient).

## Projects and runs

| Project | What it is | Figures |
|---|---|---|
| [`niculescu-2015-single`](../../../projects/niculescu-2015/niculescu-2015-single.yaml) | one Act cell (A = 500, P = 340) on a wrapped 200 × 200 dish | 2–5, 12 |
| [`niculescu-2015-chemotaxis`](../../../projects/niculescu-2015/niculescu-2015-chemotaxis.yaml) | one cell on a 100 × 300 lattice (wrapped along x), linear chemokine C = y/3 | 6–8 |
| [`niculescu-2015-collective`](../../../projects/niculescu-2015/niculescu-2015-collective.yaml) | Act cells (A = 200, P = 180) covering part of a wrapped 500 × 500 dish | 9 |
| [`niculescu-2015-tissue`](../../../projects/niculescu-2015/niculescu-2015-tissue.yaml) | one Act T cell (A = 100, λ_Act = 2000) among nearly rigid skin cells | 10, 11 |

[`run.py`](run.py) writes every variant from these projects and runs it (about 6 h on
four cores); [`analyze.py`](analyze.py) makes the figures, `data/` and
[figures/summary.md](figures/summary.md):

| Experiment | Runs | Figures |
|---|---|---|
| `sweep` | λ_Act ∈ {50, 100, 150, 200} × Max_Act ∈ {20, 40, 60, 80} and a plain CPM cell, 10 seeds, 30 000 MCS | 4A, 5 |
| `fig3`, `morpho` | λ_Act 200 with Max_Act 20 and 80; a 3 × 3 morphospace, 3000–3500 MCS | 3, 4B |
| `chemotaxis` | plain, amoeboid and keratocyte-like cells × 11 values of λ_Chemotaxis, 30 seeds, 5000 MCS | 8 |
| `fig6`, `protrusions` | λ_Chemotaxis 150 from the low end of the gradient; amoeboid cells at λ_Chemotaxis 0, 75, 150, 25 seeds, imaged at 300 MCS | 6, 7 |
| `collective` | Max_Act ∈ {20, 80} × 3 adhesions × 11 coverages, 2 seeds (Max_Act 80) or 1, 20 000 MCS | 9 |
| `tissue`, `fig10` | Max_Act ∈ {20, 80} × 4 densities and 3 more rigidities, 6 seeds, 20 000 MCS; 20 T cells in skin, 2000 MCS | 10, 11 |
| `connectivity` | four connectivity rules in full skin with λ_Perimeter 2 and 0, 3 seeds, 20 000 MCS | 11 |
| `performance` | 1–100 cells with and without Act, 3 seeds, 3000 MCS, one core | 12 |

## Run it

```bash
# Every run, four at a time, into results/niculescu-2015/. Rerun to resume.
python3 docs/case-studies/niculescu-2015/run.py            # or: run.py sweep chemotaxis ...

# One run: centroid, axes and area of every cell every 20 MCS (tracks.csv), the first
# contact of each pair (scan.csv), images and activity maps at the times listed
cargo run --release -p tissue-sim-core --example niculescu_2015 -- \
  projects/niculescu-2015/niculescu-2015-single.yaml results/niculescu-2015/one 3000 \
  --seed 1 --images 1000,3000 --activity 3000

# Figures, data/ and figures/summary.md (numpy, scipy, matplotlib, Pillow, PyYAML)
python3 docs/case-studies/niculescu-2015/analyze.py docs/case-studies/niculescu-2015 results/niculescu-2015
```

The paper's values are in [`paper.py`](paper.py), read off its figures (about ±2 % of
each axis) and from its text; the observables are computed in [`metrics.py`](metrics.py).
The paper is not in the repository. [`compare.py`](compare.py) puts each figure of the
paper next to ours, given a copy of the PDF.

## Readings that matter

**The geometric mean includes the site itself [P].** The worked example of the paper's
Fig. 1 (GM(u) = ⁵√(15·17·15·18·20), GM(v) = ⁴√(17·16·19·11), ΔH = −(λ/Max)·1.46) fixes
it: the mean runs over the site and its Moore neighbours that belong to the same cell,
and a zero activity anywhere in that set makes the mean zero. A unit test reproduces
the example.

**Whose λ and Max [P].** The copying cell's λ_Act and Max_Act scale the term when it
is an Act cell; when only the target cell is one (a retraction into a passive
neighbour), the target's. The code subtracts (λ/Max)·GM of the expanding cell and adds
(λ/Max)·GM of the retracting cell, with the activity of non-Act sites at zero, which is
the same.

**The perimeter is the Moore bond count [P].** "Edges and corners of lattice sites": the
existing surface constraint with second-order neighbours, P = 340 for A = 500.

**Connectivity [P, C].** The paper applies Merks's constraint "to keep the Act cells
from breaking". The authors' code checks it for every cell, exempts sites between two
cells only (no medium among the eight neighbours), and lets a copy that breaks it pass
at a cost of 1000 (conn_diss) instead of refusing it. The engine's `connectivity` has
the exemption, and `connectivity_penalty` the cost. The collective runs use the code's
rule (every cell is an Act cell; at λ_Act = 200 the Act term, at most 200, cannot pay
the cost, so it acts as a refusal). In the tissue runs the rule decides how the T cell
moves (see Fig. 11), and the projects check the T cell only and refuse the copy.

**Chemotaxis only on extensions [I].** The paper gives the term
−λ_Chemotaxis (C(u) − C(v)) without saying when it applies. Applied to every copy, the
plain CPM cell's directed speed at λ_Chemotaxis = 150 was 0.13 sites/MCS, twice the
paper's 0.063; applied only when a cell extends into the medium (CompuCell3D's
`extension_only`, an option of the authors' code too), every curve of Fig. 8 falls on
the paper's.

**Where the chemotaxis cell starts [C].** In the middle of the 300-site lattice, and the
measurement stops when the centroid leaves 50 < y < 250. Starting near the low end with
a wall behind gave keratocyte-like cells a chemotactic index of 0.39 without any
gradient (they persist away from the wall); the symmetric window removes that bias.

**Persistence and motility [I].** The persistence time is the decay time of the
autocorrelation of the direction of migration (displacements over Δt = 20 MCS), as the
paper's reference [41]. The motility coefficient M comes from a Fürth fit (M and P free)
to the MSD at lags up to 10 % of the track (3000 MCS). Fits to half the track give
keratocyte-like cells twice the paper's M.

**The collective and tissue lattices.** Fig. 9 is on the paper's 500 × 500 lattice [P],
but runs 20 000 MCS (the paper: 500 000) with 2 seeds for Max_Act = 80 and 1 for
Max_Act = 20 (the paper: 30) [S]; the order index is averaged over the last quarter. The paper gives no lattice for Figs 10–11.
On 150 × 150 the T cell meets every skin cell within 20 000 MCS (scanned fraction 0.99–1.00
against the paper's 0.4–0.7), so Fig. 11 uses 500 × 500 [I] and Fig. 10 200 × 200 [C].
Tissue cells are 12 × 12 blocks on a grid whose box count sets the coverage; at 100 %
the 41 × 41 skin cells slightly overfill the lattice (A = 152), leaving no medium [I].

## Single cells: Figs 3, 4 and 5

![Fig. 4A, 5](figures/fig4-5-sweep.png)

Ten runs of 30 000 MCS per point (the paper: 10). Every measure follows the paper over
the whole (λ_Act, Max_Act) plane:

| λ_Act, Max_Act | orientation (°) | turning (°) | length | speed | log10(P+1) | log10(M+1) |
|---|---|---|---|---|---|---|
| 50, 20 | 40.1 (40.4) | 81.4 (80.8) | 30.1 (30.2) | 0.021 (0.021) | 1.01 (1.06) | 0.00 (0.00) |
| 100, 40 | 38.6 (39.0) | 20.1 (20.8) | 38.0 (37.6) | 0.115 (0.113) | 2.29 (2.42) | 0.50 (0.45) |
| 150, 60 | 59.5 (59.1) | 17.8 (17.8) | 44.7 (44.4) | 0.123 (0.124) | 3.16 (3.24) | 1.14 (1.10) |
| 200, 20 (amoeboid) | 24.0 (24.6) | 28.5 (28.7) | 39.5 (39.7) | 0.137 (0.133) | 1.91 (1.84) | 0.29 (0.26) |
| 200, 80 (keratocyte-like) | 68.7 (68.3) | 17.0 (17.1) | 51.0 (50.9) | 0.122 (0.121) | 4.22 (4.29) | 1.98 (2.06) |

The paper's values are in brackets; all 17 points are in
[figures/summary.md](figures/summary.md). Orientation, turning angle, length and speed
agree within 1–3 % at every point, including the non-monotonic speed (fastest at
Max_Act = 40) and the switch of the orientation angle from about 25° (cells move along
their long axis) to about 68° (broad cells glide sideways). log10(M+1) is within 0.1,
log10(P+1) within 0.15 at most points and 0.3 below the paper at λ_Act = 50,
Max_Act = 80 and λ_Act = 200, Max_Act = 40.

![Fig. 3](figures/fig3-cells.png)
![Fig. 4B](figures/fig4b-morphospace.png)

The shapes reproduce Figs 3 and 4B: amoeboid cells with one or two active protrusions
and a thin active rim, keratocyte-like cells with a wide active crescent at the front.

## Chemotaxis: Figs 6, 7 and 8

![Fig. 8](figures/fig8-chemotaxis.png)

30 runs per point (the paper: 300):

| λ_Chemotaxis | plain CPM: directed speed, CI | amoeboid: speed, directed, CI | keratocyte-like: speed, directed, CI |
|---|---|---|---|
| 25 | 0.007 (0.008), 0.43 (0.35) | 0.148 (0.144), 0.083 (0.085), 0.56 (0.51) | 0.127 (0.125), 0.090 (0.092), 0.71 (0.73) |
| 50 | 0.016 (0.015), 0.72 (0.62) | 0.153 (0.156), 0.115 (0.119), 0.75 (0.69) | 0.133 (0.130), 0.108 (0.113), 0.81 (0.86) |
| 100 | 0.037 (0.037), 0.92 (0.91) | 0.198 (0.192), 0.174 (0.174), 0.88 (0.87) | 0.141 (0.138), 0.128 (0.130), 0.91 (0.94) |
| 150 | 0.065 (0.063), 0.96 (0.95) | 0.219 (0.224), 0.207 (0.210), 0.94 (0.93) | 0.152 (0.147), 0.144 (0.140), 0.94 (0.96) |

As in the paper, Act cells respond to much weaker gradients than a plain CPM cell; the
amoeboid cell speeds up in the gradient, from 0.14 to 0.22 sites/MCS, while the
keratocyte-like cell keeps its speed and only turns, so that it saturates first (the
yellow box of Fig. 8D). At λ_Chemotaxis below 25 the chemotactic indices are 0.05–0.1
above the paper's. Without a gradient the indices are 0.11 (amoeboid, SD 0.24 over 30
runs) and −0.09 (keratocyte-like, SD 0.61), 2.5 and 0.8 standard errors from zero;
single cells on the open dish show no drift (net displacements of 10 runs of 30 000 MCS
centre on zero in x and y).

![Fig. 6](figures/fig6-chemotaxis-cells.png)
![Fig. 7](figures/fig7-protrusions.png)

Fig. 6: from the low end of the gradient, the amoeboid cell wanders up it with one
protrusion at a time; the keratocyte-like cell glides straight up with a wide active
front, as in the paper. Fig. 7: the protrusions (patches of ≥ 10 active sites) of
amoeboid cells point up the gradient more as λ_Chemotaxis grows; median angles 96°, 30°
and 28° at λ_Chemotaxis 0, 75 and 150 (paper 90°, 46°, 35°), 1.3–1.4 protrusions per
cell (paper 1.6). The cells are imaged at 300 MCS, before the fastest reach the end of
the gradient; at 1000 MCS many were flattened against the end wall, with protrusions
along it (median 97° at λ_Chemotaxis 150).

## Collective migration: Fig. 9

![Fig. 9](figures/fig9-collective.png)
![Fig. 9C](figures/fig9c-snapshots.png)

Order index (1: all cells move the same way) on the paper's 500 × 500 lattice:

| Max_Act 80 | 0.05 | 0.1 | 0.2 | 0.3 | 0.5 | 0.7 | 1.0 |
|---|---|---|---|---|---|---|---|
| neutral adhesion | 0.19 (0.14) | 0.36 (0.41) | 0.75 (0.61) | 0.85 (0.64) | 0.81 (0.68) | 0.89 (0.68) | 0.85 (0.71) |
| medium adhesion | 0.34 (0.54) | 0.56 (0.49) | 0.47 (0.43) | 0.49 (0.54) | 0.39 (0.61) | 0.68 (0.64) | 0.68 (0.70) |
| high adhesion | 0.04 (0.10) | 0.03 (0.14) | 0.03 (0.26) | 0.05 (0.38) | 0.62 (0.55) | 0.79 (0.56) | 0.88 (0.68) |

What reproduces:

* Amoeboid cells (Max_Act = 20) never migrate collectively: order index 0.03–0.12 at
  every coverage and adhesion (the paper: at most 0.12).
* Keratocyte-like cells with neutral adhesion show the paper's steep transition, from
  0.19 at 5 % coverage to 0.75 at 20 % (the paper: 0.14 to 0.61), and stay ordered up
  to a full lattice.
* With high adhesion, keratocyte-like cells form clusters that rotate (the vortices of
  the paper's S9 Video, middle snapshot) and order only at high coverage.

What differs: the ordered plateau is higher (0.8–0.9 against 0.65–0.71); with high
adhesion order sets in abruptly at 50 % coverage instead of growing steadily from 10 %;
the medium-adhesion curve scatters by ±0.2 between neighbouring coverages. The runs are
25 times shorter than the paper's and use 2 seeds instead of 30, so vortices that
form late or break up slowly are sampled poorly.

## T cells in skin: Figs 10 and 11

![Fig. 10](figures/fig10-skin.png)

Twenty amoeboid T cells (λ_Act = 2000, Max_Act = 20) among skin cells that fill a
200 × 200 lattice, after 2000 MCS. The T cells squeeze between the skin cells with one
active front each, as in the paper's Fig. 10. They look smaller than the paper's,
whose image is probably zoomed.

![Fig. 11](figures/fig11-tissue.png)
![Fig. 11D](figures/fig11d-tissue-snapshots.png)

One T cell in tissue of different density (left) and, at 100 %, of different skin
λ_Perimeter (right); six runs of 20 000 MCS per point (the paper: 20):

| Max_Act | tissue | speed | log10 persistence | scanned |
|---|---|---|---|---|
| 20 | 25 % | 0.314 (0.314) | 1.64 (1.67) | 0.34 (0.66) |
| 20 | 75 % | 0.308 (0.293) | 1.53 (1.49) | 0.26 (0.54) |
| 20 | 100 % | 0.315 (0.206) | 1.56 (1.47) | 0.30 (0.49) |
| 20 | 100 %, skin λ_P 0 → 10 | 0.340 → 0.278 (0.230 → 0.153) | 1.54 (1.45–1.49) | 0.30 → 0.25 (0.50 → 0.41) |
| 80 | 25 % | 0.226 (0.204) | 2.12 (2.29) | 0.38 (0.63) |
| 80 | 75 % | 0.216 (0.193) | 1.79 (1.77) | 0.16 (0.25) |
| 80 | 100 % | 0.201 (0.141) | 1.73 (1.65) | 0.20 (0.33) |

What reproduces:

* The persistence times, within 0.1 on the log scale at most points: dense tissue
  shortens the keratocyte-like cell's persistence (from 10^2.12 to 10^1.73 MCS; the
  paper 10^2.29 to 10^1.65) and leaves the amoeboid cell's nearly unchanged.
* The speeds at 25–75 % density, within 2–12 %; the amoeboid cell is faster than the
  keratocyte-like cell everywhere.
* Stiffer skin slows the amoeboid cell steadily (0.340 to 0.278 from λ_P 0 to 10) and
  lowers its scanning (0.30 to 0.25).
* Scanning falls with density for both cells, the amoeboid cell scans more than the
  keratocyte-like cell from 50 % on, and the keratocyte-like cell scans more at 100 %
  than at 75 % (0.20 against 0.16; the paper 0.33 against 0.25), where the dense tissue
  makes it amoeboid (Fig. 11D).

What differs:

* **Full skin does not slow the T cell.** The paper's speeds drop by 30 % from 75 % to
  100 % coverage (0.293 to 0.206); ours stay at 0.31 (amoeboid) and drop by 7 %
  (keratocyte-like). The stiffness effect is there but smaller and offset: 0.34 to 0.28
  against 0.23 to 0.15.
* **The scanned fractions are about half the paper's.** They depend on the lattice,
  which the paper does not give for Figs 10–11: on 150 × 150 the T cell meets every skin
  cell (0.99–1.00), on 500 × 500 a quarter to a third; the paper's values would need a
  lattice in between. The trends are compared, not the levels.

The connectivity rule is what sets how a T cell crosses full skin. Each rule, Max_Act
= 20, three runs of 20 000 MCS:

| skin λ_P | rule | speed | persistence (MCS) | net displacement | scanned |
|---|---|---|---|---|---|
| 2 | none | 0.385 | 19 | 271 | 0.30 |
| 2 | T cell only, refused (the projects) | 0.316 | 37 | 294 | 0.32 |
| 2 | every cell, refused | 0.303 | 36 | 145 | 0.22 |
| 2 | every cell, penalty 1000 (the authors' code) | 0.363 | 22 | 203 | 0.32 |
| 0 | none | 0.382 | 22 | 325 | 0.35 |
| 0 | T cell only, refused (the projects) | 0.342 | 34 | 187 | 0.30 |
| 0 | every cell, refused | 0.187 | 0 | 15 | 0.00 |
| 0 | every cell, penalty 1000 (the authors' code) | 0.329 | 14 | 400 | 0.19 |

Without the rule, or with the code's penalty (which the T cell's λ_Act = 2000 can pay),
the T cell breaks into pieces: its centroid jumps, which raises the speed and cuts the
persistence time to 14–22 MCS (the paper: 28–31). When every skin cell must stay whole
and soft skin (λ_P = 0) wraps the T cell, it is trapped: it meets 5–6 skin cells in
20 000 MCS. Checking only the T cell keeps it whole and mobile; it is the rule of the
projects. None of the rules gives the paper's drop in speed in full skin.

## Performance: Fig. 12

![Fig. 12](figures/fig12-performance.png)

The paper reports that the Act model costs about 10 % more time per MCS than the plain
CPM, independent of the number of cells. Here, one core, 200 × 200, 1–100 cells of
area 500 at 3000 MCS, the runs with the Act model take 0.74–1.23 times as long as
those without (mean 0.99 over the eight cell numbers). The timings on this shared machine scatter by ±20 %
between repeats, so the cost of the Act model is within that noise.

## Investigation of the open deviations

[`investigate.py`](investigate.py) reruns one amoeboid T cell (Max_Act = 20) at 75 % and
100 % coverage, three seeds of 6000 MCS, recording the centroid every MCS (`run`, about
10 min on four cores; `analyze` prints the table and draws the figure):

![Fig. 11B investigation](figures/investigate-fig11b.png)

| Run | Speed over 1 MCS | over 5 MCS | over 20 MCS (the page's measure) |
|---|---|---|---|
| paper, 75 % / 100 % | | | 0.293 / 0.206 |
| projects (500 × 500), 75 % / 100 % | 0.359 / 0.357 | 0.334 / 0.331 | 0.313 / 0.312 |
| 300 × 300, 75 % / 100 % (25 × 25 skin cells) | 0.335 / 0.368 | 0.311 / 0.342 | 0.292 / 0.320 |
| skin cells with the T cell's activity, 75 % / 100 % | 0.316 / 0.330 | 0.275 / 0.277 | 0.252 / 0.249 |

* **How speed is measured.** The paper defines the instantaneous speed over one MCS. Over
  1, 5 or 20 MCS our speeds differ in level (lattice noise adds to the shortest steps)
  but not between 75 % and 100 %, so the measure does not hide a slowdown.
* **Lattice size.** On 300 × 300, the T cell in full skin is as fast as on 500 × 500
  (0.320), so the lattice the paper does not give sets the scanned fractions but not the
  speed.
* **Skin with activity.** In the authors' S1 Code every copy, by any cell, gives the site
  Max_Act, and every cell that is not the medium gets the Act term; only one λ_Act and
  one Max_Act exist. If the tissue runs used it as is, the skin cells were Act cells too,
  against the text ("basic CPM cells (without the Act mechanism)"). Giving them the T
  cell's parameters slows the T cell by about 20 %, but at 75 % as much as at 100 %, and
  the skin cells then crawl, so it is not the paper's set-up.
* **Other details of S1 Code**, checked against the engine: ΔH is an integer and each
  term is truncated (at most one unit against T = 20); the proposal (a random site and a
  random one of its 8 neighbours), the area and perimeter updates, the Act geometric
  mean and the connectivity check with its exemption are the engine's. The perimeter
  constraint has one λ for all cells; if the tissue code shared it, raising the skin's
  λ_Perimeter would also tighten the T cell's. That could steepen the stiffness effect
  of Fig. 11F, but not the slowdown at λ_Perimeter = 2 of Fig. 11B, where the T cell's λ
  is 2 in both.

The slowdown in full skin remains open: under the paper's description and the published
code, a full lattice of skin does not hinder the T cell more than 75 % coverage does.

## Deviations that remain open

1. **Full skin does not slow the T cell** (Fig. 11B, F): 0.31 sites/MCS at 100 %
   coverage against the paper's 0.21, and a weaker effect of skin stiffness. The
   paper's tissue code is not published (S1 Code holds the keratocyte demo), and the
   result depends on the connectivity rule, which the paper describes only as keeping
   the Act cells from breaking. None of the four rules tried gives 0.21 while keeping
   the T cell whole and mobile, and neither does the speed measure, the lattice size or
   skin cells with activity (see the investigation above).
2. **Scanned fractions** (Fig. 11C, G) are about half the paper's on 500 × 500 and all
   but 1 on 150 × 150; the paper does not give the lattice.
3. **Collective order** (Fig. 9) reaches 0.8–0.9 instead of about 0.7, and with high
   adhesion it sets in at 50 % coverage instead of rising from 10 %. Our runs are 25
   times shorter, with 1–2 seeds.
4. **log10(P+1)** is 0.3 below the paper at λ_Act = 50, Max_Act = 80 and λ_Act = 200,
   Max_Act = 40, and the plain CPM cell gets 0.53 instead of 0: its persistence is
   below the 20-MCS sampling step, where the autocorrelation fit is not resolved.
5. The text gives orientation angles of about 35° (amoeboid) and 55° (keratocyte-like)
   for the cells of Fig. 3; the paper's own Fig. 4A gives 24.6° and 68.3° for the same
   parameters, and we get 24.0° and 68.7° (single Fig. 3 runs: 23.8° and 69.2°). We
   follow Fig. 4A.
6. Not analysed: the stop-and-go speed traces of Fig. 11H and the timing of the
   activity pattern in Fig. 2.
7. Chemotactic indices at weak gradients (λ_Chemotaxis < 25) are 0.05–0.1 above the
   paper's, within the spread of 30 runs.
