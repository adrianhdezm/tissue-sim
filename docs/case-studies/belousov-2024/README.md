# Case study: Belousov et al. (2024), Poissonian cellular Potts models

R. Belousov, S. Savino, P. Moghe, T. Hiiragi, L. Rondoni & A. Erzberger, *Poissonian
Cellular Potts Models Reveal Nonequilibrium Kinetics of Cell Sorting*, Physical Review
Letters **132**, 248401 (2024), doi:10.1103/PhysRevLett.132.248401, and its Supplemental
Material (SM).

The paper replaces the modified Metropolis algorithm of the cellular Potts model with a
Poissonian process. Every voxel attempts a change at an *action rate* α set by its type.
The outcome is drawn from a softmax over the neighbouring values, weighted by
exp(−ΔH/k_BT) and the ratio of action rates (eqs. 17–18). Time becomes physical, and
temperature can be the real 37 °C. Thermal and athermal fluctuations separate: an
*active exponent* φ̄ breaks detailed balance, and an *effective temperature* does not. The
paper first checks the framework on an Ising chain (Fig. 2). It then models the sorting
of epiblast (EPI) and primitive-endoderm (PrE) cells in an isolated mouse inner cell
mass (ICM), with tensions from micropipette aspiration, growth and division (Fig. 3).
Last, it shows that faster PrE kinetics promote sorting, and that complete sorting needs
growth, active fluctuations or an extreme effective temperature (Fig. 4).

The authors' code (dycpm, on git.embl.de) did not respond from this environment, so
every rule is read from the paper and SM. Each value in the projects carries a tag:
**[P]** published, **[D]** derived from published values, **[I]** our reading of a
detail the paper leaves open, **[C]** chosen here. The engine gained two blocks
([mathematical model §20](../../mathematical-model.md#20-poissonian-kinetics-and-proliferation-belousov-et-al-2024)):
`kinetics` (action rates, the softmax over neighbour values, the active exponent) and
`proliferation` (target volumes that grow, division at a volume drawn from an empirical
distribution). The sorting score and the gyration tensors of cells are library
functions (`kinetics::sorting_score`, `kinetics::cell_shapes`).

## Projects and runs

| Project | What it is |
|---|---|
| [`belousov-2024-grow`](../../../projects/belousov-2024/belousov-2024-grow.yaml) | one cell grows and divides into the initial 26-cell ICM, with averaged tensions and action rate (SM §3) |
| [`belousov-2024-icm`](../../../projects/belousov-2024/belousov-2024-icm.yaml) | the sorting run: 26 cells (60 % PrE) from a PIF file, 8–12.7 h |

The physics is the SM's: 1 µm voxels, J = 6Δx²γ/26 in units of k_BT at 310 K
(J_medium:EPI = 30 000, J_medium:PrE = 9 200, J_EPI:EPI = 18 500, J_EPI:PrE = 25 400,
J_PrE:PrE = 13 800), bonds over the 26-voxel Moore neighbourhood, new values from the 6
face neighbours, κ = 1154 k_BT/µm⁶ (λ = κ/2 in TissueSim's convention), a mean cell
volume of 1500 µm³, g = 3.36 µm³/min and α0, αEPI, αPrE = 0.95, 0.69, 2.12 /min. Cells may
not fragment: the local test of Durand & Guesnet with the paper's fix for holes (SM Fig.
S3), added to the engine as `connectivity_faces`.

[`run.py`](run.py) grows 50 initial aggregates and runs every set below, four at a time
(about 5 h on four cores); [`ising.py`](ising.py) runs Fig. 2 (2 min);
[`analyze.py`](analyze.py) makes the figures, `data/` and
[figures/summary.md](figures/summary.md):

| Set | Runs | Figures |
|---|---|---|
| `main` | the best match, 50 seeds, 760 min (Δt = 0.25 min) | 3(b–d) |
| `main-dt0.4` | the same at Δt = 0.4 min, 480 min, 20 seeds | check |
| `fig4a` | δα = (αPrE − αEPI)/α0 ∈ {−1.9, −1, −0.5, 0.5, 1, 1.9} at α0 = 1/min, and all rates 0.2/min, 16 seeds | 4(a) |
| `fig4b` | g ∈ {0, 0.4, 0.8, 1.2, 1.6} µm³/min, 16 seeds | 4(b) |
| `fig4c` | no growth; φ̄ ∈ {−2, −4, −6, −8}·10⁴ k_BT or k_BT_e ∈ {0.1, 1, 3, 5}·10⁴ k_BT, 16 seeds | 4(c) |
| `sweep` | 60 random (α0, αEPI, αPrE) in (0.10, 3.57)/min, 2 seeds; the least-squares fit to the experiment | S2(b), 3(c) |
| `plateau` | no growth, 200 min, one reading changed at a time, fates drawn afresh per seed, 24–48 seeds | the plateau |

## Run it

```bash
# Every run, four at a time, into results/belousov-2024/. Rerun to resume.
python3 docs/case-studies/belousov-2024/run.py            # or: run.py ic main fig4b ...
python3 docs/case-studies/belousov-2024/ising.py results/belousov-2024/ising

# One aggregate and one sorting run
cargo run --release -p tissue-sim-core --example belousov_2024 -- \
  grow projects/belousov-2024/belousov-2024-grow.yaml results/ic.pif --seed 1 --cells 26
cargo run --release -p tissue-sim-core --example belousov_2024 -- \
  sort projects/belousov-2024/belousov-2024-icm.yaml results/ic.pif results/one --seed 1 \
  --lattice 0,1920 [--set alpha.pre=1.5 --set volume_rate=0 --set temperature=1e4 ...]

# Figures, data/ and figures/summary.md (numpy, scipy, matplotlib)
python3 docs/case-studies/belousov-2024/analyze.py docs/case-studies/belousov-2024 results/belousov-2024
# The paper's figures next to ours, given the PDFs (pdftoppm, Pillow)
python3 docs/case-studies/belousov-2024/compare.py PRL.pdf SM.pdf docs/case-studies/belousov-2024/figures OUT
```

The paper's curves are in [`paper.py`](paper.py). The figures are vector graphics, so
these are the PDF's own path coordinates mapped to data units by the axis ticks (about
0.5 % of an axis), not hand-digitised points.

## Readings that matter

**Candidates are distinct values [I].** Eq. 17 sums over "target values σ⁽ʲ⁾ chosen from
the Von Neumann neighborhood", and SM eq. S4 over the M states different from the
current one, plus the current one with weight 1. We offer each distinct value once,
whatever its count among the 6 neighbours. Counting neighbour sites instead breaks
detailed balance by the ratio of counts. A unit test checks that heterogeneous action
rates leave the equilibrium unchanged.

**Exact continuous time [D].** One MCS is Δt and holds one uniformly drawn attempt per
site, thinned to α·Δt. Each site then attempts at exactly rate α, and Δt only sets how
often growth is applied. The paper's τ-leap (Δt = 0.1 min) approximates the same
process. Runs at Δt = 0.25 and 0.4 min give the same curves (within 0.006 in score and
0.003 in aspect ratio, 50 seeds each), and Fig. 4 uses 0.4 min, which is 40 % faster.

**Division volumes from the measured distribution [P].** SM §3 says each cell draws its
division volume from the empirical distribution of Fig. S2(a). That figure also marks a
"best match" at 3000 µm³. With a fixed 3000 µm³ the cells, grown from one cell, divide
almost together, and the PrE aspect ratio jumps at about 450 min. The ten measured
volumes (2405–4128 µm³, read off the CDF) spread the divisions, and Fig. 3(d) follows
the paper. Both halves take half the mother's target volume [I].

**Cell cycles continue at t = 0 [I].** The sorting run starts from a grown aggregate, but
the PIF file holds no division volumes. Drawn afresh from the whole distribution, a
volume often falls below the cell's current volume, and in seed 1 six cells divided in the
first two minutes. With `continue_cycles` (used here) each cell draws among the measured
volumes above its own volume (the largest if none is), as if its cycle went on. Without
growth, fresh draws change the frozen score by −0.012 ± 0.013 (48 paired runs).

**The initial aggregate [P, I, C].** It is grown from one cell with the averaged
tensions and action rate of SM §3, stopped at 26 cells (the median 25–26), and 60 % of
the cells, at random, become PrE. The SM writes γ_cell:cell = (γ_EPI:EPI + γ_PrE:PrE +
γ_EPI:PrE)/2. We read the "/2" as a typo for the mean (/3) [I]. The aggregate grows at 4×
the physiological rate to save time [C], and the sorting run starts every cell at its
actual volume.

**Score and shapes [I].** The score's "common geometric center" is the mean of the cell
centroids. The aspect ratio of Fig. 3(d) is √(λ_min/λ_max) of the gyration tensor. It
starts at the paper's 0.64 for both types, whereas √(λ_mid/λ_max) starts at 0.8.

**The connectivity rule [P].** TissueSim's strict 3D check (§19.3) wants every site of the
cell in the 3 × 3 × 3 box to stay face-connected. The paper's test (SM Fig. S3) asks this
only of the cell's 6 face neighbours of the site, and refuses the one configuration that
would open a tunnel. The engine gained it as `connectivity_faces`, and the projects use it.
Both keep cells in one piece, and the choice does not show in the results: without growth,
48 paired runs freeze at a score gain of 0.157 with the paper's test and 0.161 with the
strict check (difference −0.004 ± 0.002). A first comparison over 6 seeds had suggested a
large effect; it came from the spread of the initial aggregates (next point).

**Initial aggregates differ a lot [D].** With 26 cells and random fates, the score of an
initial aggregate has a standard deviation of 0.27 between aggregates. 50 aggregates
(one per seed of `main`) start at a mean of 0.009, but the 16 of Fig. 4 start at −0.06.
Fig. 4 therefore shows the score gained since t = 0, s(t) − s(0); the paper's curves start
at 0. Tests of single rules use `--refate 0.6`, which draws the fates afresh for every
seed, so that runs on the same aggregates are independent and paired.

**Active exponent and effective temperature [I].** The paper plots φ̄ in units of
10⁴ k_BT with negative values. We read it as an energy that lowers every non-trivial
change, φ = −φ̄/k_BT in eq. 19. The effective temperature T_e replaces T in the
Boltzmann factor. Growth is off in Fig. 4(c) [I], since its dashed baseline is the flat
0.25 of Fig. 4(b) at g = 0.

## Fig. 2: the Poissonian Ising chain

![Fig. 2](figures/fig2-ising.png)

[`ising.py`](ising.py) runs the paper's 10-spin chain with action rates 0.1 and 0.3 on
alternate sites. The exact continuous-time process (CT), the τ-leap (DT) and the Metropolis
algorithm (MA) all sample the canonical distribution: χ² p values 0.966, 0.845 and 0.870
(the paper's 0.966, 0.997 and 0.986; a p value is uniform under the null hypothesis, so
any value above 0.05 passes). After a jump of temperature, slow action rates relax ⟨H⟩
more slowly, and Metropolis sweeps relax at a rate set by no physical parameter (panel b).
The engine's own test (`kinetics::tests::action_rates_do_not_change_the_equilibrium`)
checks the same property on a cell: action rates (0.4, 2) and (2, 0.4) leave the
equilibrium of the (1, 1) case unchanged.

## Fig. 3: sorting of the ICM

![Fig. 3(c, d)](figures/fig3cd.png)

50 runs from 50 grown aggregates, with the paper's action rates (α0, αEPI, αPrE) =
(0.95, 0.69, 2.12)/min:

| t (min) | score, TissueSim | paper simulation (500 runs) | experiment |
|---|---|---|---|
| 10 | 0.112 ± 0.038 | 0.137 | 0.292 |
| 30 | 0.235 ± 0.038 | 0.316 | 0.319 |
| 60 | 0.422 ± 0.033 | 0.450 | 0.370 |
| 100 | 0.590 ± 0.026 | 0.591 | 0.560 |
| 200 | 0.800 ± 0.014 | 0.780 | 0.795 |
| 300 | 0.859 ± 0.013 | 0.853 | 0.878 |
| 480 | 0.926 ± 0.008 | 0.921 | 0.938 |

The RMS difference over 0–480 min is 0.024 from the paper's simulation and 0.044 from the
experiment. The first 30 min rise more slowly (0.235 against 0.316, about 2 standard
errors); from 60 min on the curves agree within one standard error. The aspect ratios of
Fig. 3(d) follow the paper's simulation without any fitting: EPI cells stay at 0.61–0.67,
and PrE cells flatten from 0.645 to 0.46 at 400 min, then recover to 0.52 at 750 min
(paper 0.485 and 0.555), as they spread over the surface:

| t (min) | EPI, TissueSim | paper | PrE, TissueSim | paper |
|---|---|---|---|---|
| 0 | 0.633 | 0.643 | 0.645 | 0.644 |
| 100 | 0.669 | 0.673 | 0.570 | 0.563 |
| 200 | 0.652 | 0.646 | 0.506 | 0.508 |
| 400 | 0.608 | 0.612 | 0.462 | 0.485 |
| 750 | 0.633 | 0.637 | 0.524 | 0.555 |

![Fig. 3(b)](figures/fig3b-aggregate.png)

After 8 h the EPI cells form the inner core and the PrE cells a closed outer shell, as in
the paper's Fig. 3(b). The aggregate has flat facets: with k_BT 10⁴ times smaller than the
tensions, the lattice's anisotropy of the 26-neighbour surface energy is not smoothed out
by fluctuations.

The time step does not matter, as it should for an exact continuous-time process: 20
paired runs at Δt = 0.4 min differ from Δt = 0.25 min by at most 0.007 in score (within
one standard error at every time), so the parameter series use 0.4 min.

## Fig. 4: kinetics and nonequilibrium

![Fig. 4](figures/fig4.png)

16 seeds per curve, all on the aggregates 1–16, so the curves are paired. These aggregates
start at a mean score of −0.06 ± 0.06 (the paper's curves start at 0).

**(a) Heterogeneous action rates.** As in the paper, faster PrE kinetics promote sorting:
s(480) rises from 0.830 at δα = −1.9 (paper 0.855) to 0.92 at δα = +0.5 and +1 (paper
0.91 at +1), and falls slightly to 0.906 at +1.9. Homogeneous rates of 0.2/min sort at
about the paper's pace (black, dotted), and cross the δα = −0.5 curve as in the paper. Our
δα = −1.9 curve converges more slowly than the paper's.

**(b) Growth.** Growth drives sorting, as in the paper, but our aggregates need about twice
the growth rate for the same score: s(480) = 0.052, 0.363, 0.652, 0.757, 0.832 at g = 0,
0.4, 0.8, 1.2, 1.6 µm³/min, against the paper's 0.238, 0.679, 0.825, 0.884, 0.924; our
0.8 is near the paper's 0.4, our 1.6 near its 0.8, and the physiological 3.36 of Fig. 3
(0.926) near its 1.6. The difference starts in the first 25 min. The paper's curves all
jump to 0.25 there, whatever g, ours to about 0.10 above their start.

**(c) Active fluctuations and effective temperature.** Without growth, an active exponent
or a high effective temperature completes sorting, as in the paper. The active curves
match: s(480) = 0.542, 0.813, 0.894, 0.910 at φ̄ = −2, −4, −6, −8 ·10⁴ k_BT (paper
0.599, 0.809, 0.896, 0.938), and so do the high temperatures: 0.568, 0.941, 0.995 at
k_BT_e = 1, 3, 5 ·10⁴ k_BT (paper 0.595, 0.879, 0.980). At k_BT_e = 10³ k_BT the
aggregate freezes, like the dashed g = 0 baseline, at 0.071 (paper 0.307).

## Fig. S2(b): fitting the action rates

![Fig. S2](figures/figS2b-sweep.png)

60 random combinations of (α0, αEPI, αPrE) in (0.10, 3.57)/min, two runs each on the same
two aggregates. The action rates shape the middle of the curve: a slow PrE rate (0.14/min)
gives s(100) = 0.45, fast rates 0.59–0.60. But every combination ends between 0.905 and
0.957 at 480 min. In the paper's 244 curves the slowest end at 0.65–0.75. In our model,
growth and division set the pace of sorting, and the action rates only modulate it.
The best least-squares match to the experiment, (3.18, 1.52, 2.59)/min (RMS 0.075), is
therefore not meaningful. With two runs the aggregates' starting scores dominate the fit,
and the paper's rates rank in the middle (RMS 0.088, median 0.087). The 50 runs of
Fig. 3 with the paper's rates give an RMS of 0.044 from the experiment.

## The frozen plateau without growth

![Plateau](figures/plateau-g0.png)

Every deviation above is the same one: where little drives the system (no or slow growth,
k_BT_e ≤ 10³ k_BT), our aggregates stop sorting earlier than the paper's. With k_BT = 1
against tensions of 10⁴ k_BT, an aggregate without growth only goes downhill, and freezes
in the first local minimum. Its score then depends on how far that is from the initial
aggregate. To measure that gain precisely, 48 runs per reading draw the fates afresh on
48 aggregates (`--refate 0.6`, start 0.00 ± 0.04), 200 min without growth:

| reading | runs | score gained at 200 min |
|---|---|---|
| as used (paper's connectivity test, cycles continued, λ = κ/2, aggregate grown at 4×) | 48 | 0.157 ± 0.011 |
| TissueSim's strict connectivity check | 48 | 0.161 ± 0.011 |
| division volumes drawn afresh at t = 0 | 48 | 0.145 ± 0.018 |
| λ = κ | 48 | 0.179 ± 0.011 |
| aggregate grown at 1× rate | 21 | 0.125 ± 0.013 |
| aggregate grown at 16× rate | 24 | 0.199 ± 0.017 |
| paper (Fig. 4b, g = 0) | – | 0.238 |

The gain does not depend on the starting score (slope 0.02). Only the preparation of the
initial aggregate moves it much: an aggregate grown faster is less relaxed, so it has
further to fall when the real tensions are switched on. The paper grows its aggregates
from one cell but does not say at what rate, for how long after the last division, or
how the fates are switched on; its code was out of reach. The other readings move the
plateau by at most 0.02. A difference in the τ-leap (the paper's updates in steps of 0.1
min may be applied together, which can carry a system out of a local minimum, where our
exact sequential process cannot) is another candidate that we could not test without the
code.

## Deviations that remain open

* **The plateau without growth** is 0.157 (paper 0.238), and with it the scores at slow
  growth, at k_BT_e = 10³ k_BT and the first 30 min of Fig. 3(c). The initial aggregate is
  the likely cause (above).
* **The action rates matter less** than in the paper: all 60 random rate combinations
  sort to 0.905–0.957 by 480 min (paper's slowest 0.65–0.75), so the sweep cannot
  recover the paper's best match.
* **δα = −1.9** in Fig. 4(a) converges more slowly than in the paper; the inset's trend
  matches.
* **Fig. 3(c) at 30 min** is 0.235 against 0.316 (about 2 standard errors).

## Files

| File | What |
|---|---|
| `figures/fig2-ising.png`, `fig3cd.png`, `fig3b-aggregate.png`, `fig4.png`, `figS2b-sweep.png`, `plateau-g0.png` | the figures (`analyze.py`) |
| `figures/summary.md` | every number quoted here |
| `data/fig3-main.csv`, `data/sweep.csv` | mean curves with standard errors, the sweep |
| `paper.py` | the paper's curves, from the PDF's vector paths |

