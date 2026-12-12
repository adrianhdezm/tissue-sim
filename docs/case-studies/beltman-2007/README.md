# Case study: Beltman et al. (2007), brief and long T cell–dendritic cell contacts

J. B. Beltman, A. F. M. Marée & R. J. de Boer, *Spatial modelling of brief and long
interactions between T cells and dendritic cells*, Immunology and Cell Biology **85**,
306–314 (2007), doi:10.1038/sj.icb.7100054.

T cells crawl through the T-cell area of a lymph node and scan dendritic cells (DCs)
for antigen. Two-photon imaging shows brief contacts first and long contacts later.
The paper models a 100 µm cube of that tissue with a 3D Cellular Potts model: 3530
T cells that move persistently, 150 DCs that probe with dendrites, and a static reticular
network (RN) of 3000 rods. It asks what makes the contacts of specific T cells with
antigen-bearing DCs (agDCs) long: a stop signal, stronger adhesion, or both. It also
shows how the length of the observation window biases the measured contact durations.

The authors' code was not published. Every rule here is read from the paper, and
the [plan](../../plans/t-cell-dc-interactions.md) lists them with a provenance tag:
**[P]** published, **[I]** our reading of a detail the paper leaves open, **[C]** chosen
here. The engine gained four blocks for this model
([mathematical model §17](../../mathematical-model.md#17-immune-cells-frozen-types-scattered-cells-persistence-and-dendrites-beltman-et-al-2007)):
`frozen` types, the `initialization.scatter` initial condition, `persistence` with stop
signals, and `dendrites`.

## Projects and runs

Every run: a wrapped 100³ lattice (1 site = 1 µm³, 1 MCS = 1 s), 3500 non-specific
T cells (nsT), 30 specific T cells (sT), 142 DCs and 8 agDCs on a 2×2×2 grid, and 3000
frozen rods (17.2 % of the volume; the paper: about 17 %). T = 500, λ = 500, targets 150
and 1400 µm³. Measurements start at 5000 MCS, time 00:00.

| Project | γ_sT,agDC | Stop signal | p_retr,sp | Length after 00:00 | Figures |
|---|---|---|---|---|---|
| [`no-antigen`](../../../projects/beltman-2007/beltman-2007-no-antigen.yaml) | −2 | no | 0.1 | 1 h | 1, 2a, 3 (black) |
| [`adhesion`](../../../projects/beltman-2007/beltman-2007-adhesion.yaml) | −800 | no | 0.1 | 1 h | 3 (red) |
| [`stop`](../../../projects/beltman-2007/beltman-2007-stop.yaml) | −2 | yes | 0.1 | 1 h | 3 (green) |
| [`stop-adhesion-600`](../../../projects/beltman-2007/beltman-2007-stop-adhesion-600.yaml) | −600 | yes | 0.1 | 10 h | 3 (blue), 4a, 4b |
| [`stop-adhesion-600-slow`](../../../projects/beltman-2007/beltman-2007-stop-adhesion-600-slow.yaml) | −600 | yes | 0.01 | 10 h | 4a, 4b |
| [`stop-adhesion-500`](../../../projects/beltman-2007/beltman-2007-stop-adhesion-500.yaml) | −500 | yes | 0.1 | 10 h | 4a, 4b |
| [`stop-adhesion-500-slow`](../../../projects/beltman-2007/beltman-2007-stop-adhesion-500-slow.yaml) | −500 | yes | 0.01 | 60 h (2.5 days) | 4a, 4b, 4c |

γ_sT,agDC = J_sT,agDC − 1000 sets the adhesion of the specific pair (J_sT,agDC = 998
is the default). p_retr,sp is the retraction probability of an agDC's dendrite that
touches a specific T cell (0.1 for every other dendrite). The paper ran separate 1-h
simulations; here the 1-h results of the γ = −600 and −500 settings are the first hour
of the 10-h runs, and the 10-h results of `stop-adhesion-500-slow` the first 10 h of
the 2.5-day run. Each setting is one run with seed 1.

## Run it

```bash
# Every run, four at a time, into results/beltman-2007/ (about 9 h on four cores).
# Rerun to resume: the runner checkpoints every hour of simulated time.
docs/case-studies/beltman-2007/run.sh

# One run: the runner records specific T-cell tracks every 10 MCS, specific T cell–agDC
# contact episodes every 20 MCS and the DCs' volume and surface every 600 MCS.
cargo run --release -p tissue-sim-core --example beltman_2007 -- \
  projects/beltman-2007/beltman-2007-stop.yaml results/beltman-2007/stop 8600
#   --track t --contacts t   all T cells and all DCs (the no-antigen run, Fig. 1)

# The figures, data/ and figures/summary.md of this page (numpy, matplotlib)
python3 docs/case-studies/beltman-2007/analyze.py docs/case-studies/beltman-2007 results/beltman-2007

# The paper's Fig. 4a, b curves, traced from its PDF (numpy, Pillow, pdftoppm)
python3 docs/case-studies/beltman-2007/digitize_fig4.py beltman_icb07.pdf
```

The projects also run with the CLI (`tissue-sim run`) and load in the web app
(100³ ≤ 128³), which records their observables (`propensity_mean`, `stopped_cells`,
`bundle_sites`, `growing_bundles`) but not tracks or contact episodes.

## Readings that matter

Two readings change the results; the plan (§2) lists the others.

**Persistence on retractions [I].** Eq. 2 adds ΔH = −μ cos α "for each copy" that
extends a T cell. Applied only to extensions, the T cells of the no-antigen setting
move at 3.5 µm/min with a mean turning angle of 33.5° (⟨cos⟩ 0.77) and a mean
displacement of 9 µm after 4 min. That is a third of the paper's 10.1 µm/min.
Applied also to the T cell that loses the site (+μ cos α: a cell retracts its rear
more easily than its front), they move at 9.1 µm/min with a turning angle of 26.8°
(⟨cos⟩ 0.85), as in the paper. We use `retraction: true`. These calibration runs used
the same project for 1800 MCS (window 600–1800, all T cells), with extensions only and
with retractions; they are not part of the case study's runs.

**J_ECM,T = 500, not 100 [I].** Table 1 prints J_ECM,T = 100 but also γ_T,ECM = 0, and
γ_T,ECM = J_ECM,T − J_T,T/2 = 0 needs 500. With 100 the T cells would like the ECM as
much as the RN, against the paper's "strong preference to adhere to the RN". With 100
(and extensions only), the speed rises only from 3.5 to 4.0 µm/min, so this reading
does not explain the speed.

**ΔH counts each bond once [I]**, as everywhere in TissueSim. Read as a sum over
ordered neighbour pairs, the paper's Hamiltonian would count each bond twice, which
doubles the J values against T = 500 and λ = 500.

## Without antigen (Figs. 1 and 2a)

![Fig. 1c–f](figures/fig1.png)

All 3530 T cells over the first hour after 00:00:

| Observable | Paper | Here |
|---|---|---|
| Mean velocity, 10-s steps (µm/min) | 10.1 | 9.2 |
| Mean turning angle, 20-s steps | 28.7° | 26.7° |
| Mean cos of the turning angle | 0.82 | 0.85 |
| Mean displacement after 16 min (µm) | ~70 (Fig. 1d) | 65 |
| T cell–DC contacts lasting 5 min | ~1 % (Fig. 1f) | 1.2 % |
| Longest T cell–DC contact (min) | ~10 (Fig. 1f) | 12 |
| DC surface (µm²) | ~1800 | 1799 |

The tracks are persistent over a few minutes and random beyond (the mean displacement
is linear in √t after about 4 min, Fig. 1d), the speeds spread from 0 to 25 µm/min, and
T cell–DC contacts are brief, as in the paper. The turning angles (Fig. 2a) peak at
15–20°, far from the sin θ/2 of random turns.

![Fig. 2a](figures/fig2.png)

## Stop signals and adhesion (Fig. 3)

![Fig. 3a, b](figures/fig3ab.png)
![Fig. 3c, d](figures/fig3cd.png)

The 30 specific T cells over the first hour; contacts with agDCs:

| Setting | Velocity, µm/min (paper) | Turning angle (paper) | Contacts lasting 60 min |
|---|---|---|---|
| no stop, γ = −2 | 9.1 (10.1) | 27.1° (28.7°) | 0 % of 118 |
| no stop, γ = −800 | 9.2 (10.4) | 27.5° (28.5°) | 0 % of 106 |
| stop, γ = −2 | 8.3 (7.7) | 33.2° (46.9°) | 0 % of 108 |
| stop, γ = −600 | 4.5 (3.4) | 66.2° (79.8°) | 58 % of 31 |

The paper's conclusion holds: neither the stop signal nor strong adhesion alone makes
contacts last (all curves reach 0 within 20 min), and only the two together give long
contacts, with slow cells that turn often. Strong adhesion alone does not slow the
cells. The stop signal alone slows them about as in the paper but raises their turning
angle less (33° against 47°), and with both the cells stay somewhat faster and turn
less than in the paper (4.5 against 3.4 µm/min, 66° against 80°). We have not found
the cause; the recovery of μ after a stop (the plan, §2) is one detail the paper leaves
open.

## Retraction speed and the observation window (Fig. 4a, b)

Contacts of specific T cells with agDCs lasting 60 min (Fig. 4a) and 600 min (Fig. 4b),
as a percentage of the contacts observed in the window: those that start and end
inside it, and those that last the whole window (the paper's rule, Fig. 4 legend).

| γ_sT,agDC | p_retr,sp | 1-h window: 60 min (paper) | 10-h window: 60 min (paper) | 10-h window: 600 min (paper) | Contacts (1 h, 10 h) |
|---|---|---|---|---|---|
| −500 | 0.1 | 16 % (40) | 12 % (24) | 0 % (0) | 56, 432 |
| −500 | 0.01 | 38 % (78) | 17 % (38) | 1 % (6) | 39, 145 |
| −600 | 0.1 | 58 % (89) | 18 % (22) | 0 % (4) | 31, 203 |
| −600 | 0.01 | 71 % (96) | 46 % (43) | 17 % (26) | 28, 52 |

The paper's curves next to ours, on the same axes:

![Fig. 4a, b next to the paper](figures/fig4ab-vs-paper.png)

The paper's curves are traced from its figure by
[`digitize_fig4.py`](digitize_fig4.py) into
[`data/paper_fig4ab.csv`](data/paper_fig4ab.csv) (accurate to about 1 %; the steep
first minutes of the dashed curves are not traced). The paper is not in the
repository: the script reads a PDF you provide.

**The trends are reproduced.** Slow retraction of the dendrites that touch a specific
T cell, and stronger adhesion, both lengthen the contacts; a 10-h window shows shorter
contacts than a 1-h window, because it sees contacts end that a 1-h window counts as
lasting the whole hour; and over 600 min almost every contact ends except with both
slow retraction and γ = −600 (17 %; the paper: 26 %).

**The levels are lower, most of all in the 1-h window.** Our contacts break more often
in their first minutes: at γ = −600 a third of the contacts of the first hour end
within 3 min, where the paper's 1-h curves barely fall. Beyond the first minutes the
curves are close to the paper's in the 10-h window at γ = −600 (18 against 22 %
with normal retraction, 46 against 43 % with slow retraction). The 1-h value rests on
28–56 contacts, and in three of the four runs the first hour gives the lowest of the
ten consecutive 1-h windows of the run:

| γ_sT,agDC | p_retr,sp | 60 min, in each 1-h window from 00:00 to 10:00 | Pooled (contacts) | Paper (1 h) |
|---|---|---|---|---|
| −500 | 0.1 | 16, 25, 27, 20, 21, 20, 16, 26, 31, 37 | 23 % (453) | 40 % |
| −500 | 0.01 | 38, 62, 70, 65, 60, 77, 72, 64, 83, 73 | 65 % (303) | 78 % |
| −600 | 0.1 | 58, 60, 40, 62, 56, 38, 53, 75, 51, 63 | 54 % (325) | 89 % |
| −600 | 0.01 | 71, 96, 96, 96, 86, 93, 100, 82, 93, 92 | 90 % (269) | 96 % |

Pooled, slow retraction comes within 6–13 points of the paper; with normal retraction
the contacts still end about twice as often as in the paper (23 against 40 %, 54
against 89 %). We have not found the cause. A retraction that breaks a contact is set
by p_retr = 0.1 and by the dendrite rules of the plan (§2), and the paper does not
state how fast a dendrite regrows after it retracts.

Our own curves, in the paper's layout:

![Fig. 4a, b](figures/fig4ab.png)

## Contact and intercontact times over 2.5 days (Fig. 4c)

![Fig. 4c](figures/fig4c.png)

γ_sT,agDC = −500 with slow retraction, 60 h after 00:00 (contacts as in Fig. 4a, b;
an intercontact time is the time a specific T cell spends without contact with any
agDC between two contacts):

| Observable | Paper | Here |
|---|---|---|
| Mean contact time (min) | 80.0 | 102.6 (812 contacts) |
| Contacts shorter than 10 min | ~51 % (first bar of Fig. 4c) | 57 % |
| Contacts longer than 550 min (the end of the paper's axis) | none visible | 5.5 %, up to 28.5 h |
| Mean contact time without them (min) | — | 58.9 |
| Mean intercontact time (min) | 38.3 | 17.0 (832 intercontacts) |
| Intercontacts shorter than 10 min | ~60 % (first bar of Fig. 4c) | 47 % |

The shape is the paper's: half of the contacts are brief, and the rest spread over
hours, the "large variation in contact time" of its legend. The means differ in both
directions. Our mean contact time is longer because 5.5 % of the contacts last
longer than the paper's axis (the bar at 550 min collects them), some for more than a
day. Without them the mean is 59 min, below the paper's 80 min. Our intercontact
times are half as long (median 11 min): 14 % are shorter than a minute, and a third
of the new contacts are with the same agDC, so some of our brief contacts and short
intercontacts come from contacts that break and form again within a minute. The paper
does not say how it counts such breaks. The mean contact time does not drift over the
2.5 days (106, 138, 132, 118 and 100 min for contacts that start in the first five
10-h blocks).

## Dendritic cells

DCs keep their volume (1406 µm³ for a target of 1400) and have a surface of about
1800 µm² (face bonds with other cells and the ECM) in every run; the paper reports about
1800 µm² and cites 1800–2400 µm² in vivo. About 38 600 sites carry a bundle, and
about 1450 of the 6000 bundles are growing at any time.

The ECM (medium) takes 10 % of the lattice: T cells sit at 146 µm³ (target 150), and
the rods take 17.2 %. The paper reports "approximately 5 %", but its own numbers
(3530 × 150 + 150 × 1400 µm³ of cells and 17 % of RN) leave 9 %.

![Fig. 1a, b](figures/snapshots.png)

## Runtime

One 100³ run takes about 0.13 s per MCS on one core (7.7 M attempts/s with the
persistence and dendrite terms, against 15.5 M/s for the plain model on the same
lattice): 20 min for a 1-h run (8600 MCS), 1.5 h for a 10-h run, 7 h for 2.5 days (221 000 MCS at 8.7 MCS/s). With
four runs on four cores, the whole case study takes about 9 h.

## Summary

| Result of the paper | Here |
|---|---|
| Persistent T-cell motility: speed, turning angles, displacement (Figs. 1, 2a) | Reproduced: 9.2 against 10.1 µm/min, 26.7° against 28.7°, 65 against ~70 µm after 16 min |
| Brief T cell–DC contacts without antigen (Fig. 1f) | Reproduced: 1.2 % last 5 min (~1 %), longest 12 min (~10) |
| DC volume and surface | Reproduced: 1406 µm³, 1800 µm² (~1800) |
| A stop signal alone or strong adhesion alone does not give long contacts (Fig. 3) | Reproduced: no contact lasts 60 min |
| Both together give long contacts, with slow cells that turn often (Fig. 3) | Reproduced: 58 % last 60 min; 4.5 µm/min (3.4) and 66° (80°) |
| The stop signal alone slows the cells and raises their turning angle (Fig. 3) | Partly: 8.3 µm/min (7.7), but 33° against 47° |
| Slow retraction and stronger adhesion lengthen contacts; a longer window shortens them (Fig. 4a, b) | Reproduced in every panel |
| Percentage of contacts lasting 60 min (Fig. 4a) | Lower, by about half with normal retraction (23 against 40 %, 54 against 89 % over ten 1-h windows), close with slow retraction (65 against 78 %, 90 against 96 %) |
| Contact and intercontact times over 2.5 days (Fig. 4c) | Shape reproduced (half the contacts brief, a long tail); mean contact 103 min (80), with 5.5 % of contacts beyond the paper's axis; mean intercontact 17 min (38) |

TissueSim reproduces the paper's conclusions: persistent T-cell motility in a crowded
tissue with brief scanning contacts, and long contacts only when the stop signal and
strong adhesion act together. The model is built from the paper's description alone,
and two of its rules are our readings (persistence also on retractions, J_ECM,T =
500). Its contacts break more easily in their first minutes than the paper's when the
dendrites retract at the normal rate. We have not found the cause.
