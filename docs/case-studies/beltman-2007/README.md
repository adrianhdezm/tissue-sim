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
the 2.5-day run. The four Fig. 4 settings also run for 10 h with seeds 2 and 3: with
30 specific T cells, one run sees only 25–40 contacts in its first hour.

## Run it

```bash
# Every run, four at a time, into results/beltman-2007/ (about 10 h on four cores).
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

The plan (§2) lists every reading; these six change the results. The first four were
found by tracing a deviation from the paper to the rule behind it: the first is needed
for the T cells' speed, the other three for the long contacts of Figs. 3 and 4. Each is
an option of the engine that the projects switch on. The last two read the paper's
energies.

**Persistence on retractions [I]** (`persistence.retraction: true`). Eq. 2 adds
ΔH = −μ cos α "for each copy" that extends a T cell. Applied only to extensions, the
T cells of the no-antigen setting move at 3.5 µm/min with a mean turning angle of 33.5°
(⟨cos⟩ 0.77) and a mean displacement of 9 µm after 4 min. That is a third of the
paper's 10.1 µm/min. Applied also to the T cell that loses the site (+μ cos α: a cell
retracts its rear more easily than its front), they move at 9–10 µm/min with a turning
angle of 27° (⟨cos⟩ 0.85), as in the paper. These calibration runs used the same project
for 1800 MCS (window 600–1800, all T cells); they are not part of the case study's runs.

**Stop and release at the 20-s updates [I]** (`persistence.stop.at_updates: true`). The
paper registers contacts every Δt = 20 s. Checked every MCS, a contact held by a few face
pairs flickers on and off, and the T cell restarts its persistent motion in the gaps.

**Stopped cells are not pulled along [I]** (`persistence.stop.passive: true`). With
retractions in the persistence term, the rear of a migrating T cell gives its sites away
easily, including to a stopped T cell behind it, so the crowd drags stopped cells along
at about 3 µm/min and long contacts peel off. A copy that gives a site to a stopped cell
therefore carries no retraction term; under the paper's extension-only Eq. 2 no such pull
exists. Together with the previous reading this raised the γ = −600 contacts lasting
60 min in the first hour from 58 % to 86 % (seed 1; paper: 89 %), and lowered the
specific T cells' speed in that setting from 4.5 to 3.4 µm/min (paper: 3.4).

**Protect a bundle's face neighbours, not its 3×3×3 box [I]**
(`dendrites.protection: face`). "Membrane elements adjacent to actin bundles are required
to remain intact": a DC site next to a bundle cannot be taken over. Read as the 26
neighbours of each bundle site, the protected tube is 3 sites wide and a DC whose
dendrites touch a specific T cell and retract slowly (p_retr,sp = 0.01) holds its
shape around the T cell for hours: with γ = −500 and slow retraction 41 % of the contacts
of a 10-h window last all 600 min (paper: 6 %), and the mean contact time over 2.5 days
is 191 min (paper: 80). Read as the 6 face neighbours, "adjacent" as for contacts, the
same run gives 6 % and 131 min. The extension bonus E_extend still applies to the 26
neighbours ("next to a bundle").

**J_ECM,T = 500, not 100 [I].** Table 1 prints J_ECM,T = 100 but also γ_T,ECM = 0, and
γ_T,ECM = J_ECM,T − J_T,T/2 = 0 needs 500. With 100 the T cells would like the ECM as
much as the RN, against the paper's "strong preference to adhere to the RN". With 100
(and extensions only), the speed rises only from 3.5 to 4.0 µm/min, so this reading
does not explain the speed.

**ΔH counts each bond once [I]**, as everywhere in TissueSim. Read as a sum over
ordered neighbour pairs, the paper's Hamiltonian would count each bond twice, which
doubles the J values against T = 500 and λ = 500.

How Fig. 4a, b moved with the readings (percentage of contacts lasting 60 min in the
1-h window; 60 and 600 min in the 10-h window; seed 1 for the first row, the mean of
seeds 1–3 for the others):

| Readings | −500 | −500, slow | −600 | −600, slow | Sum of deviations |
|---|---|---|---|---|---|
| Paper | 40; 24, 0 | 78; 38, 6 | 89; 22, 4 | 96; 43, 26 | — |
| Retractions only, box | 16; 12, 0 | 38; 17, 1 | 58; 18, 0 | 71; 46, 17 | 178 |
| + at updates, passive, box | 44; 16, 1 | 87; 48, 41 | 79; 30, 13 | 95; 75, 68 | 169 |
| + face protection (the projects) | 59; 16, 1 | 71; 23, 6 | 64; 20, 3 | 94; 53, 43 | 107 |

## Without antigen (Figs. 1 and 2a)

![Fig. 1c–f](figures/fig1.png)

All 3530 T cells over the first hour after 00:00:

| Observable | Paper | Here |
|---|---|---|
| Mean velocity, 10-s steps (µm/min) | 10.1 | 9.4 |
| Mean turning angle, 20-s steps | 28.7° | 26.6° |
| Mean cos of the turning angle | 0.82 | 0.85 |
| Mean displacement after 16 min (µm) | ~70 (Fig. 1d) | 66 |
| T cell–DC contacts lasting 5 min | ~1 % (Fig. 1f) | 1.1 % |
| Longest T cell–DC contact (min) | ~10 (Fig. 1f) | 15 |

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
| no stop, γ = −2 | 9.4 (10.1) | 26.7° (28.7°) | 0 % of 110 |
| no stop, γ = −800 | 9.4 (10.4) | 27.0° (28.5°) | 0 % of 99 |
| stop, γ = −2 | 7.1 (7.7) | 41.8° (46.9°) | 0 % of 125 |
| stop, γ = −600 | 3.6 (3.4) | 70.4° (79.8°) | 72 % of 32 |

The paper's conclusion holds: neither the stop signal nor strong adhesion alone makes
contacts last (all curves reach 0 within 20 min), and only the two together give long
contacts, with slow cells that turn often. Strong adhesion alone does not slow the
cells. The stop signal alone slows them (7.1 against 7.7 µm/min) and raises their
turning angle (42° against 47°); with both, they crawl at 3.6 µm/min (3.4) and turn by
70° (80°). In the first hour 72 % of the γ = −600 contacts last 60 min (seeds 2 and 3:
56 and 64 %), against 89 % in the paper; see Fig. 4a, b.

## Retraction speed and the observation window (Fig. 4a, b)

Contacts of specific T cells with agDCs lasting 60 min (Fig. 4a) and 600 min (Fig. 4b),
as a percentage of the contacts observed in the window: those that start and end
inside it, and those that last the whole window (the paper's rule, Fig. 4 legend).
Seeds 1, 2 and 3, and their mean:

| γ_sT,agDC | p_retr,sp | 1-h window: 60 min | 10-h window: 60 min | 10-h window: 600 min | Mean (paper) |
|---|---|---|---|---|---|
| −500 | 0.1 | 47, 68, 64 | 15, 19, 16 | 0, 0, 2 | 59; 16, 1 (40; 24, 0) |
| −500 | 0.01 | 73, 76, 64 | 19, 24, 27 | 2, 8, 9 | 71; 23, 6 (78; 38, 6) |
| −600 | 0.1 | 72, 56, 64 | 18, 19, 22 | 1, 3, 6 | 64; 20, 3 (89; 22, 4) |
| −600 | 0.01 | 100, 86, 97 | 42, 41, 74 | 33, 25, 71 | 94; 53, 43 (96; 43, 26) |

The paper's curves next to ours (seed 1), on the same axes:

![Fig. 4a, b next to the paper](figures/fig4ab-vs-paper.png)

The paper's curves are traced from its figure by
[`digitize_fig4.py`](digitize_fig4.py) into
[`data/paper_fig4ab.csv`](data/paper_fig4ab.csv) (accurate to about 1 %; the steep
first minutes of the dashed curves are not traced). The paper is not in the
repository: the script reads a PDF you provide.

**Reproduced.** Slow retraction of the dendrites that touch a specific T cell lengthens
the contacts at both adhesion strengths; a 10-h window shows shorter contacts than a 1-h
window, because it sees contacts end that a 1-h window counts as lasting the whole hour;
and over 600 min almost every contact ends unless the dendrites retract slowly. With slow
retraction the levels are close to the paper's (71; 23, 6 against 78; 38, 6, and
94; 53, 43 against 96; 43, 26), and in the 10-h window with normal retraction too
(16 against 24 %, 20 against 22 %).

**Not reproduced: the effect of adhesion with normal retraction in the 1-h window.** In
the paper, going from γ = −500 to −600 raises the contacts lasting the first hour from
40 % to 89 %; here from 59 % to 64 %. Pooled over the ten consecutive 1-h windows of
the 10-h runs (seed 1), the values are 44 % and 64 %. The γ = −500 contacts are too stable
and the γ = −600 contacts not stable enough. Every reading we tried that lets adhesion
matter more either makes all contacts too loose or takes the dendrites away from the DCs
(see [What we tried](#what-we-tried-and-did-not-adopt)).

One run sees 25–40 contacts in its first hour, and the seeds differ by up to 20 points
in the 1-h window and by up to 46 points at 600 min with γ = −600 and slow retraction
(25–71 %): single-seed differences of that size are noise.

Our own curves, in the paper's layout:

![Fig. 4a, b](figures/fig4ab.png)

## Contact and intercontact times over 2.5 days (Fig. 4c)

![Fig. 4c](figures/fig4c.png)

γ_sT,agDC = −500 with slow retraction, 60 h after 00:00 (contacts as in Fig. 4a, b;
an intercontact time is the time a specific T cell spends without contact with any
agDC between two contacts):

| Observable | Paper | Here |
|---|---|---|
| Mean contact time (min) | 80.0 | 131.1 (592 contacts) |
| Contacts shorter than 10 min | ~50 % (first bar of Fig. 4c) | 54 % |
| Contacts longer than 550 min (the end of the paper's axis) | none visible | 7.6 %, up to 47 h |
| Mean contact time without them (min) | — | 63.2 |
| Mean intercontact time (min) | 38.3 | 10.4 (616 intercontacts) |
| Intercontacts shorter than 10 min | ~58 % (first bar of Fig. 4c) | 67 % |
| Next contact with the same agDC | — | 51 % |

The shape is the paper's: half of the contacts are brief and the rest spread over
hours, the "large variation in contact time" of its legend, and most intercontacts are
short. The means are not: our contacts are longer on average and our intercontacts
shorter.

**The long tail.** The rate at which a contact ends falls with its age:

| Age of the contact | 0–15 min | 15–60 min | 1–2 h | 2–4 h | 4–8 h | 8–16 h | 16–32 h |
|---|---|---|---|---|---|---|---|
| Ends per hour | 4.1 | 0.41 | 0.17 | 0.16 | 0.14 | 0.12 | 0.09 |

A contact that has lasted an hour ends at about 0.15 per hour from then on, so it lasts
another 6–7 h on average, and 7.6 % of all contacts outlast the paper's axis. With a mean
of 80 min and half of the contacts brief, the paper's contacts that last an hour must end
at about 0.25–0.3 per hour. The long contacts do not come from a state the run drifts
into: over the 2.5 days the specific T cells spend 92–96 % of their time in contact, and
the DCs' volume and surface, the number of stopped cells and of bundle sites stay
constant. Nor do they come from crowding: the number of other specific T cells on the
same agDC (about 3.6) and the contact area are the same for short and long contacts.
We have not found what makes a contact hold for many hours.

**The short intercontacts.** Half of the new contacts are with the same agDC as the
previous one, and 41 of the 92 contacts of more than 5 h that end are followed by a new
contact with the same agDC within 10 min: a T cell often loses its contact for a few
20-s updates without leaving the DC. The paper does not say how it counts such breaks.

**The window.** The same run, cut into consecutive 10-h windows, gives (paper, from
00:00: 78; 38, 6):

| Window | 1 h: 60 min | 10 h: 60 min | 10 h: 600 min |
|---|---|---|---|
| 00:00–10:00 | 73 % | 19 % | 2 % |
| 10:00–20:00 | 100 % | 30 % | 11 % |
| 20:00–30:00 | 76 % | 26 % | 9 % |
| 30:00–40:00 | 90 % | 27 % | 9 % |
| 40:00–50:00 | 92 % | 24 % | 9 % |
| 50:00–60:00 | 62 % | 20 % | 9 % |

At 00:00 no contact is older than 83 min (the run starts 5000 s earlier); a later
window starts with contacts that are already hours old, the slowest to end. The paper's windows start at
00:00, like the first row.

## What we tried and did not adopt

Each variant ran the Fig. 4 settings for 10 h (one to three seeds; same format as above:
1 h, 60 min; 10 h, 60 and 600 min).

| Variant | Result | Why not |
|---|---|---|
| A specific contact sensed at Chebyshev distance 1 of a bundle, not 2 | −500, slow: 70; 25, 6 (against 71; 23, 6) | no effect |
| No `passive` (face protection) | −500: 21 at 1 h; −600: 49 and 69; −500, slow: 55; 23, 1 | contacts too loose; the stopped cells are dragged along |
| No `passive`, box protection | −500: 44; −600: 48 and 59 at 1 h | adhesion barely matters |
| Face protection and the extension bonus on face neighbours only, no `passive` | −500: 26; 27, 0; −600: 96; 43, 4; −500, slow: 100; 31, 0; −600, slow: 92; 40, 5 | the adhesion effect of the paper, but the DCs lose their dendrites: surface about 1360 µm² against about 1800 |
| The extension bonus on face neighbours only, with `passive` | −500: 91 at 1 h | contacts too sticky |

The variant with the face-only extension bonus is the only one that reproduces the
paper's effect of adhesion (−500 against −600), but it does so with DCs whose surface
falls to about 1360 µm², well below the paper's 1800 µm².

## Dendritic cells

DCs keep their volume (1401 µm³ for a target of 1400) and have a surface of about
2000 µm² (face bonds with other cells and the ECM) in every run; the paper reports about
1800 µm² and cites 1800–2400 µm² in vivo. With the 3×3×3 protection the surface was
1800 µm²; the narrower protected tube lets the dendrites stand out more. About 41 000
sites carry a bundle, and about 1470 of the 6000 bundles are growing at any time.

The ECM (medium) takes 10 % of the lattice: T cells sit at 146 µm³ (target 150), and
the rods take 17.2 %. The paper reports "approximately 5 %", but its own numbers
(3530 × 150 + 150 × 1400 µm³ of cells and 17 % of RN) leave 9 %.

![Fig. 1a, b](figures/snapshots.png)

## Runtime

A 100³ run takes 6–7 MCS/s on one core with four runs side by side (about 7 M attempts/s
with the persistence and dendrite terms, against 15.5 M/s for the plain model on the same
lattice): 20 min for a 1-h run (8600 MCS), 1.7 h for a 10-h run, 9 h for 2.5 days
(221 000 MCS). The whole case study, with seeds 2 and 3, takes about 10 h on four cores.

## Summary

| Result of the paper | Here |
|---|---|
| Persistent T-cell motility: speed, turning angles, displacement (Figs. 1, 2a) | Reproduced: 9.4 against 10.1 µm/min, 26.6° against 28.7°, 66 against ~70 µm after 16 min |
| Brief T cell–DC contacts without antigen (Fig. 1f) | Reproduced: 1.1 % last 5 min (~1 %), longest 15 min (~10) |
| A stop signal alone or strong adhesion alone does not give long contacts (Fig. 3) | Reproduced: no contact lasts 60 min |
| Both together give long contacts, with slow cells that turn often (Fig. 3) | Reproduced: 3.6 µm/min (3.4), 70° (80°) |
| The stop signal alone slows the cells and raises their turning angle (Fig. 3) | Reproduced: 7.1 µm/min (7.7), 42° (47°) |
| Slow retraction lengthens contacts; a longer window shortens them (Fig. 4a, b) | Reproduced, with levels close to the paper's (mean of three seeds) |
| Stronger adhesion lengthens contacts in the 1-h window (Fig. 4a) | Weak: 59 → 64 % from γ = −500 to −600, against 40 → 89 % |
| Half the contacts brief, a long tail (Fig. 4c) | Reproduced: 54 % shorter than 10 min (~50 %) |
| Mean contact time over 2.5 days, 80 min (Fig. 4c) | Longer: 131 min; contacts older than an hour end at 0.15 per hour instead of about 0.25–0.3, and 7.6 % outlast the paper's axis |
| Mean intercontact time, 38 min (Fig. 4c) | Shorter: 10 min; half of the new contacts are with the same agDC |
| DC surface about 1800 µm² | About 2000 µm² (in vivo 1800–2400) |

TissueSim reproduces the paper's conclusions: persistent T-cell motility in a crowded
tissue with brief scanning contacts, long contacts only when the stop signal and strong
adhesion act together, longer contacts when the dendrites that touch a specific T cell
retract slowly, and shorter measured contacts in a longer window. The model is built
from the paper's description alone. Six of its rules are our readings, and four of them
were chosen by tracing a deviation to its cause: persistence also on retractions, stop
and release at the 20-s updates, stopped cells that are not pulled along, and
protection of a bundle's face neighbours. Three deviations remain, and their causes are
open: adhesion matters too little in the first hour with normal retraction; some
contacts hold for a day or more; and a T cell often loses its contact briefly and
regains it with the same DC, which shortens the intercontact times.
