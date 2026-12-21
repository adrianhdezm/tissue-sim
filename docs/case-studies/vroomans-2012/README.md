# Case study: Vroomans et al. (2012), chemotaxis of T cells towards dendritic cells

R. M. A. Vroomans, A. F. M. Marée, R. J. de Boer & J. B. Beltman, *Chemotactic migration
of T cells towards dendritic cells promotes the detection of rare antigens*, PLoS
Computational Biology **8**, e1002763 (2012), doi:10.1371/journal.pcbi.1002763.

T cells crawl through the T-cell zone of a lymph node and scan dendritic cells (DCs) for
antigen. Do chemokines secreted by the DCs help or hamper that search? The paper extends
the T cell–DC Cellular Potts model of Beltman et al. (2007; [case study](../beltman-2007/))
with a chemokine that the DCs secrete, T cells that extend preferentially up its gradient,
desensitization of T cells after a DC contact, and a flow of T cells through the tissue.
Its answer: chemotaxis raises the number of different T cells each DC meets, most when
T cells become insensitive on contact; without desensitization T cells crowd around the
DCs and the gain saturates. With a single producing DC, chemotaxis raises the fraction of
T cells that find it.

The authors' code was not published. Every rule is read from the paper; the
[plan](../../plans/t-cell-chemotaxis.md) lists them with a provenance tag: **[P]**
published, **[I]** our reading of a detail the paper leaves open, **[C]** chosen here,
**[S]** a published value rescaled. The engine gained two blocks and three options for
this model ([mathematical model §18](../../mathematical-model.md#18-chemotaxis-towards-dendritic-cells-desensitization-and-cell-turnover-vroomans-et-al-2012)):
`desensitization`, `turnover`, the chemotaxis options `extension_only` and
`sensitive_only`, capsule `slabs`, grid `only`/`except` and non-overlapping discs.

## Projects and runs

Every run: a 500 × 500 µm field (1 site = 1 µm², 1 MCS = 1 s), wrapped along x, with a
3 µm capsule along the top; about 6700 T cells (30 µm²), 9 DCs (100 µm², with
dendrites) on a 3 × 3 grid and 900 non-overlapping discs of reticular network (radius
4 µm, 18 % of the field). T cells that touch the bottom row shrink and leave; each is
replaced at once by a new T cell at a random position below the capsule. T = 5, λ = 10,
Table 1 energies. Measurements start at 100 MCS, time 00:00.

| Project | What changes | Figures |
|---|---|---|
| [`vroomans-2012-2d`](../../../projects/vroomans-2012/vroomans-2012-2d.yaml) | every DC secretes; DC-contact desensitization, 15 min (the runner changes μc, the recovery time, removes desensitization or halves the T cells) | 1, 2, 3, 4, S1 |
| [`vroomans-2012-2d-rare`](../../../projects/vroomans-2012/vroomans-2012-2d-rare.yaml) | only the central DC secretes; 6 h | S3 (2D counterpart of 5C) |
| [`vroomans-2012-3d-rare`](../../../projects/vroomans-2012/vroomans-2012-3d-rare.yaml), [`-fixed-dc`](../../../projects/vroomans-2012/vroomans-2012-3d-rare-fixed-dc.yaml), [`-weak-flow`](../../../projects/vroomans-2012/vroomans-2012-3d-rare-weak-flow.yaml) | the 3D model, one producing DC; free DCs, DCs held in place, or a weaker flow of T cells | 5C, 5D |

The runs of [`run.sh`](run.sh) (about 5 h on four cores):

| Runs | Length after 00:00 | Seeds | Figures |
|---|---|---|---|
| random (μc = 0); no desensitization at μc 0.5–2; DC contact with 5, 15 and 30 min recovery at μc 0.5–2.5 | 1 h | 1, 2 | 3, S1, 4A |
| DC contact, 15 min, μc 0, 0.5, 1.5 | 6 h | 3 | 4B |
| single producing DC, μc 0–2.5 | 6 h | 1, 2 | S3 |
| no desensitization and DC contact at μc 2, with tracks | 1 h | 3 | 1 |
| random, no desensitization and DC contact at μc 2, 3350 T cells, with tracks | 1 h | 3 | 2 |

## Run it

```bash
# Every run, four at a time, into results/vroomans-2012/. Rerun to resume.
docs/case-studies/vroomans-2012/run.sh

# One run: contacts every MCS, entries and exits every 10 MCS, DC centres every 60 MCS
cargo run --release -p tissue-sim-core --example vroomans_2012 -- \
  projects/vroomans-2012/vroomans-2012-2d.yaml results/vroomans-2012/one 3700 --chemotaxis 2
#   --recovery 300 | --no-desensitization | --t-cells 3350 | --tracks | --images 3700

# Figures, data/ and figures/summary.md of this page (numpy, scipy, matplotlib, Pillow)
python3 docs/case-studies/vroomans-2012/analyze.py docs/case-studies/vroomans-2012 results/vroomans-2012
```

The paper's values are in [`paper.py`](paper.py), read off its figures (about ±2 % of
each axis) and from its text; the observables are computed in [`metrics.py`](metrics.py).
The paper is not in the repository.

## Readings that matter

**The chemokine scale [C].** With the published p = 5, d = 0.01 and D = 10, the steady
gradient next to a DC is of the order of 1 unit per µm, so a sensitive T cell's extension gains at
most μc ≈ 2.5 against T = 5 and a persistence bonus of 16. In 1-h runs at the published
scale, μc = 2 changed nothing measurable: 248–258 unique contacts per DC per hour and
44 s contacts with or without chemotaxis (seed 1). The chemotaxis term is linear in the
field, so multiplying p by K is the same as multiplying μc by K: runs with 100× at μc = 1
and 50× at μc = 2 give identical contacts and entries (same seed). We swept
K (10, 30, 100, 300 at μc = 0.5) and fixed K = 50, which puts the unique contacts and
contact durations of Fig. 3 on the paper's μc axis at its upper end. We do not know which
unit or scale the paper's code used (its D could be per substep, or its c in other units);
this is the one free factor of the case study.

**μp = 18, not 16 [C].** With the published μp = 16 the T cells move at 9.4 µm/min with
M = 72 µm²/min (30-min runs, seed 1); the paper reports 11.0 and 92.2. μp = 18 gives
10.6 µm/min and M ≈ 90 (P = 3.0 min against 2.9) at the cost of slightly shorter random
contacts (41 s against 44). μp = 20 gives 11.8 µm/min and M = 110, μp = 24 14.1 and 146.

**Persistence also on retractions [I]**, as in the Beltman et al. (2007) case study.
Without it T cells crawl at 4 µm/min (M = 6). Doubling every J (a reading of the
Hamiltonian as a sum over ordered pairs) slows them to 5.3 µm/min; it is not used.

**A contact is a face pair [I]** ("touch each other at at least one grid point"), as in
the earlier case studies. With it the random contacts last 41 s (paper 44 s).

**The explicit solver's stability.** D = 10 µm²/s needs 50 forward-Euler steps per MCS
(0.2 per step). The engine's old check (2·dim·D ≤ 1) accepted 40 steps (0.25 per step),
at which a checkerboard mode grows (|1 − 8D − k| > 1) and the field reached ±10¹⁰. The
check is now 2·dim·D + k ≤ 1.

## The field (Fig. 1A)

![Snapshot](figures/snapshot-F1-dc900-2.png)

DC-contact mechanism, μc = 2, 15-min recovery, one hour after 00:00, coloured as the
paper's Fig. 1A: sensitive T cells blue, insensitive T cells yellow, DCs red, reticular
network green, capsule cyan. As in the paper, clouds of insensitive T cells surround
every DC, and the T cells thin out near the bottom, where they leave.

## Scanning: Fig. 3, Fig. S1 and Fig. 4A

![Fig. 3, S1, 4A](figures/fig3-scanning.png)

One-hour runs, seeds 1 and 2 (the paper: 20 runs); solid lines here, dashed lines the
paper. The table is in [figures/summary.md](figures/summary.md) and
[data/fig3_scanning.csv](data/fig3_scanning.csv). Unique contacts per DC per hour and
mean contact durations:

| μc | No desensitization | DC contact, 5 min | DC contact, 15 min | DC contact, 30 min |
|---|---|---|---|---|
| 0 | 278, 41 s (318, 44 s) | | | |
| 0.5 | 313, 33 s (422, 30 s) | 383, 36 s (500, 36 s) | 416, 36 s (505, 36 s) | 425, 36 s (560, 37 s) |
| 1 | 365, 27 s (435, 23 s) | 471, 31 s (595, 31 s) | 537, 32 s (620, 31 s) | 549, 33 s (675, 33 s) |
| 1.5 | 380, 23 s (426, 20 s) | 548, 28 s (660, 28 s) | 633, 29 s (705, 29 s) | 649, 29 s (750, 31 s) |
| 2 | 420, 20 s (412, 18 s) | 605, 26 s (715, 27 s) | 722, 26 s (770, 27 s) | 739, 27 s (810, 29 s) |
| 2.5 | | 666, 24 s (760, 25 s) | 794, 25 s (810, 26 s) | 807, 26 s (860, 28 s) |

What reproduces:

* Chemotaxis raises the number of different T cells a DC meets, and shortens each
  contact.
* With the DC-contact mechanism the gain is about three times larger than without
  desensitization (μc = 2: +160 % against +51 %; paper +142 % against +30 %), and it
  grows with the recovery time (5 < 15 < 30 min at every μc).
* Without desensitization, T cells crowd around the DCs. They make many more contacts in
  all (2814 per DC per hour at μc = 2 against 1518 with DC contact, Fig. S1), most of them
  repeated contacts with the same T cells. The contacts are the shortest (20 s against
  26 s).
* The contact durations of every mechanism follow the paper within 1–4 s.

What differs:

* **The rise at small μc is slower.** At μc = 0.5 the unique contacts are 75–80 % of the
  paper's in every mechanism, and the random value is 13 % lower (278 against 318). The
  curves meet the paper's at the largest μc. A larger K would lift the small-μc points
  but overshoot the large-μc points (with K = 100: 1047 at μc = 2.5 with 15-min recovery,
  against 810).
* **Without desensitization the gain saturates less.** The paper's curve is flat from
  μc = 0.5 (422–435); ours rises steadily to 420 at μc = 2.
* **Fewer T cells enter with chemotaxis without desensitization** (2532 per hour at
  μc = 2 against 3605 without chemotaxis; the paper: 3150 against 3450). With DC contact
  and a 15-min recovery it falls by up to 16 % (the paper: 6 %), with a 5-min recovery by
  up to 30 %.

## Long-term scanning (Fig. 4B)

![Fig. 4B](figures/fig4b-long.png)

Six hours with seed 3 (the paper: 24 h, 10 runs). As in the paper, the unique contacts
grow linearly, at a rate that chemotaxis raises: 237, 349 and 535 per DC per hour at
μc = 0, 0.5 and 1.5, against the paper's 254, 462 and 617 (its 24-h values / 24). The
gain at μc = 0.5 is smaller than the paper's, as in the 1-h runs.

## Motility (Fig. 1B, C)

![Fig. 1](figures/fig1-motility.png)

All T cells over the first hour (random: seeds 1 and 2; chemotaxis at μc = 2: seed 3),
10-s steps; Fürth fits of the MSD up to 30 min:

| Mechanism | Speed, µm/min | M, µm²/min | P, min | MSD at 30 min, µm² |
|---|---|---|---|---|
| random | 10.6 (11.0) | 103 (92.2) | 4.6 (2.9) | 10703 (9700) |
| no desensitization | 10.5 (12.9) | 86 (88.2) | 3.8 (1.4) | 9208 (9800) |
| DC contact | 10.9 (12.8) | 98 (105.8) | 3.4 (1.8) | 10570 (11400) |

The MSDs of all three mechanisms lie within 11 % of the paper's at 30 min, the fits give
motility coefficients within 12 %, and chemotaxis shortens the persistence time, as in the
paper (here most with DC contact, 3.4 against 4.6 min; in the paper most without
desensitization, 1.4 against 2.9 min). Two differences: chemotaxis does not make the
T cells faster here (the paper: 11.0 → 12.9 µm/min), and the persistence times are longer
(3.4–4.6 against 1.4–2.9 min). The 30-min window includes the slow downward drift of the
T cells to the exit, which bends the MSD upwards and lengthens the fitted P; in 30-min runs
fitted up to 20 min, the random P is 3.0 min.

## Migration angles (Fig. 2)

![Fig. 2](figures/fig2-angles.png)

Half the T-cell density (3350), μc = 2, seed 3; the angle between each 10-s step and the
direction to the nearest DC, by distance to that DC and by whether the T cell touched a
DC in the previous 15 min. The paper's observations hold:

* **Random migration**, within 25 µm: T cells that just left a DC move away from it (red,
  rising to 180°) and the others move towards it (green, falling), so that all steps
  together are flat. A DC is found by T cells that happen to be heading to it. Farther
  away the histograms are flat.
* **No desensitization**, within 25 µm: most steps point towards or away from the DC
  (a U shape): T cells circle the DC in a crowd and are pushed out. Steps of T cells
  without a recent contact point towards it at every distance up to 100 µm.
* **DC contact**: the U shape is deeper, and the recently contacted (insensitive) T cells
  move away from the DC more clearly than in the random runs, at up to 100 µm.

One difference: beyond 100 µm the paper's random runs show more steps away from the DC
(its downward flow, which the paper's half density was chosen to reduce); ours are flat.

## A single producing DC (Fig. S3, the 2D counterpart of Fig. 5C)

![Fig. S3](figures/figS3-rare.png)

Only the central DC secretes the chemokine; all DCs desensitize (DC contact, 15 min).
The first 1000 T cells that enter after 00:00 are followed for 6 h, until they touch the
producing DC or leave (about 3 % are still in the tissue at 6 h and are left out):

| μc | 0 | 0.5 | 1 | 1.5 | 2 | 2.5 |
|---|---|---|---|---|---|---|
| T cells that find the producing DC (%; seeds 1, 2) | 6.2 | 10.3 | 13.8 | 16.2 | 17.4 | 17.3 |

Chemotaxis nearly triples the fraction of T cells that find the producing DC (2.8×), and
the gain saturates at large μc. The paper's 3D runs (Fig. 5C, grey) give 16 % without
chemotaxis and 52 % at its strongest, a 3.3-fold gain that also saturates; its 2D runs
(Fig. S3A, values not printed) "increased very strongly". Fewer T cells find the DC in 2D
here than in the paper's 3D cube, where the DC is closer to every entry point (at most
about 80 µm, against 300 µm here). As in the paper's 2D runs (Fig. S3B), chemotaxis does
not shorten the search of the T cells that find the DC: the search time grows with the
starting distance in the same way with and without chemotaxis (median 0.8–1.0 h at
every μc).

## The single producing DC in 3D (Fig. 5C, D)

**A partial reproduction.** Chemotaxis raises the fraction of T cells that find the
producing DC steeply, as in the paper, but only with 50 times the published chemokine
production and with the DCs held in place, and at less than half the paper's level.

![Fig. 5C, D](figures/fig5-rare-3d.png)

A 100 µm cube with 5000 T cells (150 µm³), 3000 rods of network, a capsule at the top,
the exit at the bottom and the paper's 3D parameters. The paper does not give the number
of DCs; we use 9 [I], the producing one in the centre. T cells that enter from 600 MCS
after 00:00 on are followed until they touch the producing DC or leave. Fixed DCs, seed 1,
the first 5000 entrants (1–5 % of them still in the tissue at the end):

| μc | 0 | 10 | 50 | 50, published production |
|---|---|---|---|---|
| T cells that find the producing DC (%) | 3.5 | 12.4 | 21.4 | 5.4 |
| the same, persistence on extensions only | 3.4 | 12.4 | 23.9 | 5.2 |
| paper (mean of 10 runs of 100 T cells) | 16 | 41.5 | 52 | 52 |

Every run is in [data/fig5_rare_3d.csv](data/fig5_rare_3d.csv);
[`run-3d.sh`](run-3d.sh) runs them (about 3 h on 12 cores) and
[`analyze_3d.py`](analyze_3d.py) draws the figure.

**T cells must stay in one piece without locking.** With the local connectivity check
(`connectivity`, with or without `connectivity_strict`) the T cells grow from their 27 µm³
blocks into a tangle of strands that can never open a loop; they hardly move, and about
490 cells that should leave cannot shrink. `connectivity_exact`
([§19.3](../../mathematical-model.md#193-connectivity)) refuses only real splits, and gives
compact, moving cells. The few cells still split (2 of 5000 after 600 MCS, none without
turnover) are cut by the blocks of entering cells.

**The flow to the exit is far too strong.** The paper calls it weak. Here every T cell that
touches the bottom leaves, as published, and the persistent T cells align with the
resulting motion: the tissue slides down at about 1.6 µm/min and 13 500–14 000 T cells
enter per hour, a residence time of about 20 min. It is not an effect of fragments (the
T cells leave as fast with and without the connectivity constraint) nor of the runner's
count (the cells vanish at the bottom, as many as the engine reports). With persistence
on extensions only it is 5200 per hour, about an hour.

**Free DCs are carried away.** In [`vroomans-2012-3d-rare`](../../../projects/vroomans-2012/vroomans-2012-3d-rare.yaml)
the DCs move and grow dendrites, as in 2D. In 16 of 18 runs the flow took the producing
DC from the centre to within about 17 µm of the exit, mostly within the first hour, so those
runs do not measure the search for a central DC (they give 8–12 % without chemotaxis and
up to 29 % with it). The results above are from
[`vroomans-2012-3d-rare-fixed-dc`](../../../projects/vroomans-2012/vroomans-2012-3d-rare-fixed-dc.yaml):
the DCs are static 11 µm blocks [C], without dendrites. The missing arms, which would make
the DC easier to find, and the strong flow both lower the fraction that finds it; we have
not separated the two.

**The search times are 10–50 times shorter than the paper's.** From 45 µm away the T cells
that find the DC without chemotaxis take 20 min on average, or 1.5 h with persistence on
extensions only; Fig. 5D shows about 17 h. The paper gives no 3D speed or residence time
to check against. Its times would need T cells that wander at about 0.35 µm²/min, against
92 in 2D. Whether its 3D cells are that slow or the axis has another unit, these runs
cannot tell.

### A weak flow, with free DCs

**Without chemotaxis this setting reproduces the paper, in hours; chemotaxis helps too
little.** Two things set the strength of the flow (10-min runs
with one change each, T cells entering per hour; 12 400 unchanged):

| Change | Entries per hour |
|---|---|
| 5300 or 4500 T cells | 22 800 or 6900 |
| persistence on extensions only (μp = 30 or 16) | 5000 or 2000 |
| persistence on both, μp = 16 or 0 | 5500 or 380 |
| every adhesion energy doubled; with persistence on extensions only | 4500; 1400 |
| every adhesion energy halved | 24 400 |
| copies from face neighbours; Δt = 8 s; entry only at the top | 12 000; 12 300; 12 500 |

*Packing*: a T cell enters small, grows and pushes another one out, so a fuller tissue
flows faster. *Speed*: the exit rule removes the T cells at the bottom about as fast, per
cell there, as in 2D, where the flow agrees with the paper, but the cube is only 100 µm
high. The T cells then stay for hours only if they are slow.

[`vroomans-2012-3d-rare-weak-flow`](../../../projects/vroomans-2012/vroomans-2012-3d-rare-weak-flow.yaml)
combines three changes. All are departures from the paper's text or from our 2D model:

1. **4500 T cells** [C], where the paper has "close to 5000".
2. **Persistence on extensions only** [I]. The paper leaves it open, but our 2D model needs
   persistence on retractions too to reach the paper's speed.
3. **Every adhesion energy doubled** [C], as if the Hamiltonian counted every pair of sites
   twice. In 2D this makes the T cells too slow (5.3 against 11 µm/min).

About 170 T cells then enter per hour, a residence time of about 26 h, and free DCs, with
their dendrites, can stay in place: in five of six runs the producing DC was within 3 µm of
its starting height after 36 h. In the sixth, with the strongest attraction (μc = 50,
production × 50), it stayed for 8 h, then moved to the exit within half an hour, and the flow
doubled. With 5000 T cells, or without changes 2 and 3, producing DCs drifted within 4 h in
at least one run of each setting we tried.

![Fig. 5C, D, weak flow](figures/fig5-rare-3d-weak-flow.png)

36 h simulated, seed 1, the first 1000 T cells that entered from 600 MCS after 00:00 on:

| μc | 0 | 10 | 30 | 50 | 10, production × 50 | 50, production × 50 |
|---|---|---|---|---|---|---|
| found the DC, % of those that found it or left | 17 | 20 | 20 | 18 | 25 | 47 (DC drifted) |
| found the DC, % of all 1000 | 13 | 15 | 15 | 14 | 19 | 43 (DC drifted) |
| still searching, % | 23 | 23 | 23 | 24 | 24 | 9 |
| paper | 16 | 41.5 | 50 | 52 | 41.5 | 52 |

* **Random search agrees with the paper**: 17 % (16 %), and the mean search time grows with
  the starting distance as in Fig. 5D, to 17 h from 45 µm (paper: about 17.5 h). The axis of
  Fig. 5D is therefore plausible in hours, for T cells this slow.
* **Chemotaxis at the published production does nothing** measurable (18–20 %).
* **With 50 times the production** μc = 10 raises the fraction to 25 % (paper: 41.5 %) and
  shortens the search from 45 µm to 14 h (paper, strong chemotaxis: 11.5 h). The 47 % at
  μc = 50 is close to the paper's 52 %, but is no match: for most of that run the producing DC
  sat near the exit, where the T cells pass.

One seed per setting. About a quarter of the T cells were still searching at the end, so the
first row can still change, and searches longer than 36 h are missing from the right panel.
[`analyze_3d_weak_flow.py`](analyze_3d_weak_flow.py) makes the figure and
[data/fig5_rare_3d_weak_flow.csv](data/fig5_rare_3d_weak_flow.csv).

## Investigation of the open deviations

[`investigate.sh`](investigate.sh) runs the readings below (one-hour runs, seed 1, about
40 min on four cores) and [`investigate.py`](investigate.py) draws them next to the paper
and the projects:

![Investigation](figures/investigate.png)

| Run | Unique / DC / h | All / DC / h | Contact (s) | Entered / h | Speed (µm/min) |
|---|---|---|---|---|---|
| paper: random; no desensitization μc 2; DC contact 15 min μc 2 | 318; 412; 770 | ~1100 (Fig. S1); 3800; 2100 | 44; 17.5; 27 | 3450; 3150; 3250 | 11.0; 12.9; 12.8 |
| projects (seed 1): no desensitization μc 2; DC contact μc 2 | 428; 733 | 2842; 1539 | 20.2; 25.9 | 2694; 3220 | 10.5; 10.9 |
| decay per substep: random; nd μc 0.5, 2; DC contact μc 0.5, 1, 2, 2.5 | 281; 295, 330; 298, 321, 351, 363 | 843; 956, 1478; 863–991 | 40.3; 37.3, 28.6; 39.9–35.9 | 3582–3659 | 10.6 |
| diagonal contacts: random; nd μc 0.5, 2; DC contact μc 0.5, 2 | 287; 328, 434; 436, 734 | 828; 1156, 2650; 987, 1519 | 42.8; 35.9, 23.1; 38.0, 27.6 | 3659; 3158, 2694; 3521, 3077 | |
| 8, 20, 40 dendrites per DC, random | 278, 310, 348 | 985, 1308, 1573 | 37.4, 39.3, 41.0 | 3783, 3858, 3983 | |

**Where the factor of 50 sits.** The paper's own numbers place it in the T cells'
response, not in the production. With the published p, d and D, the steady field of one
DC (c = (pA/2πD)·K₀(r/λ), λ = √(D/d) = 32 µm) falls to 2 units about 40 µm from the DC
and to 0.5 about 80 µm away, and the field between DCs stays near 0.5. That is the range
of the thresholds of the gradient-contact mechanism in Fig. S2 (0.5, 1 and 2 units),
which the paper says set how close to a DC a T cell must come to start sensing. With 50×
the production the field exceeds 20 units everywhere, and those thresholds would mean
nothing. Since eq. 3 is linear in c, scaling p and scaling μc give the same runs, so
every result of this page holds. What changes is the reading: the published
concentrations are right, and the gradient a T cell responds to is about 50 times the
eq. 3 difference between two neighbouring sites. The text does not say why (a
difference over a cell's width, or μc in other units, would both do it), so the factor
remains fitted.

**The gradient's range.** One natural reading of a factor of 50 is an explicit solver
that applies the reaction terms once per diffusion substep without multiplying them by
the substep (50 substeps per MCS). Applied to production alone it is exactly our 50×.
Applied to production and decay together it shortens the gradient to λ = 4.5 µm (close
to the paper's 3D value, √(5/0.2) = 5 µm). That keeps the influx at the paper's level
(3582–3659 per hour at every μc), but it confines the gradient to the immediate
surroundings of each DC, and chemotaxis then gains far too little (330 unique contacts
at μc = 2 without desensitization, against the paper's 412; 351 against 770 with DC
contact). The paper's combination of a large gain with a small loss of influx sits
between the two ranges, and no single reading of the solver gives both.

**Contacts by diagonal touch.** Counting a contact (and desensitizing) when two cells
touch at any of the 8 neighbours, rather than at a face, lengthens contacts by 1–3 s,
lifts unique contacts by up to 5 %, and leaves the influx without desensitization as it
was (2694 per hour at μc = 2 in both). It is not the missing piece.

**Contacts without chemotaxis.** Even at μc = 0 our DCs make fewer contacts than the
paper's: 278 unique and 822 in all per DC per hour (seeds 1, 2), against 318 and about
1100 (Fig. S1). With contacts of similar length (44 s against 41 s), the paper's DCs touch about 40 %
more T cells at once (13 against 9). The paper does
not give the number of dendrites (we chose 4, from the 3–5 arms of Fig. 1A; the model it
cites for its DCs uses 40). More dendrites raise both counts, but not together: 20
dendrites match the unique contacts (310) and overshoot the total (1308), 8 match the
ratio of the two but not their level. The paper's long, thin arms (Fig. 1A) are longer
than ours; the dendrite rules it inherits do not set their length directly.

**Speed.** The T cells do not speed up with chemotaxis in any reading (10.5–10.9 µm/min
against the paper's 12.8–12.9), nor did they in the earlier checks below.

None of the readings is adopted: the projects are unchanged.

## Deviations that remain open

1. The gain of unique contacts at small μc is about 20 % smaller than the paper's, and the
   no-desensitization curve does not saturate as early.
2. Chemotaxis lowers the influx of T cells more than in the paper (μc = 2: −30 % against
   −9 % without desensitization, −14 % against −6 % with a 15-min recovery).
3. Chemotaxis does not raise the T cells' speed, and fitted persistence times are longer.
   We found no engine fault behind the speed. Checked (1-h runs, μc = 2, seed 3 unless
   noted):
   * **The chemotaxis term itself.** In a fixed linear gradient (2 units/µm, λ = 2.5) on
     a 200 × 100 field, 60 free T cells drift up it at 4.4 µm/min and move faster
     (16.2 against 15.4 µm/min; a small sample: only 309 10-s steps in the middle of
     the field, against 2636 without chemotaxis, as few cells remain there). In the same
     gradient with 620 T cells (96 % full), the drift falls to 0.4 µm/min, and the speed stays 11.2–11.4 µm/min up to λ = 5 and
     drops to 10.5 at λ = 10.
   * **Where the T cells move.** At full density, T cells move at 10.4–10.8 µm/min at
     every distance from a DC. The exception is cells within 25 µm of a DC under the
     DC-contact mechanism, which reach 11.7–12.5. At half density (Fig. 2 runs),
     chemotactic T cells more than 60 µm from a DC are faster than random ones (12.4–13.4
     against 12.1). Those within 30 µm are slower (9.0–10.5 without desensitization),
     because they crowd around the DC. The mean is lower overall (11.4 against 12.1).
   * **Chemotaxis on retractions too** (`extension_only: false`, the reading that the
     persistence term needs): the speed stays 10.5–10.8 µm/min, and the unique contacts
     fall.
   * **No chemotaxis bonus for invading DC sites** (`towards: [medium, t_cell]`): the
     speed stays 10.6–10.8 µm/min. More T cells enter (3397 against 3164 per hour without
     desensitization).
   In this model, the chemotactic drift of a packed tissue is converted into crowding
   around the DCs rather than into faster motion. The paper's 12.9 µm/min must come from
   a detail it does not describe.
4. One free factor: the chemokine production is 50× the published value. The paper's
   Fig. S2 thresholds show that the factor belongs to the T cells' response rather than
   to the concentrations; for every run here the two are the same (see the
   investigation above).
5. Without chemotaxis the DCs make about 25 % fewer contacts than in the paper's
   Fig. S1 (822 against about 1100 per DC per hour), which the unpublished number of
   dendrites changes but does not settle.
6. In 3D with the published parameters the flow of T cells is too strong, so free DCs drift to the exit and searches are
   10–50 times shorter than in Fig. 5D; fewer than half as many T cells find the DC. Three
   departures (4500 T cells, persistence on extensions only, doubled adhesion) bring the
   random search into agreement, but chemotaxis then helps less than in the paper.
