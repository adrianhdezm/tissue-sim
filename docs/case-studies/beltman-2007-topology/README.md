# Case study: Beltman et al. (2007), lymph node topology and T-cell migration

J. B. Beltman, A. F. M. Marée, J. N. Lynch, M. J. Miller & R. J. de Boer, *Lymph node
topology dictates T cell migration behavior*, J. Exp. Med. **204**, 771–780 (2007),
doi:10.1084/jem.20061278.

Two-photon imaging shows T cells in lymph nodes walking in one direction for a few
minutes, pausing, and setting off in a new direction. The paper builds a 3D Cellular
Potts model of the T-cell area: T cells with a target direction that follows their own
recent displacement, dendritic cells (DCs) with a large surface, and a static reticular
network (RN) of rods. It argues that random walks, velocity fluctuations and apparent
periodic pausing all come from the crowded space, not from an internal clock. It also
predicts small, short-lived streams of T cells, and it estimates how many T cells a DC
scans per hour.

This is the companion of the [*Immunol. Cell Biol.* case study](../beltman-2007/)
(the same authors, also 2007). It uses the engine blocks of that study (`frozen` types,
`initialization.scatter`, `persistence`) and the DC surface constraint
([§17 of the mathematical model](../../mathematical-model.md#17-immune-cells-frozen-types-scattered-cells-persistence-and-dendrites-beltman-et-al-2007)).
Reproducing the paper's numbers needed three more engine options, added with this
study:

* `sweep: permutation`: every site is the target of exactly one copy attempt per MCS,
  in a shuffled order, instead of drawing targets independently. With random targets
  some sites are tried two or three times in a MCS and others not at all, which adds
  noise to a T cell's 5–10-s displacement, the very signal its polarity follows.
* `persistence.min_displacement` with `on_stop: random`: a T cell whose centre moved
  less than 1.5 µm since the last update has stopped, and picks a new random direction.
  The paper's Fig. 2A shows that at Δt = 5 s T cells barely move (M ≈ 3 µm²/min);
  without this rule, lattice noise keeps them crawling (M ≈ 37).
* Centres rebuilt from the lattice every MCS while persistence is on, so a DC that
  stretches across more than half of the wrapped lattice keeps a consistent centre.

The authors' code was not published.

Provenance tags in the projects: **[P]** published, **[I]** our reading of a detail the
paper leaves open, **[C]** chosen here, **[S]** scaled.

## The model

The [default project](../../../projects/beltman-2007-topology/beltman-2007-topology.yaml)
is set up as follows. It is a wrapped 100³ lattice (1 site = 1 µm³, 1 MCS = 1 s) with
J summed over the 26 neighbours. It holds 3030 T cells (target 150 µm³) and 145 DCs
(2200 µm³). Every cell starts as a 27-µm³ block at a random position. There are also
3000 frozen rods of radius 1 µm and length 20 µm, which fill 17% of the space. The
other values are T = 500, λ_v = 500, DC surface λ_p = 0.6 with P = 12 000, and
persistence μ_max = 6000, ρ = 3, Δt = 20 s, a permutation sweep with one attempt per
site per MCS, and the stop rule above (1.5 µm, random restart at μ_max). Measurements
start at 400 MCS, the paper's 00:00.

**[S] Scaling.** The paper uses T = 5 × 10⁵ and energies of the same order. We divide
every energy by 1000 (J, λ_v, λ_p, μ_max). This leaves every acceptance probability
e^(−ΔH/T) unchanged and keeps the values comparable with the companion study.

**[C] J_DC,T = 5.03 × 10⁵, not the printed 5.03 × 10⁶.** Table I lists both the surface
energies J and the surface tensions γ_x,y = J_x,y − (J_x,x + J_y,y)/2. With
J_T,T = 10⁶ and J_DC,DC = 10⁴, the stated γ_T,DC = −2 × 10³ needs
J_DC,T = 5.03 × 10⁵. The printed 5.03 × 10⁶ would make γ_T,DC = +4.5 × 10⁶, so T cells
would avoid DCs, against the text ("T cells have a small preference to adhere to
DCs"). Every other entry of Table I is consistent with its γ.

**[I] Readings of open details.**

| Detail | Reading |
|---|---|
| Persistence on extensions only (Eq. 2) or also on retractions | Both (`retraction: true`), as in the companion study. With extensions only, T cells crawl at 4.7 µm/min and move 13 µm in 10 min, far below the paper's ≈ 11 µm/min and ≈ 60 µm. With retractions they crawl at 11.2 µm/min and move 58 µm. |
| Order of copy attempts | A permutation sweep: the paper updates polarities "after all positions in the lattice have been considered", which we read as each site once per MCS. |
| A T cell that "stops" | **[C]** One whose centre moved less than 1.5 µm in Δt; it takes a random direction at μ_max. The threshold is fitted to Fig. 2A (Δt = 5 and 15 s). |
| Rod position and orientation | Uniform. Overlaps are allowed, and a site claimed by an earlier rod stays with it. |
| "Contact: at least one direct neighbor" | A face (non-diagonal) neighbour pair, as the companion paper defines it. |
| Contact sampling | Every 10 s, the interval at which positions are registered. |
| Displacement vector in Fig. 3 | Over one 10-s record, sampled every 60 s. |
| Fig. 3B pairs | Two T cells (the same cell included) within 3 µm of the same fixed location at the two times. Including the same cell gives the paper's 55° at the shortest lag. |
| Fig. 3, when to measure | The last 40 min of 3-h runs. In sparse networks the global flow takes 1–2 h to form from the random start; over the first 40 min, 1000 rods look like 3000. |
| Fig. 3, network variants | The number of T cells (3030) is kept. Only rods, DCs and μ_max change, as listed in the legend. |
| Scanning rates | Contacts that begin in the first 15 min, times 4. "Unique" counts distinct T cell–DC pairs. Fig. 4D–E is plotted against the target P. |

## Runs

[`run.sh`](run.sh) runs everything in about 2 h on four cores, using the runner
[`examples/beltman_2007.rs`](../../../crates/tissue-sim-core/examples/beltman_2007.rs)
with `--names t_cell,t_cell,dc,dc --track t --contacts t --contact-every 10 --start 400`.
[`compare.py`](compare.py) then draws the paper's curves (read off its figures,
[`data/paper.json`](data/paper.json)) next to ours and writes
[`figures/compare.md`](figures/compare.md); [`analyze.py`](analyze.py) writes Figs. 1,
2C and 5 and [`figures/summary.md`](figures/summary.md). Seeds of one condition are
averaged.

| Run | Change from the default | Length after 00:00 | Seeds | Figures |
|---|---|---|---|---|
| `default` | none | 40 min | 3 | 1, 2, 4A–C, 5 |
| `dt-5`, `dt-10`, `dt-15` | Δt = 5, 10, 15 s ([projects](../../../projects/beltman-2007-topology/)) | 40 min | 3 | 2A |
| `long-default`, `long-rods-1000`, `long-no-rods` | 3000 rods; 1000 rods, 195 DCs, μ_max = 4500; no rods, 220 DCs, μ_max = 4000 | 3 h | 3 | 3 |
| `mu-0` … `mu-5000` | μ_max = 0, 1000, …, 5000 | 15 min | 1 | 4B–C |
| `surface-8000` … `surface-24000` | target DC surface P | 15 min | 1 | 4D–E |
| `extensions-only` | `retraction: false` | 15 min | 1 | calibration |

## Results, side by side with the paper

The full table is [`figures/compare.md`](figures/compare.md).

### Fig. 1: a densely packed space

![Fig. 1](figures/fig1.png)

As in the paper, a top view of only the labelled cells looks empty, while a one-site
cross section shows the crowding: T cells, DCs and rods leave about 7% of the space to ECM (paper ~5%).

### Fig. 2: persistent on short timescales, random on long ones

![Fig. 2A, paper and TissueSim](figures/compare_fig2.png)

| Δt (s) | Displacement at 25 min, paper / here (µm) | M, paper / here (µm²/min) | Speed here (µm/min) |
|---|---|---|---|
| 5 | 19.5 / 19 | 3 / 3 | 9.4 |
| 10 | 24 / 60 | 4 / 28 | 12.6 |
| 15 | 82 / 82 | 55 / 55 | 11.7 |
| 20 | 108 / 96 | 102 / 77 | 11.2 |

![Fig. 2](figures/fig2.png)

**Reproduced:** the mean displacement is linear in √t after a few minutes, the tracks
have no preferred direction, Δt = 15–20 s gives realistic motility (M 55–77
µm²/min, persistence time ~2 min), and short update times almost stop the T cells
(Δt = 5 s: 19 µm in 25 min, M = 3, as in the paper).
**Deviation:** Δt = 10 s sits halfway (60 µm against the paper's 24): in the paper
the motility jumps between 10 and 15 s, here it rises steadily. At Δt = 20 s the
displacement is 11% below the paper's.

### Fig. 3: T cells travel in small, dynamic streams

![Fig. 3, paper and TissueSim](figures/compare_fig3.png)

| Network | Angle beyond 5 diameters, paper / here | Minimum near 1 diameter | Angle at the shortest lag | Angle at 5–14 min |
|---|---|---|---|---|
| 3000 rods | 90° / 90° | 78° / 80° | 55° / 54° | 84° / 88° |
| 1000 rods | 64° / 67° | 51° / 53° | 49° / 36° | 71° / 61° |
| no rods | 36° / 29° | 24° / 21° | 29° / 18° | 41° / 27° |

**Reproduced:** with the default network, nearby T cells move in correlated directions
and far-apart ones do not (90°), and the correlation at a fixed place fades within a few
minutes. Fewer rods give global streams: far-apart angles of 67° with 1000 rods and 29°
without rods, against the paper's 64° and 36°.
**Deviation:** in the sparse networks our flow is a little more coherent in time than
the paper's (27° against 41° at 5–14 min without rods). The paper does not say how long
its runs were; ours are measured after 2 h 20 min, when the flow has fully formed.

### Fig. 4: contact durations and scanning rates

![Fig. 4, paper and TissueSim](figures/compare_fig4.png)

| Observable | Paper | Here |
|---|---|---|
| Mean contact (all / > 1 min) | 1.3 / 1.9 min | 1.21 / 1.89 min |
| Share of contacts ≤ 10 s | 0.15 | 0.15 |
| Speed for μ_max = 0 … 6 × 10⁶ (µm/min) | 0.4, 0.6, 2.3, 4.5, 6.5, 8.8, 11.0 | 0.5, 1.1, 2.8, 5.0, 7.1, 9.1, 11.2 |
| T cells per DC per h, default (total / unique) | 1580 / 1240 | 1669 / 1302 |
| DCs per T cell per h, default (total / unique) | 75 / 59 | 80 / 62 |
| T cells per DC per h, μ_max = 0 | 120 / 20 | 120 / 30 |
| T cells per DC per h, P = 24 000 | 3230 / 2120 | 4091 / 2831 |
| DCs per T cell per h, P = 24 000 | 154 / 101 | 196 / 135 |

**Reproduced:** the contact-duration histogram (a peak of 10-s contacts, a second mode
near 80–100 s, a tail to ~5 min), its means, the speeds of the μ_max sweep, and the
scanning rates against velocity (Fig. 4B–C) within 6%. The DC surface P = 12 000 is
1.58 times a sphere's in the paper's Moore-neighbour count, and 1.58 times our digital
sphere's 7592. The text's "75 T cells in contact with a DC at each moment" for a DC
about three times a sphere's surface compares with our 69 at P = 24 000.
**Deviation:** scanning rises faster with DC surface than in the paper (×2.45 from
P = 12 000 to 24 000, paper ×2.04), so at P = 24 000 the rates are ~25% high. Here the
T cells also speed up as the DCs grow (11.2 → 13.7 µm/min, also with persistence on
extensions only), and scanning per µm travelled rises ×2.0, as in the paper. The paper
does not report T-cell speed in Fig. 4D–E.

### Fig. 5: velocity fluctuations come from the environment

![Fig. 5](figures/fig5.png)

The 3D speed fluctuates widely, 4.2–19.8 µm/min between the 5th and 95th percentiles
around a mean of 11.2 (paper 0–25 µm/min). A few 10-s steps are faster, when a squeezed
cell's centre jumps. Short series sometimes look periodic; over 240 points the
autocorrelation fades, as the paper predicts for fluctuations caused by obstacles
rather than by an internal clock.

## Investigation of the open deviations

[`investigate.sh`](investigate.sh) runs six readings of the motility rules at Δt = 5,
10, 15 and 20 s (seed 1, 25 min after 00:00) and two at a DC target surface of 24 000
(about 40 min on four cores); [`investigate.py`](investigate.py) draws them next to the
paper's Fig. 2A and prints the table. Two engine options were added for it:
`whole_site_centres` (displacements between centres rounded down to whole sites, as a
code that stores the mean position in integers would) and `on_stop: turn` (after a stop,
μ follows the paper's turning rule instead of returning to μ_max); see
[§17.3 of the mathematical model](../../mathematical-model.md#173-persistent-motility-and-stop-signals).

![Fig. 2A investigation](figures/investigate_fig2a.png)

Displacement at 25 min, motility coefficient M (µm²/min) and speed:

| Variant | Δt = 5 s | Δt = 10 s | Δt = 15 s | Δt = 20 s |
|---|---|---|---|---|
| paper | 19.5 µm, M 3 | 24 µm, M 4 | 82 µm, M 55 | 108 µm, M 102 |
| A: the projects: stop below 1.5 µm, restart at μ_max | 20 µm, M 3 (9.4 µm/min) | 60 µm, M 29 (12.5 µm/min) | 82 µm, M 55 (11.7 µm/min) | 96 µm, M 76 (11.2 µm/min) |
| B: the paper's literal rules: random sweep, no stop rule | 67 µm, M 37 (11.9 µm/min) | 75 µm, M 46 (10.7 µm/min) | 81 µm, M 54 (9.9 µm/min) | 88 µm, M 65 (9.5 µm/min) |
| C: no stop rule | 72 µm, M 42 (13.8 µm/min) | 83 µm, M 55 (12.2 µm/min) | 94 µm, M 74 (11.4 µm/min) | 102 µm, M 88 (10.9 µm/min) |
| E: no stop rule, displacements between whole-site centres | 4 µm, M 0 (0.8 µm/min) | 29 µm, M 8 (4.0 µm/min) | 67 µm, M 37 (8.2 µm/min) | 87 µm, M 64 (9.4 µm/min) |
| F: stop below 1.5 µm, μ from the turning rule | 2 µm, M 0 (1.8 µm/min) | 16 µm, M 3 (3.3 µm/min) | 57 µm, M 28 (7.3 µm/min) | 84 µm, M 59 (9.2 µm/min) |
| G: whole-site centres, restart at μ_max on a zero displacement | 23 µm, M 4 (8.4 µm/min) | 51 µm, M 21 (9.6 µm/min) | 74 µm, M 45 (9.9 µm/min) | 88 µm, M 65 (10.0 µm/min) |

* **The shortfall at Δt = 20 s comes from the stop rule.** The rule [C] was fitted to
  Δt = 5 and 15 s. At 20 s it still fires for T cells that were blocked for the whole
  period and sends them off in a random direction at full μ_max, which shortens their
  persistence. Without it (C) the default model gives 102 µm and M = 88 (paper 108 and
  102) at the same speed. But without it, T cells at Δt = 5 and 10 s keep crawling
  (72 and 83 µm), where the paper's barely move (19.5 and 24 µm).
* **The paper's literal rules give no jump.** A random sweep without a stop rule (B)
  rises smoothly from 67 to 88 µm and slows the T cells (9.5 µm/min at 20 s, paper
  11.0 in its Fig. 4B).
* **A noise floor in the displacement gives a jump, in the wrong place.** With
  whole-site centres (E), cells at Δt = 5 s stop (4 µm), cells at 10 s nearly match
  the paper (29 µm against 24), and motion recovers from 15 s on, but too little
  (67 and 87 µm against 82 and 108). Taking μ from the turning rule after a stop (F)
  does the same, more strongly. Restarting at μ_max only when the whole-site
  displacement is zero (G) undoes the stall at 10 s. Each reading moves the error
  from one Δt to another.
* **The model has a single state.** The paper's jump looks like a switch between a
  stalled and a moving crowd. In a one-off check (an engine modified to start every T
  cell at μ = 0.05 μ_max, without the stop rule; not in the scripts), cells at Δt = 10
  and 15 s recovered within minutes (81 and 91 µm at 25 min). There is no stalled state
  for short update times to fall into, so the jump needs something in the authors'
  code that the paper does not describe.
* **The speed-up with large DCs (Fig. 4D–E) is not caused by the stop rule.** At
  P = 24 000, T cells run at 13.7 µm/min with it and 13.5 without, and the DCs scan 2831
  and 2794 different T cells per hour (paper 2120).

The projects keep the stop rule: it is the only reading that matches the paper at both
Δt = 5 and 15 s and the speeds of Fig. 4B, and its cost at Δt = 20 s is now measured.

## Summary

| Result | Paper | Here | |
|---|---|---|---|
| Random walk on long timescales, persistence time ~2 min | yes | yes | ✓ |
| M at Δt = 5, 10, 15, 20 s (µm²/min) | 3, 4, 55, 102 | 3, 28, 55, 77 | Δt = 10 s and 20 s off |
| Far-apart angle, 3000 / 1000 / 0 rods | 90° / 64° / 36° | 90° / 67° / 29° | ✓ |
| Mean contact (all / > 1 min) | 1.3 / 1.9 min | 1.21 / 1.89 min | ✓ |
| Scan rates against velocity (Fig. 4B–C) | 1580 (1240) / 75 (59) per h | 1669 (1302) / 80 (62) per h | ✓ |
| Scan rates against DC surface (Fig. 4D–E) | linear, ×2.04 to P = 24 000 | ×2.45, T cells speed up | ~25% high at P = 24 000 |
| Velocity fluctuations without periodicity | yes | yes | ✓ |

Open deviations: the jump of motility between Δt = 10 and 15 s (Fig. 2A), a 25% lower
M at Δt = 20 s, and the T-cell speed-up with DC surface behind Fig. 4D–E. The
investigation above traces the second to the fitted stop rule, rules the stop rule out
for the third, and finds no reading of the rules that gives the first.
