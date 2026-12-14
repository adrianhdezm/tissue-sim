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
(the same authors, also 2007). The engine blocks of that study cover this model
completely: `frozen` types, `initialization.scatter`, and `persistence`. This model
has no dendrites and no antigen, and adds a surface constraint on the DCs
([§17 of the mathematical model](../../mathematical-model.md#17-immune-cells-frozen-types-scattered-cells-persistence-and-dendrites-beltman-et-al-2007)).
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
persistence μ_max = 6000, ρ = 3, Δt = 20 s. Measurements start at 400 MCS, the
paper's 00:00.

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
| Persistence on extensions only (Eq. 2) or also on retractions | Both (`retraction: true`), as in the companion study. With extensions only, T cells crawl at 3.8 µm/min and move 20 µm in 10 min. With retractions, they crawl at 9.5 µm/min and move 53 µm in 10 min, against the paper's ≈ 60 µm in Fig. 2A. |
| Rod position and orientation | Uniform. Overlaps are allowed, and a site claimed by an earlier rod stays with it. |
| "Contact: at least one direct neighbor" | A face (non-diagonal) neighbour pair, as the companion paper defines it. Over all 26 neighbours, a DC touches 39 T cells instead of 35. |
| Contact sampling | Every 10 s, the interval at which positions are registered. |
| Displacement vector in Fig. 3 | Over the last 60 s (6 records). |
| Fig. 3B pairs | Two different T cells within 3 µm of the same fixed location (a T cell's position at 00:00), with their displacement vectors compared. |
| Fig. 3, network variants | The number of T cells (3030) is kept. Only rods, DCs and μ_max change, as listed in the legend. |
| Scanning rates | Contacts that start in, or are present at the start of, the first 15 min, times 4. "Unique" counts distinct T cell–DC pairs. |

## Runs

[`run.sh`](run.sh) runs everything in about 30 min on four cores, using
the runner [`examples/beltman_2007.rs`](../../../crates/tissue-sim-core/examples/beltman_2007.rs)
with `--names t_cell,t_cell,dc,dc --track t --contacts t --contact-every 10 --start 400`.
[`analyze.py`](analyze.py) then writes the figures, `data/` and
[`figures/summary.md`](figures/summary.md).

| Run | Change from the default | Length after 00:00 | Figures |
|---|---|---|---|
| `default` | none | 40 min | 1, 2, 3 (green), 4A, 5 |
| `dt-5`, `dt-10`, `dt-15` | Δt = 5, 10, 15 s ([projects](../../../projects/beltman-2007-topology/)) | 40 min | 2A |
| `rods-1000` | 1000 rods, 195 DCs, μ_max = 4500 | 40 min | 3 (red) |
| `no-rods` | no rods, 220 DCs, μ_max = 4000 | 40 min | 3 (blue) |
| `mu-0` … `mu-5000` | μ_max = 0, 1000, …, 5000 | 15 min | 4B–C |
| `surface-6000` … `surface-30000` | target DC surface P | 15 min | 4D–E |
| `extensions-only` | `retraction: false` | 15 min | calibration |

## Results

### Fig. 1: a densely packed space

![Fig. 1](figures/fig1.png)

As in the paper, a top view of only the labelled cells looks empty. A one-site cross
section shows the crowding: 44% T cells, 32% DCs, 17% RN and 7% ECM (paper: ~5% ECM).

### Fig. 2: persistent on short timescales, random on long ones

![Fig. 2](figures/fig2.png)

| Δt (s) | Mean speed (µm/min) | M (µm²/min) | Paper M |
|---|---|---|---|
| 5 | 11.9 | 37 | ≈ 3 |
| 10 | 10.7 | 46 | ≈ 4 |
| 15 | 9.9 | 55 | ≈ 55 |
| 20 | 9.4 | 65 | ≈ 102 |

M is the slope of the mean square displacement between 10 and 25 min, divided by 6.
**Reproduced:** the mean displacement is linear in √t after a few minutes, the
tracks show no preferred direction (Fig. 2C), and Δt = 15–20 s gives the paper's
"realistic" M of 50–100 µm²/min with a persistence time of ~2 min (1.7–2.2 min).
**Deviation:** in the paper, short update times almost stop the T cells (M ≈ 3–4 at
Δt = 5–10 s). Here they lower M only gradually (37 and 46). The paper's M also rises
more steeply from Δt = 15 to 20 s (55 → 102, ours 55 → 65). The Δt = 20 s curve
reaches 88 µm at √t = 5, against the paper's ≈ 105. A 5-s displacement of a
150-µm³ cell is close to lattice noise, so the result depends on how the
centre-of-mass displacement and the μ update treat noise. The paper does not
specify this, and our extension-and-retraction reading may make the cells less
sensitive to it.

### Fig. 3: T cells travel in small, dynamic streams

![Fig. 3](figures/fig3.png)

| Run | Angle at ~1 diameter | Angle beyond 5 diameters | Angle within 2 min | Angle after 15 min |
|---|---|---|---|---|
| 3000 rods (default) | 78–82° | 90° (paper ≈ 90°) | 63–71° | 87° |
| 1000 rods | 72–78° | 90° (paper ≈ 65°) | 60–67° | 87° |
| no rods | 44–51° | 65° (paper ≈ 38°) | 41–48° | 75° |

**Reproduced:** with the default network, nearby T cells move in correlated
directions while far-apart ones do not (90°). The correlation in time at a fixed
place fades within a few minutes. Without the network, the streams become global,
both in space and in time.
**Deviation:** the global streams are weaker than in the paper (65° far apart without
rods, against ≈ 38°), and 1000 rods behave like 3000 rather than halfway
(paper ≈ 65°). Global alignment builds up over time and depends on the start; our
runs measure 40 min after a 400-s start.

### Fig. 4: contact durations and scanning rates

![Fig. 4](figures/fig4.png)

**Contacts (Fig. 4A).** The distribution has the paper's shape: a peak of very brief
contacts, a second mode near 100 s and a tail to ~10 min. The mean is 1.45 min
(paper 1.3), and 2.1 min for contacts over 1 min (paper 1.9).

**Scanning rates (Fig. 4B–E).** As in the paper, rates rise almost linearly with T-cell
velocity and with DC surface. At the default (9.5 µm/min, P = 12 000), a DC scans
1530 T cells per hour, 1220 of them unique, and a T cell scans 73 DCs per hour, 59
unique. These match the paper's Fig. 4B–C at its top velocity (≈ 1550/1250 and ≈ 75/60).
The text quotes 3000 (2000 unique) and 150 (100 unique), with 75 T cells touching a
DC at a time. Here a DC touches 35 T cells at a time, and T cells cover 43% of its
surface (paper ~40%). The text describes DCs with a surface "approximately threefold
larger than a spherical cell". With target P = 24 000, a DC touches 67 T cells at a
time and scans 3780 per hour (2580 unique), so the text's numbers seem to come from
such a larger surface rather than from P = 12 000.

### Fig. 5: velocity fluctuations come from the environment

![Fig. 5](figures/fig5.png)

The 3D speed fluctuates widely: 3.3–16.9 µm/min between the 5th and 95th percentiles,
around a mean of 9.4. A few 10-s steps exceed the paper's 25 µm/min, when a squeezed
cell's centre jumps. Autocorrelations of the first 64 points sometimes show apparent
periodicity at 2–3 min. Over all 240 points it fades, as the paper predicts for
fluctuations caused by obstacles rather than by an internal clock.

## Summary

| Observable | Paper | Here |
|---|---|---|
| Speed / M at Δt = 20 s | ~10 µm/min / 102 µm²/min | 9.4 µm/min / 65 µm²/min |
| M at Δt = 5, 10, 15 s | ≈ 3, 4, 55 | 37, 46, 55 |
| Streams far apart, 3000 / 1000 / 0 rods | 90° / 65° / 38° | 90° / 90° / 65° |
| Mean contact (all / > 1 min) | 1.3 / 1.9 min | 1.45 / 2.1 min |
| Scan rate at top velocity, Fig. 4B–C | ≈ 1550 (1250) / ≈ 75 (60) per h | 1530 (1220) / 73 (59) per h |
| Fraction of DC surface on T cells | ~40% | 43% |
| Velocity fluctuations | 0–25 µm/min, no periodicity in long series | 3–17 µm/min (5–95%), no periodicity in long series |

Open deviations: the sharp drop of motility at short Δt (Fig. 2A), the strength of
global streams in sparse networks (Fig. 3), and the scanning numbers quoted in the
text, which match a DC surface twice the default.
