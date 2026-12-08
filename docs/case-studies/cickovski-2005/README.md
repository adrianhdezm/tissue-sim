# Case study: Cickovski et al. (2005), the 3D avian limb

The verification simulation of CompuCell3D, from T. M. Cickovski, C. Huang,
R. Chaturvedi, T. Glimm, H. G. E. Hentschel, M. S. Alber, J. A. Glazier, S. A. Newman &
J. A. Izaguirre, *A framework for three-dimensional simulation of morphogenesis*,
IEEE/ACM TCBB **2**, 273 (2005), §6 and Figs. 6–10. It extends the 2D model of
[Izaguirre et al. (2004)](../izaguirre-2004/) to three dimensions. It adds an apical
zone held by an FGF gradient, a two-way cell-type map, and domain growth triggered by
cell density instead of a fixed rate.

Projects, in [`projects/cickovski-2005/`](../../../projects/cickovski-2005/):

| Project | Lattice, cells | Purpose |
|---|---|---|
| [`cickovski-2005-limb-3d.yaml`](../../../projects/cickovski-2005/cickovski-2005-limb-3d.yaml) | 71 × 36 × 211, 1491 → ≈ 2200 | The 3D limb with the apical zone |
| [`cickovski-2005-limb-3d-no-apical-zone.yaml`](../../../projects/cickovski-2005/cickovski-2005-limb-3d-no-apical-zone.yaml) | same | The same without the apical zone |
| [`cickovski-2005-limb-2d.yaml`](../../../projects/cickovski-2005/cickovski-2005-limb-2d.yaml) | 71 × 211, 166 → ≈ 310 | The 2D counterpart (the x–z plane) |
| [`cickovski-2005-limb-2d-no-apical-zone.yaml`](../../../projects/cickovski-2005/cickovski-2005-limb-2d-no-apical-zone.yaml) | same | The 2D counterpart without the apical zone |

Every value in the projects carries a tag:

* **[P]**: published in the paper;
* **[2004]**: taken from the 2D model the paper extends;
* **[C]**: chosen here;
* **[2D]**: changed for the 2D counterpart.

## Run it

```bash
# One 3D run (about 3.5 minutes on one core): morphogenesis.csv, slices, cross-sections
tissue-sim run projects/cickovski-2005/cickovski-2005-limb-3d.yaml --output results/limb3d

# The connectivity table of the paper's Fig. 7 claim, for any of the four projects and seeds
cargo run --release -p tissue-sim-core --example cickovski_2005 -- \
    projects/cickovski-2005/cickovski-2005-limb-3d.yaml 250 4250 1
```

The 2D projects run in about 4 s each. The 3D lattice has 539,316 sites, within the
web app's limit of 128³ = 2,097,152 sites (the limit is on the count, not on each axis),
so all four projects also run in the web app (New project → Import). There the three
slices and the 3D view show the 3D runs.

## What the paper gives and what it does not

§6 describes mechanisms in detail and gives almost no numbers. Of the numbers it does
give, two are inconsistent with each other.

| Item | Paper | Here |
|---|---|---|
| Cell types | NonCondensing, Condensing (Fig. 8) | `cell_types: [non_condensing, condensing]` **[P]** |
| Type map | Both ways: condense where the activator is above threshold outside the apical zone; revert where it falls (Fig. 8) | Two transitions **[P]**, threshold 1.27 **[2004]** |
| FGF | Eq. 10: 1 at the tip, F_t at the apical zone's proximal edge, 0.1 proximally; F_t not given | Prescribed gradient, F_t = 0.5 at 20 sites **[C]** |
| Apical zone | No RD and no condensation in it; it moves with the tip; size not given | 20 sites **[C]** |
| RD | Eq. 1, a modified Hentschel et al. system with cubic terms; coefficients not given | Schnakenberg with the 2004 coefficients **[2004]**, the same as the 2004 case study |
| TGF-β → fibronectin | Secretion above a TGF-β threshold; rate not given | Condensing cells secrete (the activator stands in for TGF-β), 0.005 per MCS **[2004]** |
| Haptotaxis | Only condensing cells | μ = 25 for condensing cells **[P]**/**[2004]** |
| Growth | Eq. 11: when the density in a "range box" at the tip exceeds a "threshold (percentage)", the domain grows by n rows, then mitosis pauses for a "delay"; none of the four values is given | `density_trigger {0.6, 10, 5, 20}` **[C]** |
| Mitosis | Rates "from [54]"; division plane random ("we use the former") | Doubling 1000 MCS for non-condensing cells **[C]**; `random_plane` **[P]** |
| Target volume | 120 sites | 120 **[P]** |
| Lattice | Not given for the limb; the §5.3 benchmark uses 71 × 36 × 211 | 71 × 36 × 211 **[P]** (from §5.3) |
| Initial condition | Cells fill the first third of the grid (Fig. 6a) | 1491 cells of 120 sites in 71 × 36 × 70 **[P]**/**[C]** |
| J, T, λ | Not given | J and T scaled from 2004 by 3/5 and 4/7 for 18 bonds per site **[C]**, λ = 2 **[C]** |
| Run | 4,250 MCS; snapshots at 0, 2250, 3250, 4250 (Fig. 10a) | Same **[P]** |

**Inconsistency.** §6 says 8 cells grow to 13,902 cells at a target volume of 120 sites:
13,902 × 120 = 1.67 M sites, three times the 539,316 sites of the §5.3 field. Either
the limb used a larger lattice than the benchmark, or the cells were well below target
volume. Here the lattice is the benchmark's, and the cell count is bounded by it: about
2,200 cells at 4,250 MCS.

**Not modelled.** The paper's eq. 1 RD system and its TGF-β field are replaced by the
2004 Schnakenberg system, whose activator also drives secretion. The 2004 case study
documents why its published threshold (0.75) cannot be used and why 1.27 is.

## The Fig. 7 claim

> In 2D without the Apical Zone, the noncondensing zone becomes disconnected, and one
> part of the limb always grows faster than the rest... In our 3D simulation, the
> noncondensing zone remains connected, with or without the Apical Zone.

### Observable

The example
[`examples/cickovski_2005.rs`](../../../crates/tissue-sim-core/examples/cickovski_2005.rs)
measures it with `SimulationSnapshot::type_components`. That method returns the
face-connected components of a set of cell types, without periodic wrapping. Every
250 MCS it reports:

* **zone parts**: the components (≥ 1 % of the zone) of the non-condensing zone. The
  zone is every site of the current domain not occupied by a condensing cell
  (non-condensing cells and the medium between them).
* **parts at the tip**: the same in the last 20 sites of the domain, where a
  condensation that reaches the tip splits the growing front;
* **condensations**: the condensing components (≥ 2 % of the condensing sites).

### Results

Seeds 1–5 in 2D and seeds 1–3 in 3D, sampled every 250 MCS to 4,250 MCS. Late samples
are those at t ≥ 2000 MCS, after condensation starts (10 per seed). The tables are in
[`data/`](data).

| Project | Seeds | Whole zone: max parts | Tip split (late samples) | Max parts at the tip | Condensations at 4250 |
|---|---|---|---|---|---|
| 2D, apical zone | 1–5 | 1 | 0 of 50 | 1 | 5–8 |
| 2D, no apical zone | 1–5 | 1 | **14 of 50** (every seed) | 2–4 | 5–6 |
| 3D, apical zone | 1–3 | 1 | 0 of 30 | 1 | 4 |
| 3D, no apical zone | 1–3 | 1 | **0 of 30** | 1 | 4–6 |

* **3D: reproduced.** The non-condensing zone stays in one piece at every sample on
  every seed, with or without the apical zone, both as a whole and at the tip.
  Condensations are slabs that span the 36-site y extent but never the full cross
  section, so the zone stays connected around them.
* **2D: partly reproduced.** Only without the apical zone do the condensations reach the
  distal edge, and there they cut the growing front into two to four strips (every
  seed, from about 3,500 MCS). With the apical zone, the front never splits. The
  stronger form of the claim, that the zone as a whole disconnects, does not occur:
  the condensations do not join across the limb. The strips are still joined behind
  the front. The paper's "one part grows faster" cannot occur either, because the
  domain here grows as a whole: growth is triggered by the density at the tip, not by
  each part.

![2D without the apical zone, seed 4, 4250 MCS](figures/2d-no-apical-zone_t4250_seed4.png)
![2D with the apical zone, seed 4, 4250 MCS](figures/2d_t4250_seed4.png)

*Seed 4 at 4250 MCS, proximal end at the bottom. Left: without the apical zone the
condensations (light) reach the tip and split it into three strips. Right: with it they
stop about 20 sites short.*

![3D, x–z slice](figures/3d_xz_t4250_seed1.png)
![3D, y–z slice](figures/3d_yz_t4250_seed1.png)

*3D, seed 1, 4250 MCS, proximal end at the top: the x–z slice (left) shows two
elements, then three more distally; the y–z slice (right) shows that the
condensations are slabs across y.* The CLI figures
[`3d_slices_seed1.svg`](figures/3d_slices_seed1.svg),
[`3d_cross_sections_seed1.svg`](figures/3d_cross_sections_seed1.svg) and
[`3d_morphogenesis_seed1.svg`](figures/3d_morphogenesis_seed1.svg) show the same run
at the paper's snapshot times.

### Skeletal pattern

As in 2004, the γ bands give fewer elements proximally than distally: in the x–z
slice and in the 2D runs, two elements, then three more distally. A single proximal element
(Fig. 10's humerus) does not form, for the reason the 2004 case study gives.

## Runtime

| | Paper (§6) | Here |
|---|---|---|
| Run | 4,250 MCS | 4,250 MCS, 71 × 36 × 211, 1 attempt per site per MCS |
| Wall time | 7 h 1 min 13 s = 25,273 s | **216 s** (CLI, one core, figures and snapshots included) |
| Throughput | ≈ 0.09 M attempts/s *if* the limb used the §5.3 lattice | 10.7 M attempts/s (15 M/s before condensation starts) |
| Hardware | 2.4 GHz Xeon (2005) | one core of a cloud container (2026) |

The ratio, about 117×, mixes hardware, compiler and algorithm, and the paper's lattice is
uncertain (see the inconsistency above). It says that this case study is cheap to run,
not that one code is faster than the other. The metadata of the timed run is in
[`data/metadata_3d_seed1.json`](data/metadata_3d_seed1.json): throughput, the neighbour
lookup and its memory (5.7 MB).

## Files

| File | Content |
|---|---|
| `data/connectivity_{2d,2d-no-apical-zone}_seed{1..5}.md` | Output of the example, 2D. The wall clock column varies between machines. |
| `data/connectivity_{3d,3d-no-apical-zone}_seed{1,2,3}.md` | Output of the example, 3D. Seeds 2 and 3 ran four at a time. |
| `data/morphogenesis_3d_seed1.csv`, `data/metadata_3d_seed1.json` | `tissue-sim run` of the 3D project, seed 1 |
| `figures/3d_*_seed1.*` | Figures and slices from that run, unedited |
| `figures/2d*_t4250_seed4.png` | `tissue-sim run ... --seed 4`, `snapshots/t04250_raw.png` |
