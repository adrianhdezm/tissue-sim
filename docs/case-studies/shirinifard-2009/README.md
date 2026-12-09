# Case study: Shirinifard et al. (2009), a vascular tumour with and without angiogenesis

A. Shirinifard, J. S. Gens, B. L. Zaitlen, N. J. Popławski, M. Swat & J. A. Glazier,
*3D multi-cell simulation of tumor growth and angiogenesis*, PLoS ONE **4**(10): e7190
(2009), doi:10.1371/journal.pone.0007190.

One tumour cell grows in a 0.9 mm cube of host tissue fed with oxygen by a
pre-existing capillary network. Tumour cells grow with the oxygen they find, turn
hypoxic below 5 mmHg and necrotic below 1 mmHg, and necrotic cells shrink and
disappear. With angiogenesis, hypoxic cells secrete the long VEGF-A isoform, and
neovascular cells grow, divide and migrate up its gradient into the tumour.

The paper's supplement *Code S1* holds the authors' CompuCell3D 3.3.1 model. It is
vendored in [`source/`](source/) (CC BY), and both projects convert it value by value:

| Project | Stage | Fields | Length |
|---|---|---|---|
| [`shirinifard-2009-no-angiogenesis.yaml`](../../../projects/shirinifard-2009/shirinifard-2009-no-angiogenesis.yaml) | A: no angiogenesis | oxygen, short VEGF-A | 30 days |
| [`shirinifard-2009-angiogenesis.yaml`](../../../projects/shirinifard-2009/shirinifard-2009-angiogenesis.yaml) | B: angiogenesis | oxygen, short and long VEGF-A | 75 days |

Two variants of stage B, in [`variants/`](variants/), support the discussion below:
Code S1 exactly as written (`B-code`), and stage B with the contact inhibition of
neovascular growth as the paper's Methods state it, with its one unstated threshold
fitted to the paper's Fig. 3D (`Bp`): the run that reproduces stage B to day 30. A run of Code S1 in
CompuCell3D 4.10 itself, in [`compucell3d-check/`](compucell3d-check/), checks the vessel
walls.

Both start from the PIF of Code S1 on a 180³ lattice (5.8 M sites of 125 µm³):
one normal tumour cell of 26 sites at the centre, 1620 vascular cells and 54 inactive
neovascular cells. 1000 MCS are one day [P]. Every value in the projects carries a
tag: **[P]** published, **[R]** read from Code S1, **[S]** read in the CompuCell3D
source, **[C]** chosen here. The
[plan](../../plans/cell-death-and-tumour-growth.md) (§2) lists the model value by
value, and its §2.7 lists the CompuCell3D semantics read in the source.

## Run it

The case study needs the CLI-sized lattice (5.8 M sites; the web app stops at 128³).

```bash
# A run of the project with the CLI: biology.csv, measurements, snapshots
tissue-sim run projects/shirinifard-2009/shirinifard-2009-no-angiogenesis.yaml --output results/stage-a
```

The runs of this page use the case study's example, which adds the tumour's shape
and the normal-cell layer to the observables and writes a full-state checkpoint every
1000 MCS. Run again with the same arguments, it resumes from the last checkpoint and
continues bit for bit.

```bash
cargo build --release -p tissue-sim-core --example shirinifard_2009
E=target/release/examples/shirinifard_2009
P=projects/shirinifard-2009
V=docs/case-studies/shirinifard-2009/variants
# run PROJECT OUT_DIR [UNTIL_MCS] [EVERY_MCS] [SEED]
$E run $P/shirinifard-2009-no-angiogenesis.yaml runs/A-seed1 75000 100 1
$E run $P/shirinifard-2009-no-angiogenesis.yaml runs/A-seed2 30000 100 2
$E run $P/shirinifard-2009-no-angiogenesis.yaml runs/A-seed3 30000 100 3
$E run $V/shirinifard-2009-angiogenesis-code-s1.yaml runs/B-code 30000 100 1
$E run $P/shirinifard-2009-angiogenesis.yaml runs/B 75000 100 1
$E run $V/shirinifard-2009-angiogenesis-paper-contact.yaml runs/Bp-seed1 75000 100 1
$E run $V/shirinifard-2009-angiogenesis-paper-contact.yaml runs/Bp-seed2 40000 100 2
$E run $V/shirinifard-2009-angiogenesis-paper-contact.yaml runs/Bp-seed3 40000 100 3
# The same variant with another limit for active cells (and 17 faces more for inactive ones)
for a in 90 110 120; do
  sed -e "s/below: 100.0/below: $a.0/" -e "s/below: 117.0/below: $((a + 17)).0/" \
      -e "s#\.\./\.\./\.\./\.\./projects#$PWD/projects#" \
      $V/shirinifard-2009-angiogenesis-paper-contact.yaml > runs/bp$a.yaml
done
$E run runs/bp90.yaml runs/Bp90-seed1 33000 100 1
$E run runs/bp90.yaml runs/Bp90-seed2 20000 100 2
$E run runs/bp90.yaml runs/Bp90-seed3 20000 100 3
$E run runs/bp110.yaml runs/Bp110 40000 100 1
$E run runs/bp120.yaml runs/Bp120 30000 100 1
```

```bash
# The figures and figures/summary.md of this page
python3 docs/case-studies/shirinifard-2009/plot.py docs/case-studies/shirinifard-2009/figures \
    A-seed1=runs/A-seed1 A-seed2=runs/A-seed2 A-seed3=runs/A-seed3 B-code=runs/B-code B=runs/B \
    Bp90-seed1=runs/Bp90-seed1 Bp90-seed2=runs/Bp90-seed2 Bp90-seed3=runs/Bp90-seed3 \
    Bp-seed1=runs/Bp-seed1 Bp-seed2=runs/Bp-seed2 Bp-seed3=runs/Bp-seed3 Bp110=runs/Bp110 Bp120=runs/Bp120
```

Other subcommands: `calibrate PROJECT SNAPSHOT.tsnap MCS O_MAX...` runs the oxygen
calibration below, and `probe CHECKPOINT FIELD TYPE` lists each cell of a type with its
area, the field over its sites and the faces it shares with endothelial cells.

## From Code S1 to the projects

Code S1 is converted value by value: lattice, neighbourhoods, contact energies, the
per-type volume and surface constraints and temperatures, the three fields with their
solvers, the growth, hypoxia, necrosis and division rules of the Python steppables,
the elastic links and the chemotaxis. Where Code S1 relies on a CompuCell3D behaviour,
the behaviour is the one read in the CompuCell3D source (3.6.2; the 3.3.1 of the paper
is not in the public history) and the engine follows it:

| CompuCell3D | Here |
|---|---|
| `KernelDiffusionSolver`: fixed values, secretion and uptake per voxel; diffusion on a coarse grid (factor 3) that reads each block's corner voxel and writes the whole block; a kernel truncated to the 35 (oxygen) or 10 (VEGF-A) smallest coarse distances | `solver: kernel` with the same steps |
| `FlexibleDiffusionSolverFE` with `ExtraTimesPerMC` 1 | `solver: explicit`, 2 steps per MCS |
| `CellMotility`: the smaller of the two cells' motilities, the cell's own against the medium | `temperature_by_type` |
| `SurfaceTracker`, `NeighborTracker`: face neighbours | `surface_constraint.neighbor_order: 1`; the contact limit of growth counts shared faces |
| `Chemotaxis`, algorithm `merks`, `ChemotactTowards`, `SaturationCoef` | `chemotaxis`, with the same choice of which of the two cells' rule applies |
| `PlasticityTracker` and `PlasticityEnergy` | `links`, formed between face neighbours at t = 0 and lost for good beyond `max_length`, as the paper describes them (`update: fixed`); the 3.6.2–4.10 tracker relinks a cell to the cells it touches each time it loses a site (`update: compucell3d`, not used: item 7) |
| `MitosisPlugin`: a breadth-first search from the site that crossed the doubling volume | `division_method: breadth_first`, from a random boundary site, at the end of the MCS |
| Necrotic cells: target volume −0.5 per MCS with no floor, λ_S = 0 | `death: {necrotic: {shrink_per_mcs: 0.5}}`, `lambda_by_type.necrotic: 0` |

## Where this differs from Code S1, and why

1. **Oxygen uptake of the host tissue.** With Code S1's maxima (0.8 in the tissue, 24
   in tumour cells) the tissue's mean pO₂ settles at about 10 mmHg when the field
   starts at 20 mmHg, and at about 2.5 mmHg when it starts at 0. The uptake law
   min(0.99 P, max) supports both states. The paper's Methods give a rule instead of a
   value: "we set O_max^tissue so the average P of the tissue reaches an asymptotic
   value of 20 mmHg", with O_max^tumour = 30 O_max^tissue. Applied on this lattice,
   from the initial 20 mmHg of the file that the XML names in a comment
   (`oxygen_180x180x180_20.txt`), the rule gives **O_max^tissue = 0.7** and
   O_max^tumour = 21:

   | O_max^tissue | Tissue pO₂ at 3, 4.5 and 6 days (mmHg) |
   |---|---|
   | 0.60 | 30.6, 30.4, 29.0 |
   | 0.66 | 23.6, 23.5, 23.7 |
   | 0.72 | 18.7, 17.5, 17.4 |
   | 0.80 (Code S1) | 10.2, 9.9, 10.0 |

   (Each run starts from the state at day 2 of a pilot run, with one tumour cell, and
   runs 6 more days; interpolation gives 20 mmHg at 0.695.) In the runs below the
   tissue is back at 20 mmHg by day 2, after a start-up dip, and falls to 17 mmHg as
   the tumour grows.
2. **Activation of inactive neovascular cells (stage B).** The paper: "above a
   threshold value V₀ of V inactive neovascular cells switch irreversibly into active
   neovascular cells", V₀ = 0.5, and hypoxic cells' VEGF-A "activates the nearest
   inactive neovascular cells a few hours later". Code S1 has no such switch: an
   inactive cell turns active only by dividing, at a volume of 80, and grows only
   while it shares fewer than 70 faces with other endothelial cells. Run as in the
   code (`B-code` below), the 54 inactive cells stay at 36–45 sites and share 60–107
   faces with their neighbours, and none activates in 30 days (the first hypoxic cell
   appears on day 9.3). Stage B therefore adds the paper's switch as a field
   transition (`inactive_neovascular → active_neovascular` above V = 0.5) [P].
3. **Division at the end of the MCS.** CompuCell3D divides a cell inside the MCS,
   right after the copy that took it past the doubling volume. Here every structural
   change happens between MCS, so a cell divides at the end of the MCS in which it
   crossed the volume.
4. **Centres of mass across periodic edges.** CompuCell3D 3.3.1 sums raw coordinates,
   so a cell that straddles an edge has its centre in the middle of the lattice. Here
   centres are unwrapped (minimum image). The tumour never reaches an edge; vessels
   that cross one do.
5. **Kernel truncation.** Kept as in CompuCell3D: with a kernel of 35 shells on the
   coarse grid, oxygen spreads at most about 19 sites per MCS, so the effective
   diffusion is far below the nominal D = 3440 sites²/MCS and the field takes about
   3000 MCS (3 days) to settle. This is why the start-up matters (item 1).
6. **Necrotic motility** reads `` `100 `` in the XML (a stray backtick) and is read as 100.
7. **Links formed once.** CompuCell3D's `PlasticityTracker` (3.6.2 and 4.10; 3.3.1 is
   not public) clears a cell's links each time it loses a site and relinks it to the
   linked cells it touches then. The paper describes springs between vascular cells that
   are lost when stretched beyond l_max, and the projects form them once
   (`links.update: fixed`). Code S1's XML, run in CompuCell3D 4.10
   ([`compucell3d-check/`](compucell3d-check/)), shows why: with the tracker the vessel
   network of the PIF breaks into about 130 pieces within 250 MCS, in CompuCell3D and in
   TissueSim with `update: compucell3d` alike, while the paper's vessels stay whole for
   75 days. Without links, or with links formed once, the network stays whole.
8. **Contact limits of neovascular growth** are Code S1's in both projects (70 faces
   for inactive, 50 for active cells, counting vascular and inactive neovascular
   neighbours). Two things set them apart from the paper's Methods, which count
   "vascular, inactive neovascular and active neovascular" neighbours and give no
   threshold: Code S1 sums types 5, 6 and 7, and there is no type 7 (active neovascular
   cells are type 4), so active neighbours never count; and the limits were set on the
   PIF, whose endothelial cells share a median of 46 faces, while the walls compact to
   86–88 within the first days, here and in CompuCell3D (to 100 there with the
   tracker). The variant `Bp` counts active neighbours as the paper says and fits the
   limit for active cells to the paper's Fig. 3D: 100 faces (stage B below).

## Stage A: without angiogenesis

Three seeds for 30 days, seed 1 continued to 75 days. Figures:
[cells](figures/cells.png), [shape](figures/shape.png), slices
([seed 1](figures/slices_A-seed1.png), [seed 2](figures/slices_A-seed2.png),
[seed 3](figures/slices_A-seed3.png)); every number is in
[summary.md](figures/summary.md) and the observables in [`data/`](data/).

![Cells against time](figures/cells.png)

| Paper (§2.6 of the plan) | Here (seeds 1–3) | |
|---|---|---|
| Growth exponential for the first 10 days, then slow | Exponential, doubling every 0.97 days, until day 10.5; then a plateau of 870–1110 live cells | ✓ |
| Hypoxic domains on day 8 | First hypoxic cells on day 9.3–9.4 | ≈ (1.3 days late) |
| Live cells (Fig. 3A): ≈ 850 on day 10, 900–1000 to day 25, then a linear rise to ≈ 1900 on day 40 and ≈ 3000 on day 75 | 540–585 on day 10, 890–990 from day 15 to day 25; 900–1110 on day 30 and 870–900 to day 75 (seed 1) | ✓ to day 25, ✗ after |
| Normal and hypoxic cells (Fig. 3B, C): ≈ 500 normal; ≈ 400 hypoxic on day 10, 300–350 to day 25 | 500–690 normal and 300–440 hypoxic from day 15 to day 30 | ✓ |
| Necrosis 12 h after hypoxia | Day 10.6–10.8, 1.3–1.4 days after hypoxia | ≈ (later) |
| Maximum diameter ≈ 200 µm from day 10 to day 25 (Fig. 1B) | Extent along the longest axis 190–250 µm and along the shortest 170–205 µm from day 10 to day 25 | ✓ |
| Normal cells in a layer at most 75 µm thick near the vessels, none far from them | Normal cells form the rim on the vessels' side (slices); 95 % of normal-cell sites lie within 80–140 µm of an endothelial site | ≈ (thicker) |
| Cylinder of ≈ 200 µm × 300 µm on day 30, growing along the nearest vessel (Fig. 1C) | 184–199 µm × 232–263 µm on day 30 (radius-of-gyration ratio 1.1–1.5), elongated in two of three seeds; seed 1 returns to a sphere (213 × 214 µm on day 75) | partial |
| Vessels rupture on day 31 | No link broke in 75 days | ✗ |

What is reproduced is the avascular regime of the paper: exponential growth until
diffusion limits the oxygen supply, a hypoxic core with necrotic cells at its centre,
a viable rim on the vessels' side, and a tumour that stops at about 200 µm across. The
onsets come a day late, and the late-stage behaviours that depend on the tumour pushing
its vessels (elongation along a vessel, rupture) are weak or absent. In the CompuCell3D
3.6.2 rule, a copy between a tumour cell (motility 100) and an endothelial cell
(motility 0) runs at temperature 0: it is accepted only if it lowers the energy, so a
growing tumour deforms its vessels only where that pays, and the links rarely
stretch. The rule of 3.3.1 cannot be checked (the plan's §2.7).

The host tissue's mean pO₂ falls from 20 to 17 mmHg as the tumour consumes oxygen.

## Stage B: with angiogenesis

All runs start from the same state as stage A:

| Run | Project | Neovascular activation | Contact limit of neovascular growth (active / inactive cells) | Days |
|---|---|---|---|---|
| `B-code` | [`variants/…-code-s1.yaml`](variants/shirinifard-2009-angiogenesis-code-s1.yaml): Code S1 as written | only by division at volume 80 | 50 / 70 faces with vascular and inactive cells [R] | 30 |
| `B` | [`shirinifard-2009-angiogenesis.yaml`](../../../projects/shirinifard-2009/shirinifard-2009-angiogenesis.yaml) | the paper's switch above V = 0.5 [P] | 50 / 70 faces with vascular and inactive cells [R] | 75 |
| `Bp90` | [`variants/…-paper-contact.yaml`](variants/shirinifard-2009-angiogenesis-paper-contact.yaml) with 90 / 107 | the paper's switch [P] | faces with all endothelial cells [P]; the PIF's shares moved to the compacted walls [C] | 33, 20, 20 |
| `Bp` | [`variants/…-paper-contact.yaml`](variants/shirinifard-2009-angiogenesis-paper-contact.yaml) | the paper's switch [P] | faces with all endothelial cells [P]; **100 / 117, fitted to Fig. 3D** [C] | 75, 40, 40 |
| `Bp110`, `Bp120` | the same with 110 / 127 and 120 / 137 | the paper's switch [P] | as `Bp` [C] | 40, 30 |

![Cells against time, all runs, with the paper's Fig. 3A and 3D](figures/cells.png)

**With Code S1's limits there is no angiogenesis.** Without the switch (`B-code`), no
cell activates in 30 days. With it (`B`), the first inactive neovascular cell
activates on day 9.9, 0.6 days after the first hypoxic cell (the paper: "a few hours
later"); 7 cells are active by day 15 and 12 by day 67, and they hardly grow: they
share 52–87 faces with vascular and inactive cells (probed on days 17 and 67), above
the limit of 50. The vessel walls compact from a median of 46–47 shared faces in the
PIF to 86–88 within the first day, with or without links, and Code S1 run in
CompuCell3D 4.10 compacts them the same way ([`compucell3d-check/`](compucell3d-check/)).
The drive is the energy at T = 0: endothelial–endothelial contact (J = 3) is cheaper
than endothelial–medium contact (13), and the surface target (150) lies above the
cells' surface. Stage B with Code S1's limits stays a stage-A tumour: 960 live cells
and 192 × 241 µm on day 60, against 870 cells and 198 × 219 µm in stage A seed 1.

**The paper's rule with the limit moved by percentile (`Bp90`) stops at 14–15 active
cells.** On day 5 the share of endothelial cells below 90 faces is that below 50 in
the PIF (62.7 %). Activation starts on day 9.9, the active cells grow and divide to
13–14 by day 16–20 in all three seeds, and then stop: on day 20 each of them shares
93–121 faces with other endothelial cells. Seed 1 still has 15 on day 33.

**The paper's rule with the limit fitted to Fig. 3D (`Bp`).** The paper gives no
threshold. The limit for active cells is the one free value, chosen so that the
count of active neovascular cells follows Fig. 3D to day 30 (seed 1: 17, 26 and 35 on
days 18, 25 and 30 against about 20, 30 and 40); 110 faces gives 2 times and 120 faces
6 times the paper's count by day 30, and 90 faces stops at 15. The other curves are
then predictions. Three seeds, seed 1 to day 75:

| Paper (Fig. 3, the text) | `Bp` (seeds 1–3) | |
|---|---|---|
| Hypoxia activates the nearest inactive neovascular cells a few hours later | First activation on day 9.9–10.0, 0.6 days after the first hypoxic cell (day 9.3–9.4) | ✓ |
| Neovascular cells (Fig. 3D): ≈ 20 on day 18, 30 on day 25, 40 on day 30 | 16–23 on day 18–20, 22–28 on day 25, 30–41 on day 30 | ✓ (fitted with seed 1) |
| Live tumour cells (Fig. 3A): ≈ 1100 on day 18, 1200 on day 25 | 911–1081 on day 20, 980–1149 on day 25 | ✓ |
| Hypoxic cells (Fig. 3C): 300–350 from day 20 to 25 | 289–384 | ✓ |
| Slow growth from day 18 to 25, then faster than without angiogenesis | 1047–1404 live cells on day 30 and 1168–1748 on day 40, against 870–1110 in stage A | ✓ (qualitatively) |
| ≈ 100 neovascular and 2300 live cells on day 40 | 44–72 and 1168–1748 | ✗ (0.5–0.75 of the paper) |
| ≈ 320 neovascular and 4200 live cells on day 60; 600 and 8000 on day 75 | Seed 1: 98 and 1569 on day 60; 157 and 2081 on day 75 | ✗ (a third to a quarter) |
| A sphere of ≈ 300 µm on day 18; a cylinder of 350 × 300 µm on day 30 and 800 × 300 µm on day 60 (Fig. 4) | 229–254 × 188–200 µm on day 20; 254–302 × 187–203 µm on day 30; seed 1 324 × 192 µm on day 60 and 392 × 199 µm on day 75 | ≈ to day 30, then too small |
| Sprouts reach the tumour and form a network around it | Active cells grow within the existing vessels; few sprouts leave them, and the first reach the tumour around day 40 ([slices](figures/slices_Bp-seed1.png)) | ✗ |
| Vessels rupture | First links break on day 36 (seed 3) and day 51 (seed 1); none by day 40 in seed 2 | ≈ |

![Shape against time, all runs](figures/shape.png)

The fitted limit gives the paper's sequence to day 30, and the paper's counts of
neovascular, live and hypoxic cells within the spread of three seeds. After day 30
both the neovascular cells and the tumour grow, but at half the paper's rate or
less, and the new vessels stay in the walls of the old ones instead of sprouting into
a peri-tumour network. Stage A has the same shortfall after day 25 (the paper's
avascular tumour reaches 1900 live cells on day 40, ours stays at 900), so part of it
lies in the tumour, not in the angiogenesis. One candidate was tested and set aside:
vessels that cannot yield (Code S1 gives endothelial cells motility 0, so a copy
between a tumour and a vessel cell runs at T = 0). Stage A seed 1 continued from day 75
with endothelial motility 20 broke 29 links at once and did not grow in the next 5
days (897 → 904 live cells).

## Runtime

Every run is one thread on a 4-core machine with four runs at a time. Stage A takes
about 0.6 s per MCS: 75 days in 12.3 h (the paper: 75 days "in 7 days on a single-core
processor", in 2009). Stage B costs the same, 0.5–0.65 s per MCS, in every variant
above. A checkpoint (lattice, fields, links and every accumulator) takes 120 MB
(stage A) to 165 MB (stage B) and is written every 1000 MCS; a resumed run is
bit-identical to one that never stopped (`a_resumed_run_continues_exactly`).

## Summary

| | Reproduced | Not reproduced |
|---|---|---|
| Stage A | Exponential growth to day 10; the plateau of 900–1000 live cells to day 25, with the paper's normal and hypoxic counts; a hypoxic core with necrotic cells; a viable rim towards the vessels; a tumour ≈ 200 µm across | Onsets a day later than the paper; the growth after day 25 (≈ 3000 live cells on day 75 in the paper, 900 here); a weaker elongation; no vessel rupture in 75 days |
| Stage B, Code S1's limits (`B`, `B-code`) | Activation after hypoxia (with the paper's switch) | Any angiogenesis: the compacted vessel walls hold nearly every neovascular cell above Code S1's contact limits |
| Stage B, the paper's contact rule fitted to Fig. 3D (`Bp`) | Activation hours after hypoxia; the counts of Fig. 3 to day 30 (neovascular, live and hypoxic cells); a tumour that outgrows stage A and elongates; vessel rupture | The growth after day 30, at half the paper's rate or less; sprouts that leave the vessels and form a peri-tumour network; the day-60 shapes |

The models reproduce Code S1 term by term, and the engine follows CompuCell3D where
Code S1 relies on it, checked against CompuCell3D 4.10 itself for the vessel walls. Two
things in Code S1 do not match the paper and are set aside in the variant `Bp`: active
neighbours are left out of the contact limit (type 7 does not exist), and the limits
were set on the PIF's loose walls, which compact within a day. The paper gives no
threshold, so `Bp`'s is fitted to one curve (Fig. 3D to day 30) and the rest is
compared. What remains open is the late growth, in both stages: after day 25 the
paper's tumours keep growing, ours grow slowly (stage B) or not at all (stage A).
Vessels that yield do not restore it (tested on stage A, at the end of stage B above), and the vessel tracker of
CompuCell3D 3.6.2–4.10 breaks the network instead
([`compucell3d-check/`](compucell3d-check/)); the paper's CompuCell3D 3.3.1 is not
public, so the difference cannot be traced to its source.
