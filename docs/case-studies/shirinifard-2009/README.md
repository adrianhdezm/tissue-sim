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
neovascular growth as the paper's Methods state it (`Bp`). A run of Code S1 in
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

Three runs, all from the same start as stage A:

| Run | Project | Neovascular activation | Contact limits of neovascular growth |
|---|---|---|---|
| `B-code` | [`variants/shirinifard-2009-angiogenesis-code-s1.yaml`](variants/shirinifard-2009-angiogenesis-code-s1.yaml): stage B without the switch, Code S1 as written | only by division at volume 80 | 70 / 50 faces [R] |
| `B` | [`shirinifard-2009-angiogenesis.yaml`](../../../projects/shirinifard-2009/shirinifard-2009-angiogenesis.yaml) | the paper's switch above V = 0.5 [P] | 70 / 50 faces [R] |
| `Bs` | [`variants/shirinifard-2009-angiogenesis-contact-scaled.yaml`](variants/shirinifard-2009-angiogenesis-contact-scaled.yaml) | the paper's switch [P] | 130 / 92 faces [C] |

**`B-code` and `B` do not reproduce the angiogenesis.** Without the switch, no cell
activates in 30 days. With it, the first inactive neovascular cell activates on day 9.9,
0.6 days after the first hypoxic cell (the paper: "a few hours later"); 7 cells are
active by day 15 and 12 by day 67. But they hardly grow: Code S1 lets an active
neovascular cell grow only while it shares fewer than 50 faces with vascular and inactive neovascular cells (70 for inactive
cells), and here they share 52–87 (probed on days 17 and 67). The cause is the vessel
walls: in the PIF of Code S1 an endothelial cell shares a median of 47 faces with other endothelial cells
(62 % below 50, 96 % below 70), and within the first simulated day the walls compact to
a median of 86–88 (5 % below 70, none below 50). They compact as much without links
(85 after 1000 MCS), so the drive is the energy at T = 0: endothelial–endothelial
contact (J = 3) is cheaper than endothelial–medium contact (13), and the surface target
(150) lies above the cells' surface. Volume stays at 37–38 sites against a target of
60. No difference with the CompuCell3D 3.6.2 source was found in the terms involved
(contact, volume, surface and its face neighbourhood, links, the temperature rule, the
neighbour tracker); whether 3.3.1 differed cannot be checked. Stage B with Code S1's
limits therefore stays a stage-A tumour: 960 live cells and 192 × 241 µm on day 60,
against 870 cells and 198 × 219 µm in stage A seed 1.

**`Bs` scales both limits by 1.85**, the measured compaction (47 → 87), so that about
the same share of cells passes them as in the PIF. This is a choice made here [C], to
see what Code S1's growth rules do once they are not blocked; it is not a value from the
paper or the code. Two seeds, to day 40 and day 30:

| Paper (§2.6 of the plan) | `Bs` (seeds 1, 2) | |
|---|---|---|
| Hypoxia secretes VEGF-A and activates the nearest inactive neovascular cells a few hours later | First activation on day 9.9, 0.6 days after the first hypoxic cell | ✓ |
| Same as stage A until day 15 | 1026 and 989 live cells on day 15, against 891–966 in stage A | ✓ |
| Sprouts appear on day 14; a connected peri-tumour network about 12 days after activation | Sprouts from day 14–15; vessels wrap the tumour by day 20 and form a network around it by day 25–30 ([slices](figures/slices_Bs-seed2.png)) | ✓ |
| Sphere of ≈ 300 µm by day 18 | 297–308 × 208–220 µm on day 20 | ≈ (already elongated) |
| Slow growth from day 18 to 25, then linear growth as a cylinder | No slow phase: live cells grow steadily from 1500 (day 20) to 2500–2700 (day 25), 3100–5200 (day 30) and 7000 (day 40, seed 1); the tumour is a cylinder of 218–228 × 510–537 µm on day 30 | partial |
| Cylinder of ≈ 300 µm × 800 µm on day 60; a sheet from day 60 | Seed 1 on day 40: a flattened cylinder ([slices](figures/slices_Bs-seed1.png)) | not reached |
| Neovascular cells: cycle ≈ 4 days while attached, 1–2 days as daughters | Active neovascular cells double about every 2 days from day 15 to 30 (36 → 3771 and 39 → 7974), then keep growing: 33,700 by day 40 (seed 1), when the network fills the lattice | ✗ (overgrowth) |
| Vessels rupture (stage A, day 31) | First links break on day 20.4 and 25.5 | — |

Freed from the contact limit, Code S1's growth rules give the paper's sequence up to
about day 25: activation hours after hypoxia, sprouts towards the tumour, a
peri-tumour network, a tumour that outgrows stage A and elongates into a cylinder.
Past that, nothing stops the neovascular cells: the active cells are oxygen sources at
50 mmHg, the hypoxic cells that drive them never disappear (they grow back with the
tumour: 250–760 on day 30, 1050 on day 40), and each daughter grows while it touches
fewer than 92 faces of vascular or inactive cells, which daughters in a sprout of active cells always
do. The host tissue's mean pO₂ rises from 17 to 36–41 mmHg by day 30 and 48 mmHg by
day 40. A limit of 92 faces is therefore too loose where 50 was too tight; the paper's balance lies between,
and the paper does not give the number that would set it. These runs slow down as the
network grows (about 2 s per MCS at day 40), so `Bs` stops at day 40 and day 30.

![Cells against time, all runs](figures/cells.png)

![Shape against time, all runs](figures/shape.png)

## Runtime

Every run is one thread on a 4-core machine with four runs at a time. Stage A takes
about 0.6 s per MCS: 75 days in 12.3 h (the paper: 75 days "in 7 days on a single-core
processor", in 2009). Stage B with Code S1's limits costs the same; the `Bs` runs slow
from 0.6 to about 2 s per MCS as their network grows. A checkpoint (lattice, fields,
links and every accumulator) takes 120 MB (stage A) to 165 MB (stage B) and is
written every 1000 MCS; a resumed run is bit-identical to one that never stopped (`a_resumed_run_continues_exactly`).

## Summary

| | Reproduced | Not reproduced |
|---|---|---|
| Stage A | Exponential growth to day 10, the plateau, a hypoxic core with necrotic cells, a viable rim towards the vessels, a tumour ≈ 200 µm across | Onsets a day later than the paper; a weaker elongation; no vessel rupture in 75 days |
| Stage B, Code S1's limits (`B`, `B-code`) | Activation after hypoxia (with the paper's switch) | Any angiogenesis: the compacted vessel walls hold nearly every neovascular cell above Code S1's contact limits |
| Stage B, scaled limits (`Bs`) | The sequence to day 25–30: sprouts, a peri-tumour network, a larger tumour that becomes a cylinder | The slow phase from day 18 to 25, the bounded network and the day-60 shapes; neovascular cells overgrow |

The models and the code reproduce Code S1 term by term; the open question is why
endothelial walls compact here and, apparently, not in the authors' CompuCell3D 3.3.1.
That version is not public, so the case study documents the measurement (47 → 87
shared faces in the first day, with or without links) instead of tuning it away in the
projects.
