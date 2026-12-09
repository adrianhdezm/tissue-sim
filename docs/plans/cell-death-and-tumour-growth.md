# Plan: cell death, diffusing fields and the Shirinifard et al. (2009) tumour

Status: **implemented**. Phases 0–7 are done; the results are in the
[case study](../case-studies/shirinifard-2009/).

Reference: A. Shirinifard, J. S. Gens, B. L. Zaitlen, N. J. Popławski, M. Swat &
J. A. Glazier, *3D multi-cell simulation of tumor growth and angiogenesis*, PLoS ONE
**4**(10): e7190 (2009), doi:10.1371/journal.pone.0007190. The paper's supplement
**Code S1** holds the authors' CompuCell3D 3.3.1 model: the XML configuration, the
Python steppables and plugins, and the initial 180³ configuration as a PIF file. Both
the paper and the supplement are CC-BY.

Provenance tags used below:

* **[P]**: stated in the paper;
* **[R]**: read from Code S1;
* **[C]**: chosen here;
* **[S]**: read in the CompuCell3D source (§2.7). The public history has no
  `KernelDiffusionSolver` before 2012, so the 3.6.2 source (2012) stands in for the
  3.3.1 of the paper.

## 1. Goals and non-goals

### Goals

1. **Cell death** as a model part. Cells enter a dying type, shrink through the
   Hamiltonian and disappear; projects that do not use it are unaffected. This is the
   README roadmap item.
2. **Diffusing fields** with secretion, saturating uptake, fixed-value source cells and
   decay. Two solvers: an explicit one for slow fields, and a kernel (Green's function)
   one for fast fields such as oxygen. They are independent of the limb's growing
   domain.
3. **Field-driven cell behaviour.** The cell-type map, growth and division read the
   fields at each cell's centre of mass, as CompuCell3D does.
4. **The physics the model needs beyond that:**
   - a temperature per cell type;
   - elastic links between cells that can rupture;
   - growth of a cell's target surface;
   - division when the actual volume exceeds a threshold, along a fixed plane;
   - contact-inhibited, saturated chemotaxis (stage B).
5. **A case study on the authors' own geometry**, in two stages:
   - **A. Without angiogenesis** (Figs. 1, 2A and 3 in red): exponential growth, a
     plateau at about 200 µm, a necrotic core, then cylindrical growth along the
     vessels.
   - **B. With angiogenesis** (Figs. 2B, 3 in black, and 4): the linear-spherical,
     linear-cylindrical and linear-sheet phases. B runs only after a review of A.

### Invariants that every phase must keep

The same contract as the 3D plan, checked with the tools it built:

* **Existing trajectories stay bit-identical.** Every golden digest
  (`golden_options.json`, `golden_projects.json`) and both determinism fixtures stay
  unchanged. `scripts/compare-cli-outputs.sh` against a `main` build reports every
  existing project as `same`.
* **Native and WebAssembly stay bit-identical.** New arithmetic is plain `f64`. The one
  transcendental function, the `exp` in the kernel solver's Gaussian weights, is
  computed once at start-up by the same pure-Rust routine on both targets, never by
  the platform libm. Each new option gets a golden case that the WASM test also checks.
* **No random draws unless asked.** Random apoptosis draws only when enabled.
* **The plain fast path stays fast**: quick-demo instruction count within 3% of `main`.
  Per-type temperature, links and the centre-of-mass tracker live only on the extended
  path.
* **The project format stays at `version: 1`**: every new block is optional, omitted
  while unset, and strictly validated.

### Non-goals

* Blood flow, vessel pressure or collapse; the paper neglects them too (its
  simplifications 5 and 8).
* Drug delivery or therapy.
* Parallel Monte Carlo.
* Bug-for-bug emulation of CompuCell3D 3.3.1 where it is clearly unintended, e.g. a
  centre of mass that is not unwrapped across periodic edges. Each such case is listed
  and documented, not copied silently.

## 2. The model, from the paper and Code S1

### 2.1 Lattice, time and units

| Item | Value | Source |
|---|---|---|
| Lattice | 180 × 180 × 180, periodic on every axis | [P][R] |
| Voxel | 125 µm³ (5 µm edge); the lattice is 0.9 mm on a side | [P] |
| Time | 1000 MCS ≈ 24 h (1 MCS ≈ 86.4 s), from a cell speed of 0.1 voxel/MCS against the 0.35 µm/min measured for U-87 cells | [P] |
| Run | 75 days = 75,000 MCS; the XML sets 100,000 steps | [P]; [R] |
| Snapshots | Every 3 h (125 MCS) in the paper; every 100 MCS in the XML | [P]; [R] |
| Copy neighbourhood | Order 3 (Potts `NeighborOrder`) | [R] |
| Contact neighbourhood | Order 5 (Contact `NeighborOrder`) | [R] |
| Run time | "75 days of growth of a tumor containing 10⁴ cells in 7 days on a single-core processor" | [P] |

### 2.2 Cell types and energies

Types, as in the XML: Medium (0), Normal (1), Hypoxic (2), Necrotic (3),
ActiveNeovascular (4), Vascular (5), InactiveNeovascular (6) [R].

Contact energies J [R]:

| | Medium | Normal | Hypoxic | Necrotic | ActiveNeo | Vascular | InactiveNeo |
|---|---|---|---|---|---|---|---|
| Medium | 0 | 8 | 8 | 0 | 13 | 13 | 13 |
| Normal | | 6 | 6 | 0 | 25 | 25 | 25 |
| Hypoxic | | | 6 | 0 | 25 | 25 | 25 |
| Necrotic | | | | 0 | 25 | 25 | 25 |
| ActiveNeo | | | | | 3 | 5 | 3 |
| Vascular | | | | | | 3 | 3 |
| InactiveNeo | | | | | | | 3 |

Constraints per cell, set at start-up and at division [R]:

| Cells | Target volume, λ_V | Target surface, λ_S | Doubling volume |
|---|---|---|---|
| Normal, hypoxic | 33, 10 | 90, 2 | 54 |
| Necrotic | shrinks (§2.4), 10 | —, **0** | — |
| Endothelial (all three) | 60, 13 | 150, 3 | 80 (neovascular only) |

Temperature: per type (`CellMotility`): 100 for the tumour types, **0** for the three
endothelial types [R]. The Necrotic entry reads `` `100 ``, with a stray backtick
[R]; it is read as 100 [C]. The paper: "we use the amplitude of
cytoskeletal fluctuations of the target or source cell" (the medium has none) [P].
The rule is the smaller of the two cells' values, or the one cell's value when the
other is the medium [S] (§2.7).

### 2.3 Fields

| Field | Paper | Solver | D (lattice units) | Decay | Sources and sinks |
|---|---|---|---|---|---|
| Oxygen P | pO₂ in mmHg, eqs. 13–14 | `KernelDiffusionSolver`, kernel 35, coarse-grain factor 3 [R] | 3440 [R] (10³ µm²/s [P]: 10³·86.4/25 = 3456) | none | Held at 90 in vascular and 50 in active neovascular cells [P][R]. Uptake min(0.99·P, max), with max 0.8 in the medium (host tissue), 24 in normal and hypoxic cells and 10⁻⁴ in necrotic cells [R]. The paper gives ε = 1 and a tumour max of 30× the tissue max [P]: 24/0.8 = 30 |
| VEGF-A, long isoform (V, `VEGF2`) | eq. 4 | `KernelDiffusionSolver`, kernel 10, coarse-grain factor 3 [R] | 38 [R] (≈ 10 µm²/s [P]) | 0.01 per MCS [R] (paper: 0.65 h⁻¹ ≈ 0.016 per MCS) | Hypoxic cells secrete 1 per voxel per MCS [P][R] |
| Chemoattractant, short (C, `VEGF1`) | eq. 9 | `FlexibleDiffusionSolverFE`, 1 extra step per MCS [R] | 0.14 [R] | 0.065, but not inside endothelial cells [R] | Endothelial cells secrete 1 per voxel per MCS [R] |

### 2.4 Cell behaviour (steppable, every MCS)

The steppable runs every MCS [R]. The fields are read at the voxel at each cell's
centre of mass [P][R].

* **Tumour growth** (normal and hypoxic cells, from MCS 100 on): the target volume
  grows by 0.04·P/(10 + P) and the target surface by 0.12·P/(10 + P) per MCS [R].
  This is eq. 2 with G_m = 0.04 and O₀ = 10 mmHg [P].
* **Hypoxia and necrosis**, from MCS 100 on:
  - normal → hypoxic if P < 5;
  - normal or hypoxic → necrotic if P < 1;
  - hypoxic → normal if P > 5 [P][R].
  The "after MCS 100" delay is in the code only [R].
* **Necrosis**: the target volume falls by 0.5 per MCS, without a floor, and λ_S = 0
  [R] (eq. 3: "lose volume at a constant rate"; k_n is not given in the paper).
  "We remove zero-volume cells" [P].
* **Division**: a normal or hypoxic cell whose actual volume exceeds 54 divides
  [R]. The paper says "along the x–y plane" [P]. Both daughters become **normal**,
  with target volume 33, λ_V 10, target surface 90 and λ_S 2 [R]; the paper says they
  get half the mother's target volume [P]. CompuCell3D divides inside the MCS, right
  after the copy that crossed the threshold (a stepper) [R]. Here, division happens at
  the end of the MCS, as for all structural changes. That difference is documented.
* **Neovascular growth** (stage B), when V > 0.5 at the centre of mass:
  - the target volume grows by 0.06·V/(0.5 + V) and the target surface by
    0.15·V/(0.5 + V) per MCS;
  - growth happens only if the cell's common surface with endothelial neighbours is
    below 70 for inactive cells and 50 for active ones [R] (eq. 5 with n = 1, V₀ = 0.5
    [P]);
  - at volume 80 the cell divides, and both daughters become **active**, with target
    volume 60 and target surface 150 [R].
  In the code, an inactive cell becomes active only through division. The paper says
  inactive cells "switch irreversibly" above V₀ [P]. This is a discrepancy to document.
  As built: with the code's rule alone no cell activated in the first 14 days, so
  stage B adds the paper's switch as a field transition [P] (see the case study).
  Active neovascular neighbours do not count in the code's contact sum (only types
  5, 6 and a non-existent type 7) [R].
* **Elastic links** (`Plasticity`) between neighbouring vascular and inactive
  neovascular cells: λ = 400, target length 3, links removed beyond length 20 [R]
  (eq. "E_elastic = λ(l − l_t)²" [P]). Vessel rupture happens here: "rupturing them on
  day 31" [P].
* **Chemotaxis** (stage B, CompuCell3D's `merks` algorithm):
  - to C: λ = 85 for active neovascular cells and 90 for vascular and inactive
    neovascular cells, only into Medium, Normal or Hypoxic sites, which is the contact
    inhibition [R];
  - to V: λ = 750 with saturation coefficient 1, for **inactive and active**
    neovascular cells [R]. Table 2 lists V chemotaxis for active cells only [P].

### 2.5 Initial condition

The PIF of Code S1 [R]:

* **One normal tumour cell** of 26 voxels at x, y, z ∈ 84–88 (≈ 425 µm, the centre).
* **1620 vascular cells** (58,944 voxels, mean 36 voxels): the pre-existing network,
  with an average branch length of about 300 µm [P].
* **54 inactive neovascular cells** (907 voxels) placed in the network.

The paper's two runs are "otherwise identical simulations with and without
angiogenesis" [P]. How angiogenesis was switched off is not stated. Stage A will
run the full model without the VEGF-A field (`VEGF2`) [C]. Inactive neovascular
cells then stay inactive, keep their links, their oxygen-free supply and their
chemotaxis to C, and never grow: they behave "exactly like vascular cells" [P].

### 2.6 Results to compare with [P]

| Stage | Observable | Paper |
|---|---|---|
| A | Growth | Exponential for the first 10 days, then slow |
| A | Hypoxia, necrosis | Hypoxic domains on day 8; necrosis 12 h later |
| A | Size | Maximum diameter ≈ 200 µm from day 10 to day 25 (Fig. 1B) |
| A | Normal cells | A layer of maximum thickness 75 µm near the vessels; none far from them |
| A | Shape | Cylinder, diameter ≈ 200 µm and length ≈ 300 µm on day 30 (Fig. 1C) |
| A | Vessels | Rupture on day 31 |
| B | Size | Same as A until day 15; sphere of ≈ 300 µm by day 18 |
| B | Neovascular cells | Cycle ≈ 4 days attached, 1–2 days as daughters; a connected network ≈ 12 days after activation |
| B | Phases | Linear-spherical; slow growth from day 18 to 25; linear-cylindrical; linear-sheet from day 60 |
| B | Shape | Cylinder of ≈ 300 µm × 800 µm on day 60 (Fig. 2B) |
| A, B | Curves | Live tumour cells (Fig. 3A), normal (3B), hypoxic (3C) and neovascular (3D) cells against time |

### 2.7 CompuCell3D semantics, from the source [S]

* **Kernel solver** (`KernelDiffusionSolver`), each MCS:
  1. fixed values (`ConstantConcentration`), then secretion and uptake, per fine
     voxel (the functions run in the alphabetical order of a `std::set`);
  2. uptake: if `relative · c > max`, subtract `max`, otherwise subtract
     `relative · c`;
  3. diffusion on the coarse grid (factor 3): each coarse cell takes the fine value
     at its **corner** voxel (x·3, y·3, z·3), convolves with the kernel, and writes
     the result to all 27 fine voxels of its block. Periodic boundaries only.
  4. The kernel covers the coarse neighbour shells up to order `Kernel` (35 here: the
     35 smallest distinct distances) and the centre. A weight is
     exp(−(3·d)²/(4·D)) with d in coarse units, and the weights are normalised to sum
     1. A decay multiplies them all by exp(−decay).
* **Explicit solver** (`FlexibleDiffusionSolverFE`): secretion, then
  c ← c + D·(Σ₆ c_n − 6c) − decay·c (except in `DoNotDecayIn` types). With
  `ExtraTimesPerMC = 1`, both run twice per MCS.
* **Temperature** (`MinFluctuationAmplitudeFunction`): the smaller of the two cells'
  motilities; the one non-medium cell's when the other is the medium. At T = 0, a copy
  is accepted with probability 1, ½ or 0 for ΔH < 0, = 0, > 0 (as here).
* **Chemotaxis** (`merks`): with c_s at the source site and c_t at the target,
  ΔH = λ·(f(c_s) − f(c_t)), with f(c) = c, or c/(s + c) with `SaturationCoef` s.
  λ is the copying cell's if its type chemotaxes to the field and the target site's
  cell type is in its `ChemotactTowards` list (or the list is empty); otherwise the
  retreating cell's, under the same test against the copying cell's type. At most
  one of the two applies per field.
* **Links** (`Plasticity`): ΔH = λ·((l + Δl − l_t)² − (l − l_t)²) per link of the
  source and target cells, from centres of mass after the copy, and 0 for a link
  with l ≥ l_max. The paper: links connect vascular cells and are lost when
  l > l_max [P]; daughter neovascular cells have none [P]. The tracker
  (`PlasticityTracker`, the same in 3.6.2 and 4.10) forms the links at the first copy
  between face neighbours of the listed types and, each time a cell loses a site,
  clears its links and rebuilds them from the linked cells it touches then, each of
  which adds a link back. Here: links form at t = 0 between face neighbours of the
  listed types and break for good beyond l_max [C], as the paper describes them;
  `links.update: compucell3d` follows the tracker instead. A run of Code S1's XML in
  CompuCell3D 4.10 showed that the tracker breaks the vessel network into pieces
  within a day (and TissueSim does the same with `update: compucell3d`), while the
  paper's vessels stay whole, so the projects keep the links formed once (the case
  study's `compucell3d-check/`).
* **Surface** (`SurfaceTracker`): first-order (face) neighbours by default.
* **Mitosis** (`MitosisPlugin`): not a plane. A breadth-first search from the site
  whose copy reached the doubling volume takes half the volume. Here: division at
  the end of the MCS by the same breadth-first search, started from a random
  boundary site of the cell (`division_method: breadth_first`) [C].
* **Oxygen level.** With these semantics and the Code S1 values, the host tissue
  settles at about 2.5 mmHg on average, with about 7 mmHg at the tumour's start
  site, not the 20 mmHg of the paper. The XML has a commented-out initial field
  `oxygen_180x180x180_20.txt`. The paper's Methods state the rule instead: "we set
  O_max^tissue so the average P of the tissue reaches an asymptotic value of 20 mmHg"
  [P]. The case study keeps the source semantics and calibrates O_max^tissue by that
  rule, with the tumour's maximum at 30 times it [P]; see the case study.

## 3. What the engine has today, and what is missing

| Needed | Today | Gap |
|---|---|---|
| Dying cells | A cell at area 0 disappears for good; `disappeared_cells` counts it | No shrinking target; targets are integers and only grow |
| 180³ PIF start, orders 3 and 5, periodic boundaries | All supported (3D plan, Phases 3–5) | — |
| Per-type λ_V and λ_S | One λ_area; one surface λ with per-type targets | λ per type (necrotic λ_S = 0; endothelial 13 and 3) |
| Target surface growth | Fixed per type | A per-cell accumulator, like `World::growth` for areas |
| Surface definition | Bonds of the Hamiltonian's neighbourhood (order 5 here) | Surface from its own neighbour order (order 1 in CompuCell3D [S]) |
| Per-type temperature | One T | T(τ), the smaller of the two cells' values [S] |
| Centre of mass | Computed at division only | An incremental tracker (also for links and field sampling), unwrapped across periodic edges |
| Fields | Schnakenberg tied to the limb axis; SAM without diffusion | A general field with an explicit and a kernel solver, secretion, saturating uptake, fixed-value cells, per-type decay exceptions |
| Cell-type map | Mean of the field over the cell | Sampling at the centre-of-mass voxel; a start delay (`from_mcs`) |
| Growth | Constant rate per type, division at twice the target | Michaelis–Menten in a field; volume and surface rates; division at an actual volume along a fixed plane, with the daughters' type and targets reset |
| Elastic links | — | Links between cell centres, λ(l − l_t)², rupture beyond l_max |
| Chemotaxis | Haptotaxis up SAM | To any field; saturated; contact-inhibited ("into these types only") |
| Contact-gated growth | — | Common surface with given types, computed per MCS |
| Web app | 3D up to 128³ | 180³ is 5.8 M sites: CLI only (§8) |

## 4. Design

### 4.1 Cell death

```yaml
cell_types: [normal, hypoxic, necrotic, vascular]
death:
  necrotic: { shrink_per_mcs: 0.5 }   # [R]; or { remove: true }: target 0 at once
apoptosis:                            # optional random death, per cell per MCS
  normal: { probability: 1.0e-4, to: necrotic }
```

* A **dying type** is terminal. Its cells never grow, divide or transition again. The
  target volume falls by `shrink_per_mcs` every MCS. A per-cell `f64` accumulator, as
  for growth, gives fractional rates.
* The target can go **below zero**, as in CompuCell3D, so the pressure keeps rising
  [R]. `floor: 0` stops it at zero instead. The default follows the code, and §7.1
  asks for a decision.
* The cell disappears when the dynamics take its last site. No site is ever rewritten
  outside a Metropolis copy, so energy accounting stays exact.
* **Order in the MCS**: the cell-type map, apoptosis, death, growth, division.
  Documented in `model/mod.rs`.
* **Measurements**, only when configured: `deaths`, `dying_cells`, and the existing
  `disappeared_cells`.

### 4.2 Fields

```yaml
fields:
  - name: oxygen
    solver: { kernel: { radius: 35, coarse_grain: 3 } }   # or `explicit: { steps_per_mcs: 1 }`
    diffusion: 3440
    decay: 0.0
    fixed: { vascular: 90, active_neovascular: 50 }
    uptake:                                    # min(relative · c, max) per voxel per MCS
      medium:   { max: 0.8, relative: 0.99 }
      normal:   { max: 24,  relative: 0.99 }
      hypoxic:  { max: 24,  relative: 0.99 }
      necrotic: { max: 1.0e-4, relative: 0.99 }
  - name: vegf_short
    solver: { explicit: { steps_per_mcs: 1 } }
    diffusion: 0.14
    decay: 0.065
    no_decay_in: [vascular, inactive_neovascular, active_neovascular]
    secretion: { vascular: 1, inactive_neovascular: 1, active_neovascular: 1 }
```

* **Explicit solver**: forward Euler, with a 7-point (3D) or 5-point (2D) Laplacian on
  the lattice grid. The validator enforces the stability bound per sub-step.
* **Kernel solver**: CompuCell3D's algorithm (§2.7): fixed values, secretion and
  uptake per fine voxel, then one convolution per MCS on the coarse grid, sampled at
  each block's corner and written back to the whole block. The kernel holds the
  coarse offsets of the first `kernel` distance shells, weighted
  exp(−(cg·d)²/(4D)) and normalised. Periodic axes only. For oxygen that is
  60³ coarse cells × about 1,100 offsets per MCS.
* The weights are computed once, with a deterministic pure-Rust `exp` (§1 invariants).
* Fields can be read by the cell-type map, growth and chemotaxis. The CLI writes them
  as PNG slices and VTK; the web app colours by any field.
* `World` keeps the limb geometry only with `morphogenesis`. `Model` is created when
  `fields`, `death`, links or per-type parameters are present.

### 4.3 Cell behaviour

```yaml
cell_behaviour:
  sample: center_of_mass                 # or `mean` (today's rule for the limb)
  growth:
    normal:  { field: oxygen, volume_rate: 0.04, surface_rate: 0.12, k: 10, from_mcs: 100 }
    hypoxic: { field: oxygen, volume_rate: 0.04, surface_rate: 0.12, k: 10, from_mcs: 100 }
  division:
    normal:  { at_volume: 54, plane: xy, daughters: { type: normal, volume: 33, surface: 90 } }
    hypoxic: { at_volume: 54, plane: xy, daughters: { type: normal, volume: 33, surface: 90 } }
```

* The **centre-of-mass tracker** is a `CellWatcher` that keeps Σx, Σy, Σz per cell,
  unwrapped across periodic edges. Links (§4.4) and sampling share it. It runs only
  when something needs it.
* The **cell-type map** gains `from_mcs` and the sampling rule. Hypoxia and necrosis are
  then three ordinary rows.
* The **existing growth and division of the limb are untouched**. The new block is
  separate, so the 2004 and 2005 digests cannot move.
* **Per-type λ_V, λ_S, the surface neighbour order and T(τ)**:
  `lambda_area_by_type`, `surface_constraint.lambda_by_type`,
  `surface_constraint.neighbor_order` and `temperature_by_type`. These are extended-path
  only: the plain attempt never reads them.

### 4.4 Elastic links

```yaml
links:
  types: [vascular, inactive_neovascular]   # linked at t = 0 when neighbours
  lambda: 400
  target_length: 3
  max_length: 20                            # beyond it the link is removed (rupture)
```

* Links form at t = 0 between face-neighbouring cells of the listed types (§2.7).
* ΔH of a copy adds λ(l′ − l_t)² − λ(l − l_t)² over the links of the source and target
  cells, from their centres of mass after the copy.
* Ruptures are checked once per MCS and counted (`ruptured_links`).

### 4.5 Chemotaxis (stage B)

* ΔH = −λ(τ)·(f(c_target) − f(c_source)), with f(c) = c or c/(s·V₀ + c) when saturated
  (eq. 6). It applies only when the copy goes into a site of one of the listed types
  (`into: [medium, normal, hypoxic]`), which is the contact inhibition (eq. 7).
* CompuCell3D's `merks` variant is in §2.7 [S]; the term follows it.
* It is a new `Term` next to `Haptotaxis`.

### 4.6 Measurements

Added only when configured:

* cells per type (they exist), live tumour cells (normal + hypoxic, Fig. 3A), deaths,
  ruptured links;
* the tumour's volume and principal radii (spherical, cylindrical or sheet-like shape,
  by measurement), and its maximum extent (the paper's "diameter");
* the thickness of the normal-cell layer (the paper's 75 µm).

## 5. Phases

Each phase ends with the full gate list of the 3D plan:

* `cargo fmt`, clippy, and the workspace tests;
* the golden digests, extended with new option cases;
* `compare-cli-outputs.sh` (existing projects `same`);
* the WASM tests;
* the web checks when the web app changes;
* cachegrind on quick-demo.

### Phase 0: Sources (S): done

* Done: the paper and Code S1 are read, and §2 is filled from them.
* Done: the CompuCell3D source (§2.7).
* Vendor Code S1 under `docs/case-studies/shirinifard-2009/source/` with attribution
  (CC-BY). The PIF is 2 MB.

### Phase 1: Cell death (M): done

* `death`, `apoptosis`, the dying flag, the shrink accumulator, `floor`, and the
  measurements.
* Per-type λ_V and λ_S. Necrotic λ_S = 0 needs them, and they are small.
* Tests:
  - shrink time and disappearance;
  - ids are never reused;
  - `verify_invariants` through deaths, in 2D and 3D;
  - the surface tracker reads 0 for a disappeared cell;
  - dying cells never divide, grow or transition;
  - apoptosis draws nothing when absent, and matches its rate statistically;
  - golden option cases, native and WASM.
* Docs: model §13 *Cell death*. The README marks the roadmap item done.
* A small web-sized demo: apoptosis in a sorted aggregate.

### Phase 2: Fields (L): done

* `fields` with both solvers, secretion, uptake, fixed-value types and `no_decay_in`.
  Field output in the CLI and web app.
* Validation:
  - the kernel solver against the analytic Gaussian spreading of a point source, with
    and without periodic images;
  - the explicit solver against the same, and against the steady state of a slab with
    linear uptake, c₀·cosh((L − x)/λ)/cosh(L/λ);
  - mass conservation without uptake or decay;
  - the stability bound;
  - native and WASM identity on a field case.
* Measure the cost on 180³. The estimate is tens of ms per MCS for oxygen.

### Phase 3: Cell behaviour from fields (L): done

* The centre-of-mass tracker, `cell_behaviour` (sampling, growth with volume and
  surface rates, division at a volume with a plane and reset daughters), `from_mcs` in
  the cell-type map, per-type temperature, the surface neighbour order, and the tumour
  measurements.
* Tests:
  - the tracker equals a recount, across periodic edges too;
  - growth at c ≫ k is the maximum rate, and half of it at c = k;
  - division happens at the volume, on the plane;
  - with T(τ) = 0 a cell accepts no uphill copy;
  - the generic ΔH-versus-full-H test for every new term.

### Phase 4: Elastic links (M): done

* `links`, their ΔH, ruptures and measurements.
* Tests:
  - the generic ΔH test;
  - a stretched pair relaxes to the target length;
  - a link breaks beyond `max_length` and never re-forms.

### Phase 5: Case study A, without angiogenesis (L): done

* `projects/shirinifard-2009/`: the 180³ model from Code S1 converted value by value,
  every value tagged. The PIF is the start (CLI).
* Runs of 30 days (30,000 MCS) for seeds 1–3, then one run of 75 days.
* Observables: the curves of §2.6 for stage A (live, normal, hypoxic cells, diameter,
  layer thickness), the day of hypoxia and necrosis onset, and the day of the first
  rupture. They are compared with Figs. 1 and 3 (red) in a table, as in the
  Cickovski case study.
* A web-sized variant: a 100³ crop around the tumour.
* `docs/case-studies/shirinifard-2009/`: provenance, discrepancies (§2), results and
  runtime against the paper's 7 days.
* **Review gate**: the user decides whether stage B goes ahead.

### Phase 6: Angiogenesis (L): done

* Chemotaxis (§4.5); contact-gated neovascular growth; the two VEGF fields; inactive
  cells that turn active through division, as in the code (the discrepancy with the
  paper is documented).
* Tests: chemotactic drift grows with λ; no chemotaxis into endothelial sites;
  saturation bounds the drive.

### Phase 7: Case study B, with angiogenesis (M–L): done

* The full model, 75 days. Observables: the stage B rows of §2.6, with the phases
  identified from the principal radii and the growth rate rather than by eye.

### As built

What differs from the phases above:

* **Checkpoints** (new). `Simulation::checkpoint` and `Simulation::resume` save and
  restore the full state (lattice, cells, random stream, per-cell targets, fields and
  links) so that a resumed run is bit-identical to one that never stopped. The case
  study's runner writes one every 1000 MCS and resumes from it automatically.
* **Thresholds after an MCS.** Growth and transitions take `after_mcs` (CompuCell3D's
  `mcs > 100`) instead of a `from_mcs` in the cell-type map.
* **Link tracking** (new). `links.update` takes `fixed` (the default: links formed
  once at the start and lost for good beyond `max_length`, as the paper describes
  them) or `compucell3d` (CompuCell3D 3.6.2–4.10's `PlasticityTracker`, which relinks
  a cell to the linked cells it touches each time it loses a site). Code S1 run in
  CompuCell3D 4.10 and here with `compucell3d` breaks the vessel network into about 130
  pieces within 250 MCS, so the projects keep `fixed` (the case study's
  `compucell3d-check/`).
* **Stage B variants.** Two more stage B projects live in the case study's
  `variants/`: Code S1 exactly as written (no activation in 30 days), and the paper's
  contact rule for neovascular growth (all endothelial neighbours count; Code S1's
  sum names a type 7 that does not exist) with the limit for active cells fitted to
  the paper's Fig. 3D: 100 faces [C]. The limit moved by percentile from the PIF to
  the compacted walls (90 faces) stops at 15 active cells; 110 and 120 faces
  overshoot Fig. 3D by 2 and 6 times by day 30. An earlier variant that scaled Code
  S1's limits by 1.85 without counting active neighbours overgrew and was dropped.
* **Runs.** Stage A for 30 days with seeds 1–3 and 75 days with seed 1; stage B with
  Code S1's limits for 75 days; the fitted variant for 75 days (seed 1) and 40 days
  (seeds 2, 3); the limits 90, 110 and 120 for 20–40 days. The fitted variant
  reproduces Fig. 3 to day 30 and grows at half the paper's rate or less after it;
  stage A does not grow after day 25, where the paper's tumour does.
* **Not done:**
  - the web-sized 100³ crop and the apoptosis demo;
  - a view of the new fields and observables in the web app. The web app runs projects
    with these blocks, but it shows only the cells, and its 128³ limit excludes the
    180³ case study;
  - a CLI option to resume from a checkpoint. The case study's example binary
    resumes; `tissue-sim run` does not.

## 6. Order and dependencies

```
Phase 0 ─┐
Phase 1 ─┼─► Phase 3 ─► Phase 4 ─► Phase 5 ─► [review] ─► Phase 6 ─► Phase 7
Phase 2 ─┘
```

* Phases 1 (death) and 2 (fields) are independent, and death can ship first with its
  demo.
* Phase 0's open items gate only Phase 5 and beyond, where the numbers have to match
  CompuCell3D's.

## 7. Open decisions

1. **Shrinking below zero.** Recommendation: follow the code (no floor) by default,
   with `floor: 0` as an option. The alternative is to floor at zero, which is more
   natural but diverges from Code S1.
2. **Where division happens.** Recommendation: at the end of the MCS (TissueSim's
   rule), documented. The alternative is a mid-MCS stepper like CompuCell3D's. It
   would be closer, but it breaks the "structural changes only between MCS" design
   that the 3D plan chose.
3. **How faithful to be.** Recommendation: follow the code wherever it and the paper
   disagree, because the code produced the figures, and list every disagreement
   (§2.4). Unintended quirks (centre of mass not unwrapped, the backtick in the
   Necrotic motility) are fixed and documented, not copied.
4. **Scope.** Recommendation: commit to stage A (Phases 0–5) now, and decide on stage
   B after its review.
5. **No-angiogenesis set-up.** Decided: the full model without the VEGF-A field
   (§2.5). Inactive neovascular cells then never activate.

## 8. Cost and risks

**Cost estimate.** 180³ = 5.83 M sites. At the 10–15 M attempts/s measured for 3D
here, one MCS is about 0.4–0.6 s, and oxygen adds tens of ms. 30 days (30,000 MCS)
would take about 4–5 h per seed; 75 days about 10–13 h. The paper reports 7 days.
These runs are long enough to need a machine that is not reclaimed mid-run; §5 keeps
the seed runs at 30 days for that reason.

| Risk | Mitigation |
|---|---|
| CompuCell3D semantics differ from the reading here | Read in the 3.6.2 source (§2.7); what the 3.3.1 of the paper did differently cannot be checked |
| A new part perturbs existing trajectories | Parts exist only when configured; extended path only; digests and the CLI comparison after every phase |
| Kernel solver not bit-identical across targets | Weights from a pure-Rust `exp`, computed once; a WASM field test |
| Runs too long for a session | 30-day runs and seeds in parallel; a CLI option to resume from a full-state checkpoint (new: `.tsnap` holds the lattice but not the fields, links or accumulators) |
| 180³ exceeds the web limit | CLI for the case study; a 100³ crop for the web |
| Results judged by eye | Every §2.6 row becomes a measured number |
