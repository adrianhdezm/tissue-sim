# Plan: cell death, diffusing fields and the Shirinifard et al. (2009) tumour

Status: **proposed**. Nothing is implemented yet.

Reference: A. Shirinifard, J. S. Gens, B. L. Zaitlen, N. J. Popławski, M. Swat &
J. A. Glazier, *3D multi-cell simulation of tumor growth and angiogenesis*, PLoS ONE
**4**(10): e7190 (2009), built in CompuCell3D. Its model files are in the CompuCell3D
model repository (CC3D 3.3.1).

> **Source status.** The full text and the model files could not be fetched from this
> environment (the journal and repository hosts are outside its network allowlist). The
> facts below marked **[S]** were confirmed from search excerpts of the paper. Those
> marked **[?]** are what the model is understood to contain but still have to be checked
> against the full text. Phase 0 closes this gap before any parameter enters a project.

## 1. Goals and non-goals

### Goals

1. **Cell death** as a model part: cells enter a dying state, shrink and disappear,
   with no effect on projects that do not use it. This is the README roadmap item.
2. **Diffusing fields with secretion and uptake by cells**, independent of the limb's
   growing domain: oxygen supplied by vessels or the lattice edge, consumed by cells;
   VEGF secreted by hypoxic cells. The 2004 Schnakenberg solver stays as it is.
3. **Field-driven cell behaviour**: the cell-type map, growth and secretion read these
   fields, so a cell can become hypoxic, then necrotic, from its own oxygen level.
4. **A case study, in two stages:**
   - **A. Avascular tumour**: a necrotic core forms where oxygen falls below the
     necrosis threshold, and growth saturates at a diameter set by the oxygen
     penetration length. The paper reports a maximum of about 200 µm **[S]**.
   - **B. Vascular tumour with angiogenesis** (optional, after a review): VEGF-guided
     neovessels, and the spherical → cylindrical → paddle-shaped growth phases with
     accelerating growth **[S]**.

### Invariants that every phase must keep

The same contract as the 3D plan, checked with the tools it built:

* **Existing trajectories stay bit-identical.** Every golden digest
  (`golden_options.json`, `golden_projects.json`) and both determinism fixtures stay
  unchanged. `scripts/compare-cli-outputs.sh` against a `main` build reports every
  existing project as `same`, and new ones as `new`.
* **Native and WebAssembly stay bit-identical.** New fields use plain `f64` arithmetic
  (no fused operations, no transcendental functions; Michaelis–Menten is a division).
  Each new option gets a golden case that the WASM test also checks.
* **No random draws unless asked.** A part that draws random numbers (random apoptosis)
  draws only when the project enables it, so the RNG stream of every other project is
  untouched.
* **The plain fast path stays fast**: quick-demo instruction count within 3% of `main`
  (cachegrind), as in every phase of the 3D plan.
* **The project format stays at `version: 1`**: every new block is optional, omitted
  while unset, and strictly validated.

### Non-goals

* Blood flow, vessel pressure, vessel collapse or remodelling: the paper's vessels are
  cells that supply oxygen, and this plan keeps them so.
* Drug delivery or therapy (later work on the same model does this).
* An implicit or steady-state PDE solver. Explicit sub-stepping comes first; Phase 2
  measures its cost and §7 keeps the alternative open.
* Mechanics beyond the CPM Hamiltonian (no external forces or vertex models).

## 2. The Shirinifard et al. model, as far as is known

| Part | What the model has | Status |
|---|---|---|
| Cell types | Normal (proliferating) tumour, hypoxic tumour, necrotic tumour, vascular endothelial, neovascular endothelial; the medium stands for normal tissue and matrix | **[S]** types; **[?]** the exact list |
| Oxygen | Supplied by vascular cells, consumed by tumour cells; higher consumption shortens the penetration length and gives smaller tumours | **[S]** |
| Hypoxia | Normal → hypoxic when the oxygen partial pressure is below 5 mmHg; hypoxic → normal above 5 mmHg | **[S]** |
| Necrosis | Normal or hypoxic → necrotic below 1 mmHg; necrotic cells shrink | **[S]** thresholds and "shrink"; **[?]** shrink rate |
| VEGF-A | Two isoforms: a long-diffusing one secreted by hypoxic cells, and a short-diffusing one secreted by endothelial cells; activation concentration V₀ = 0.5 | **[S]** isoforms and V₀ (units unclear); **[?]** D, decay, secretion |
| Chemotaxis | Contact-inhibited: endothelial and neovascular cells chemotax up the short-isoform gradient, only neovascular cells up the long-isoform gradient, and only at interfaces with non-endothelial neighbours | **[S]** |
| Endothelial shape | Elongated cells (a length constraint) | **[?]** |
| Growth | Tumour cells grow at a rate that depends on oxygen (Michaelis–Menten form) and divide at twice their target volume; neovascular cells proliferate above V₀ | **[?]** form and constants |
| Results | Avascular tumours reach a maximum diameter of about 200 µm. Vascular tumours grow spherical, then cylindrical, then paddle-shaped, faster in the last phase | **[S]** |
| Lattice, units, J, λ, T, run length | — | **[?]** all |

## 3. What the engine has today, and what is missing

| Needed | Today | Gap |
|---|---|---|
| Disappearing cells | A cell whose area reaches 0 has disappeared: its id never returns, and `disappeared_cells` counts it. The area term charges it λ·A² for a non-zero target | No way to *make* a cell die: the target area only grows |
| Type changes from fields | `type_transitions` on `activator`, `inhibitor`, `sam` and prescribed `gradients`, using the mean over the cell | No diffusing field with uptake to read |
| Fields | Schnakenberg on a coarse grid tied to the limb's distal axis and zones (`World::lateral`, `distal`), and SAM, which does not diffuse | No general diffusing field; `Model` exists only with `morphogenesis` or `surface_constraint` |
| Growth | `growth.doubling_mcs` per type, at a constant rate | No dependence on a field |
| Chemotaxis | Haptotaxis up SAM (ΔH = −μ·ΔSAM) | Not to an arbitrary field, no contact inhibition, no saturation |
| Elongation | Long axis computed at division only (no watcher) | No length constraint; it needs incrementally kept second moments |
| Initial geometry | Tiled aggregate in a box, or a PIF file (CLI only) | Vessels plus a tumour seed: PIF works in the CLI but not in the web app |
| Measurements | Per-type counts, areas, contacts, `type_components` | No tumour volume, shape (principal axes), necrotic fraction, viable-rim thickness |

## 4. Design

### 4.1 Cell death

A dying cell is a cell whose type is a **dying type**. Death is entered through the
existing cell-type map, so "necrotic below 1 mmHg" is a transition row like any other:

```yaml
cell_types: [tumour, hypoxic, necrotic, vessel]
death:
  necrotic: { shrink_per_mcs: 2.0 }      # target area falls by 2 sites per MCS to 0
  # or { remove: true }: target area 0 at once (CompuCell3D's usual idiom)
apoptosis:                               # optional: random death, per cell per MCS
  tumour: { probability: 1.0e-4, to: necrotic }
```

Semantics:

* **Terminal.** A dying cell never grows, never divides and is never matched by a
  transition row again. Its target area falls by `shrink_per_mcs` each MCS (or to 0 at
  once with `remove`). The ordinary Metropolis dynamics then hands its sites to its
  neighbours, and it disappears when its area reaches 0, as disappearing cells do
  today. No site is ever rewritten outside the Monte Carlo step, so energy bookkeeping
  stays exact.
* **Order in the MCS**: the cell-type map, then apoptosis, then death (shrinking), then
  growth and division. The order is fixed and documented, as in
  `model/mod.rs`.
* **Random apoptosis** draws one uniform per eligible cell per MCS, in id order, only
  when `apoptosis` is set.
* **Measurements**, added only when death is configured (so no CSV of an existing
  project gains a column): `deaths` (cells that entered a dying type), `dying_cells`,
  and the existing `disappeared_cells`.
* **Implementation**: a `Step::Death` steppable, a `Step::Apoptosis` steppable, and a
  `dying` flag per type that `grow_and_divide` and the transition step check. `Model`
  is created when `death` is present.

### 4.2 Diffusing fields

A new optional `simulation.fields` list, separate from `morphogenesis` (whose 2004
solver, and so every existing digest, stays untouched):

```yaml
fields:
  - name: oxygen
    diffusion: 1.0            # lattice units: sites² per MCS (see §4.5)
    decay: 0.0                # per MCS
    grid_scale: 1             # field sites per lattice site along each axis (1 = same grid)
    steps_per_mcs: 20
    initial: 1.0
    boundary: { x: fixed, y: fixed, z: no_flux }   # fixed holds `boundary_value`
    boundary_value: 1.0
    sources: { vessel: 1.0 }  # sites of these types are held at this value (Dirichlet)
    secretion: {}             # per site per MCS, by type
    uptake:                   # by type: rate · c / (c + k); `k: 0` makes it linear
      tumour:  { rate: 0.05, k: 0.1 }
      hypoxic: { rate: 0.05, k: 0.1 }
```

* **Solver**: explicit Euler on a regular grid (5- or 7-point Laplacian), as the 2004
  solver. The validator enforces `dt·D/dx² ≤ 1/(2·dim)` per sub-step. Uptake and
  secretion use the cell type at each site (with `grid_scale > 1`, the mean over the
  grid cell's sites). Uptake is capped so a field never goes negative.
* **Reads**: the cell-type map gets `field: oxygen` conditions (mean over the cell, as
  today). Growth gets a field factor (§4.3), and the CLI and web app colour by any
  field, as they already do for the activator and SAM.
* **Model plumbing**: `World` keeps the limb geometry only when `morphogenesis` is set.
  `Model` is created when `fields`, `death` or `morphogenesis` is present, and the plain
  path is unchanged.

### 4.3 Field-dependent growth

`growth.doubling_mcs` stays, and a type may add a factor:

```yaml
growth:
  doubling_mcs: { tumour: 400 }
  limited_by: { tumour: { field: oxygen, k: 0.2 } }   # rate × c / (c + k)
```

With no `limited_by`, the rate is today's constant one, so the 2004 limb is unchanged.
The domain-based `target_density` stays limb-only. Growth also needs to run without a
`morphogenesis` block, so it moves to a top-level `growth` block. The old location
stays accepted as an alias, and the two cannot be set together.

### 4.4 Angiogenesis physics (stage B only)

* **Chemotaxis term** (CompuCell3D form): ΔH = −λ(τ)·(c(target) − c(source)) for the
  copied cell, with an optional saturation `c / (1 + s·c)`. It supports **contact
  inhibition**: the term applies only if the source cell has no neighbour of the listed
  types at the target site. It is a new `Term` beside `Haptotaxis`, which becomes the
  special case for the SAM field.
* **Length constraint**: λ_L (ℓ − L_T)², where ℓ is computed from the cell's second
  moments. That needs an `InertiaTracker` watcher that updates sums of x, y, z, x², …
  per accepted copy. It is enabled only by the constraint, so other projects do not pay
  for it.
* **Initial objects**: `initialization.objects`, a list of boxes, cylinders and spheres,
  each with a cell type, a cell size and a fill. Vessels and a tumour seed can then be
  written in YAML and run in the web app, where PIF cannot be read.

### 4.5 Units

Projects stay in lattice units (sites, MCS). Each case-study project states its
conversion in comments: voxel edge (µm), MCS duration (s), and oxygen in mmHg mapped to
field units. The case study also tabulates the conversion, as the Cickovski case study
tabulates its provenance. A physical-units layer in the project format is out of scope.

### 4.6 Measurements

Added only when their parts are configured:

* **Tumour**: volume (sites of the listed types), cells per type, necrotic fraction.
* **Shape**: the three principal radii of the tumour (from its second moments, as the
  division axis already does). Their ratios distinguish the spherical, cylindrical and
  paddle shapes of the paper by measurement, not by eye.
* **Viable rim thickness**: mean distance from necrotic sites to the tumour surface. It
  is compared with the oxygen penetration length √(D/k) in stage A.

## 5. Phases

Each phase ends with the full gate list of the 3D plan:

* `cargo fmt`, clippy, and the workspace tests;
* the golden digests, extended with the new options;
* `compare-cli-outputs.sh` (existing projects `same`);
* WASM tests;
* web typecheck, lint, vitest, build and Playwright, when the web app changes;
* cachegrind on quick-demo.

### Phase 0: Sources and parameter table (S)

* Get the full text and the CC3D model files. Either the user uploads the PDF (as for the
  2005 paper) or the session's network allows the journal and repository hosts.
* Fill §2 completely: lattice, voxel size, MCS duration, every J, λ and T, the field
  constants, thresholds, growth law, shrink rate, run length and figure times. Tag each
  value **[P]** published, **[R]** from the repository files, or **[C]** chosen here.
* Record the paper's quantitative results to compare with: diameters, volume curves,
  growth exponents, run time and hardware.
* No code changes.

### Phase 1: Cell death (M)

* `death` and `apoptosis` blocks, the dying flag, `Step::Death` and `Step::Apoptosis`,
  and the measurements of §4.1.
* Tests:
  - a shrinking cell disappears after ⌈A / shrink⌉ MCS (± thermal slack) and its id
    never returns;
  - `verify_invariants` holds through deaths, in 2D and 3D;
  - with the surface constraint, the surface tracker reads 0 for a disappeared cell;
  - a dying cell never divides, grows or transitions;
  - apoptosis draws nothing when absent (the RNG stream is unchanged), and its rate
    matches the probability over many cells;
  - new golden option cases (shrink, remove, apoptosis), checked natively and in WASM.
* Web: a dying type gets its own colour; the run panel shows `deaths`.
* Docs: model §13 *Cell death*, README (option list, roadmap item done).
* A small demo project: apoptosis in a sorted aggregate.

### Phase 2: Diffusing fields with secretion and uptake (L)

* `simulation.fields`, the solver, `FieldRef::Field(i)` in the cell-type map, and field
  output in the CLI (PNG, slices, VTK) and the web app (colour modes from
  `field_names`).
* `World` and `Model` decoupled from the limb geometry (§4.2).
* Validation against analytic solutions:
  - the steady state of a 1D slab with linear uptake, c(x) = c₀·cosh((L−x)/λ)/cosh(L/λ)
    with λ = √(D/k);
  - in 3D, a sphere of uptake;
  - conservation with no decay or uptake;
  - the stability bound rejected by the validator.
* Measure the cost of sub-stepping on a 3D lattice of the case-study size. If it
  dominates, put a steady-state relaxation solver to the §7 decision before Phase 4.

### Phase 3: Field-dependent growth and tumour measurements (M)

* The top-level `growth` block with `limited_by` (§4.3), and the measurements of §4.6.
* Tests:
  - growth with c ≫ k matches the constant rate;
  - with c = k it is half;
  - the 2004 limb digest is unchanged when its growth block moves to the alias.
* Projects that only use the alias keep their bytes in `compare-cli-outputs.sh`.

### Phase 4: Case study A, the avascular tumour (M)

* `projects/shirinifard-2009/`:
  - an avascular tumour in 3D, with a 2D counterpart;
  - a variant whose necrotic cells keep their volume (no `death`), to show what
    shrinking changes;
  - oxygen supplied from the lattice edge or a fixed vessel slab, as the paper's
    avascular control has it (Phase 0 decides).
* Observables over seeds 1–3: tumour volume against time, saturation, the necrotic
  fraction, and the viable-rim thickness against √(D/k). The maximum diameter is
  compared with the paper's ≈ 200 µm.
* `docs/case-studies/shirinifard-2009/`: a provenance table, results, figures, runtime.
* **Review gate**: the user decides whether stage B goes ahead.

### Phase 5: Angiogenesis physics (L)

* The chemotaxis term with contact inhibition, the `InertiaTracker` and length
  constraint, and `initialization.objects` (§4.4).
* Tests:
  - the chemotaxis drift speed grows with λ;
  - contact inhibition stops chemotaxis at endothelial–endothelial interfaces;
  - an elongated cell's measured axis ratio approaches the target;
  - the incremental second moments equal a recount;
  - the length term passes the generic ΔH-versus-full-H test of the 3D plan.
* Two VEGF fields, and neovascular proliferation above V₀ (a `limited_by` with a
  threshold form).

### Phase 6: Case study B, the vascular tumour (M–L)

* Pre-existing vessels and a tumour seed via `initialization.objects`. The run length
  and snapshot times are the paper's.
* Observables: tumour volume against time, and the growth phase from the principal
  radii (spherical, cylindrical, paddle), against the paper's description.
* Runtime against the paper's, if it reports one.
* The case-study write-up extended with stage B.

## 6. Order and dependencies

```
Phase 0 ─► Phase 1 ─────────────┐
      └──► Phase 2 ─► Phase 3 ──┴─► Phase 4 ─► [review] ─► Phase 5 ─► Phase 6
```

* Phase 1 (death) and Phase 2 (fields) are independent. Death is useful and testable on
  its own (apoptosis, the demo project), so it can ship first.
* Phase 0 gates only the case-study phases (4 and 6). Phases 1–3 need no paper values.
* Stage B (Phases 5–6) roughly doubles the work, and its physics (chemotaxis, elongation)
  is useful beyond this paper. It waits for a review of stage A.

## 7. Open decisions

1. **Death semantics.** Recommendation: shrink by a rate (the paper's "necrotic cells
   shrink"), with `remove` as an option. Alternative: remove the cell's sites at once by
   rewriting them to medium. That is faster, but it breaks the "only Metropolis writes
   sites" rule and energy continuity.
2. **Where fields live.** Recommendation: a top-level `simulation.fields`, with the 2004
   Schnakenberg solver kept as is. Alternative: fold Schnakenberg into the generic
   fields. That is cleaner, but it risks the 2004 digests and the Cickovski projects.
3. **Solver.** Recommendation: explicit sub-steps first, measured in Phase 2. If oxygen
   needs hundreds of sub-steps per MCS in 3D, add a quasi-steady relaxation solver
   (oxygen equilibrates much faster than cells move).
4. **Scope.** Recommendation: commit to stage A (Phases 0–4) now, and decide on stage B
   after its review.
5. **Vessel geometry.** Recommendation: `initialization.objects` in YAML, so the web app
   runs the case study. Alternative: PIF only, which is CLI-only and needs no new code.

## 8. Risks

| Risk | Mitigation |
|---|---|
| Paper parameters unavailable or incomplete | Phase 0 before any case-study phase; every value tagged; gaps documented, not tuned silently (as in the 2004 and 2005 case studies) |
| A death or field change perturbs existing trajectories | Parts exist only when configured; no RNG draws unless enabled; golden digests and the CLI comparison after every phase |
| Dying cells fragment or leave debris | Shrink through the Hamiltonian only; `type_components` checks fragments in tests; an optional connectivity constraint stays on the roadmap |
| Diffusion cost in 3D (many sub-steps on a full grid) | `grid_scale`, measured in Phase 2; steady-state solver as the fallback (§7.3) |
| The paper's lattice exceeds the web limit (128³) | The case study runs in the CLI; the web app runs a reduced 2D or 3D version, as for the 2005 limb |
| Shape phases judged by eye | Principal radii as a measured observable (§4.6) |
