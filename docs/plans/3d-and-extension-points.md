# Plan: 3D lattices and CompuCell3D-style extension points

Status: **done**. Phases 0–7 are implemented; each phase's status line says what was
done and what moved.

Reference: T. M. Cickovski et al., *A Framework for Three-Dimensional Simulation of
Morphogenesis*, IEEE/ACM TCBB **2**, 273 (2005), the CompuCell3D paper. It is the
follow-up to Izaguirre et al. (2004), which the existing
[CompuCell comparison](../compucell-comparison.md) covers.

## 1. Goals and non-goals

### Goals

1. **Extension points.** Model features plug into a small set of named interfaces, as in
   CompuCell3D (energy functions, cell-change watchers, steppables, plugins). They run in
   a fixed, documented order. New energy terms or biology steps then no longer need edits
   to the Monte Carlo attempt or to `Simulation`.
2. **3D lattices.** The same engine, project format, CLI and web app run `W × H × D`
   lattices. 2D stays the `depth = 1` case.
3. **A 3D case study.** Reproduce the avian-limb verification simulation of Cickovski et
   al. (2005), §6, as far as the paper allows. Include the 2D-versus-3D topology claim of
   its Fig. 7.

### Invariants that every phase must keep

* **Existing 2D trajectories stay bit-identical.** Every example project, the two
  determinism fixtures and the case-study digests (e.g. seed 42 → `ef15d93cb0c44fe2`) are
  unchanged. A phase that would change them is wrong, not a fixture update. The only
  exception is a phase that deliberately changes physics, and it must say so.
* **Native and WebAssembly stay bit-identical**, in 3D too: a 3D fixture joins the
  existing ones in `wasm-pack test --node`.
* **Projects stay validated and strict.** New fields have documented defaults, are
  omitted from the YAML while unset, and unknown fields are still errors. Older projects
  load and run unchanged. `version` stays 1 as long as every change is additive.
* **The plain fast path stays fast.** `run_attempts` throughput on the 1024-cell
  Graner–Glazier project stays within 3% of the current 60 M attempts/s
  (`docs/performance.md`).

### Non-goals (for this plan)

* Runtime-loaded plugins (shared libraries, scripting). They conflict with WebAssembly
  and with validate-before-run. Extensions are compiled in and selected by the project.
* Parallel Monte Carlo within one run (checkerboard or sub-lattice). The paper itself
  notes this needs block-parallel algorithms, and it cannot match sequential trajectories.
  Seeds keep running in parallel.
* Irregular grids, finite elements, Navier–Stokes or reaction-advection-diffusion (RAD)
  solvers.

## 2. Mapping CompuCell3D onto TissueSim

CompuCell3D has six kinds of simulation object (paper §4, Fig. 3). Here is what each
becomes:

| CompuCell3D | Runs | TissueSim | Today |
|---|---|---|---|
| Energy function | every attempt (ΔH) | `EnergyTerm` | adhesion and area hard-coded; haptotaxis via `Coupling::delta` |
| Acceptance function | every attempt | `Acceptance` (enum: Metropolis now; others later) | `monte_carlo::accept` |
| Cell-change watcher | every accepted copy | `CellWatcher` | areas only, hard-coded in `Cells::transfer_site` |
| Stepper | every attempt | **not adopted**: deferred work goes to MCS boundaries | — |
| Steppable | every n MCS | `Steppable` | `Morphogenesis::step` (one monolithic step) |
| Plugin | bundle of the above | a project block that registers parts | the `morphogenesis` block |
| *(none; implicit in CC3D)* | every attempt | `Constraint` (admissibility of a copy) | `Coupling::allows` (domain tip) |
| Cell-Type-Map | per cell, per step | `TypeTransitions` steppable driven by a table | `differentiation: {from, to, threshold}` |
| Potts Initial File (PIF) | at start | `initialization.pif` import / `export pif` | tiling only |

Why the Stepper is not adopted: CompuCell3D uses it to free dead cells after a watcher
flags them, so later watchers never see a dangling pointer. TissueSim already performs
all structural changes (division, type change, and later death) at whole MCS. Ids are
dense indices, not pointers. Per-attempt hooks other than energy and constraints would
only cost throughput.

### 2.1 Interfaces (sketch)

```rust
/// Read-only view of everything a term may look at during an attempt.
pub struct AttemptContext<'a> {
    pub lattice: &'a Lattice, pub cells: &'a Cells, pub geometry: &'a Geometry,
    pub fields: &'a Fields,
}

pub trait EnergyTerm {
    /// ΔH of copying `new` into `site` (currently `old`). Must be local.
    fn delta(&self, ctx: &AttemptContext, site: usize, neighbors: &[u32],
             old: CellId, new: CellId) -> f64;
    /// This term's share of the full H, computed from scratch (measurements and tests).
    fn total(&self, ctx: &AttemptContext) -> f64;
    fn name(&self) -> &'static str;
}

pub trait Constraint {
    fn allows(&self, ctx: &AttemptContext, site: usize, old: CellId, new: CellId) -> bool;
}

pub trait CellWatcher {
    /// Called after an accepted copy, before the next attempt.
    fn on_copy(&mut self, ctx: &AttemptContext, site: usize, old: CellId, new: CellId);
    /// Rebuilds the watcher's state from scratch (load, reset, verify_invariants).
    fn rebuild(&mut self, ctx: &AttemptContext);
}

pub trait Steppable {
    /// Called at whole MCS. Structural changes go through `CellEditor`, which keeps the
    /// lattice, the cells and every watcher consistent.
    fn step(&mut self, editor: &mut CellEditor, fields: &mut Fields, rng: &mut SimRng);
    fn verify(&self, ctx: &AttemptContext) -> Result<(), String>;
}
```

### 2.2 Dispatch: decided by benchmark, with a fixed default

The traits define the contract. The hot loop must not pay for `dyn` calls on plain
projects. The design:

* **Plain path, unchanged.** Projects that use only adhesion and area keep today's
  monomorphised `attempt_with::<Uncoupled>`. This guarantees bit-identical trajectories
  and today's speed.
* **Extended path.** A `Model` holds `terms: Vec<Term>`, `constraints: Vec<ConstraintKind>`
  and `watchers: Vec<Watcher>`, where `Term` etc. are **enums** over the compiled-in
  implementations (enum dispatch: a `match`, no vtables, WASM-friendly). Each enum
  variant implements the trait, so the trait is the place where new terms are specified
  and tested.
* ΔH is summed **in the order the terms are listed in the model** (adhesion, area,
  then extensions in project order). Rust does not reorder float sums, so this order is
  part of the reproducibility contract and is documented in
  `numerical-methods.md`.
* Phase 1 benchmarks enum dispatch against `Box<dyn EnergyTerm>`. If the difference is
  under 2%, `dyn` is allowed for rarely used terms. Enum dispatch is the default either
  way.

### 2.3 One generic correctness test for every term

The test `local_delta_matches_full_recomputation_on_random_states` becomes a property test
over `(dimension, neighbour order, boundary conditions, set of terms)`:

* For random states and random copies, Σ `delta` equals the change in Σ `total`.
* After every accepted copy, each watcher's incremental state equals `rebuild`.

Every new term and watcher is covered by adding it to the generator. This is the main
payoff of formal extension points.

## 3. 3D design decisions

### 3.1 Geometry

* `SimulationConfig` gains `depth: u32` (default 1, omitted from the YAML when 1).
  The dimension is 3 if and only if `depth > 1`.
* The site index is `(z · H + y) · W + x`. With `depth = 1` this is today's row-major
  index, so 2D sites keep their indices.
* `MAX_SITES` (2²⁶) still applies to `W·H·D`. The web app gets a smaller limit (see §3.6).
* `Lattice::coords` keeps returning `(x, y)`. `coords3` returns `(x, y, z)`. A
  `Geometry` value (dimensions, boundary conditions per axis, neighbourhoods) is shared
  by every module that needs coordinates, instead of each recomputing them (today
  `Axis`, `Morphogenesis`, `measurements` and the RD solver each do their own).

### 3.2 Neighbourhoods by order

* New field `neighbor_order: n` (CompuCell3D's "NeighborOrder"). The neighbours of order
  n are all offsets with squared length ≤ the n-th distinct squared distance:
  * 2D: orders 1, 2, 3, 4 give 4, 8, 12, 20 neighbours.
  * 3D: orders 1, 2, 3, 4, 5 give 6, 18, 26, 32, 56 neighbours.
* The existing `neighborhood: von_neumann | moore` stay as aliases for orders 1 and 2.
* **Offset order (affects random draws):** offsets are listed in lexicographic order of
  (dz, dy, dx). In 2D this is exactly today's `MOORE_OFFSETS` and `VON_NEUMANN_OFFSETS`
  order, so direction draws and the summation order of ΔH are unchanged. A unit test
  pins this.
* **Separate orders for proposals and bonds** (as CompuCell3D does):
  `neighbor_order` sets the contact-energy bonds, and
  `proposal_neighbor_order` (default: the same) sets copy proposals. Higher bond orders
  reduce lattice anisotropy without making long-range copies.
* Bond weights stay 1, as today (`neighborhood.rs` documents this as an assumption).
  Distance-weighted bonds can be added later as an option.

### 3.3 Boundary conditions per axis

`boundary_condition` accepts either today's single value (applies to every axis) or a map
`{x: periodic, y: periodic, z: non_periodic}`. The limb grows along one axis, which must be
non-periodic, while the other axes may be periodic. Serde: an untagged enum. A single value
is written back as a single value, so existing YAML round-trips byte for byte.

### 3.4 Neighbour lookup: the memory problem

Today's precomputed table costs `4·k` bytes per site:

| Lattice | k | Lattice ids | Neighbour table |
|---|---|---|---|
| 300 × 300 (2D, Moore) | 8 | 0.36 MB | 2.9 MB |
| 128³ (3D, order 3) | 26 | 8 MB | 218 MB |
| 200³ (3D, order 3) | 26 | 32 MB | 832 MB |
| 200³ (3D, order 4 bonds) | 32 | 32 MB | 1 GB |

This does not fit in the browser, and is wasteful natively. The paper's answer is
*offset neighbour evaluation*: compute the offsets once, relative to the origin, and get a
site's neighbours by adding its index. The paper reports 10.8× less memory and 3.9×
faster than per-site neighbour pointers.

The catch is that `docs/performance.md` measured computing neighbours arithmetically
(div/mod plus wrap) as **26% slower** in 2D. Adding offsets is cheap; working out whether a
site is on the boundary is what costs. Candidates, to be benchmarked in Phase 3:

* **A. Keep the full table.** Fastest. Memory `4·k·N`. Fine in 2D, too large in 3D.
* **B. Linear offsets for interior sites, and a table only for the boundary shell.**
  - Interior neighbours are `site + off[i]`, with `off[i] = dx + dy·W + dz·W·H`.
  - The boundary shell (sites within reach r of a face) keeps per-site entries in a
    compact table, found through `shell_slot: Vec<u32>` (4 B per site), or through a
    bitset plus rank.
  - For 200³ with r = 1: about 6 × 200² = 240 k shell sites × 26 × 4 B = 25 MB, plus
    32 MB of slots.
* **C. Ghost padding.** Store the lattice with a halo of width r. Every neighbour is
  then `site + off[i]` with no branch. Periodic axes copy every write on a face into the
  matching ghost sites (up to 7 copies at a 3D corner). Target sites are still drawn
  uniformly from the N real sites: draw u in 0..N and map it to a padded index. That
  mapping needs div/mod, or a precomputed `Vec<u32>` (4 B per site).

Decision rule:

* Use A whenever `4·k·N` is under a memory budget: 256 MB natively, 64 MB in the
  browser. This keeps 2D bit-identical and at today's speed.
* Otherwise use whichever of B and C is faster in the 3D benchmark.

All three produce the same neighbour sequence for every site, so the choice never
changes a trajectory. A test checks that each implementation gives the same neighbour
lists as A on small lattices, for every order and every combination of boundary
conditions.

### 3.5 Physics that becomes necessary in 3D

* **Surface constraint** λ_s (s − S)² (paper eq. 7). Without it, 3D cells become
  ragged. A `SurfaceWatcher` maintains s per cell incrementally: a copy changes only the
  interfaces of the target site. `SurfaceTerm` computes Δs for `old` and `new` from the
  target's bond neighbours. In 2D the same term is a perimeter constraint, which is
  useful on its own and lets the term be tested in 2D first.
* **Volume naming.** Area becomes "volume" in 3D. Config, code and CSV keep `area` in 2D
  for compatibility. In 3D, `lambda_volume` and `target_cell_volume` are accepted
  aliases, and measurement columns are named `volume`.
* **RD solver in 3D.** Generalise `reaction_diffusion.rs` from a 2D coarse grid to a 3D
  one:
  - seven-point Laplacian;
  - diffusion per axis (d_x, d_y, d_z, paper eq. 1);
  - the stability limit becomes dt · D_max / dx² ≤ 1/(2·dim) (1/6 in 3D, not today's
    1/4), enforced by the validator;
  - trilinear sampling;
  - zones are still slabs along the growth axis.
  - Optionally, the cubic restoring terms b(c − c_s)³ that the paper adds for stability.
* **Geometry-aware biology.** `Axis` gets `front` and `back` sides. Division splits a
  cell by a plane, either through its centroid perpendicular to its long axis (paper
  §3.1) or randomly oriented. The long axis comes from an `InertiaWatcher` (incremental
  second moments). The 2D BFS split stays the default, so 2D runs are unchanged.
* **Density-triggered domain growth** (paper §6, Fig. 9): the domain grows by n rows
  when cell density in a range box exceeds a threshold, then mitosis pauses for `delay`
  MCS. This is a second mode of `domain` next to today's constant `growth_per_mcs`.
* **Connectivity constraint** (done: `connectivity`, §19.3 of the model). 3D cells
  fragment more easily. The local test in the 3 × 3 × 3 box is sufficient but not
  necessary: with `connectivity_strict` it never lets a cell split, but it refuses some
  copies that a search of the whole cell would allow, and packed cells can lock into
  tangles. `connectivity_exact` does that search where the local test objects. Opt-in.

### 3.6 Data volume: I/O and the web app

A 128³ lattice is 2 M sites (8 MB of ids); a 200³ lattice is 32 MB. Frames, recordings
and snapshots built for 2D do not scale.

* **Engine → worker → UI.** In 3D, a frame carries three orthogonal slices (xy at z₀,
  xz at y₀, yz at x₀), with the slice positions chosen by the UI. It does not carry the
  volume. It also carries a cell-type histogram per slab for overview charts. The full
  volume is sent only on request (snapshot, 3D view refresh at a low rate).
* **Recording.** In 3D the replay records the three slices, not volumes. The frame
  budget logic (`replay/recording.ts`) is unchanged and counts bytes per frame. Full
  volumes go to disk via the CLI.
* **Browser limit.** `MAX_SITES_WEB = 128³` (wasm32 has a 4 GB address space, and
  engine, fields, recording and copies must all fit). The CLI keeps 2²⁶.
* **CLI outputs.**
  - Snapshots of 3D runs are binary: a JSON header plus little-endian `u32` ids. JSON
    arrays of millions of ids are too slow and large.
  - `export vtk` writes VTK ImageData (`.vti`, raw appended data, no new dependency) for
    ParaView.
  - `figures` renders slice PNGs and the paper's views: "condensing cells only", and
    cross-sections perpendicular to the growth axis (Fig. 10b).
* **PIF import and export** (`cell# type x1 x2 y1 y2 z1 z2`). Initial conditions can then
  be shared with CompuCell3D for cross-validation, and arbitrary initial shapes become
  possible.

### 3.7 Measurements in 3D

* The Cauchy–Crofton boundary estimator in `measurements.rs` is 2D. 3D needs an
  interface-*area* estimator. Use the 3D Crofton weights for the 26-neighbour pair graph,
  derived and tested in the same way: unbiased over orientations, worst-case deviation
  reported. Until then, report the face count (L1 surface) and label it as such.
* Neighbour-number statistics use face-adjacent contacts in 3D.
* `interior_cells`, `aggregate_perimeter` and similar 2D-specific columns are omitted in
  3D, not filled with misleading values. The CSV column list depends on the dimension and
  on the active terms, and `measurementColumns()` already lets the web app ask for it.

## 4. Named cell types

CompuCell3D allows any number of types (the limb uses Medium, NonCondensing and
Condensing). TissueSim has a fixed enum of three with matrix size `CellType::COUNT`.
Extension points do not strictly need N types. The 3D limb can run on dark/light, as the
2D one does. But per-type parameters appear in every term, and the type-transition table
(§5, Phase 2) reads much better with names.

Proposal:

* An optional top-level `cell_types: [non_condensing, condensing]`. Medium is always
  type 0.
* Absent means `[dark, light]`. Existing projects are unchanged and keep the names
  `dark` and `light` in the YAML and CSV.
* `AdhesionMatrix` becomes `n × n`, stored flat. Per-type values (`TypeValues`, target
  areas) become maps keyed by name, validated against the declared types.
* Measurement columns per type are generated (`mean_area_<type>`,
  `boundary_<a>_<b>`). For the default types they equal today's names and order.

Risk: this touches many files (`cell`, `hamiltonian`, `config`, `measurements`,
`morphogenesis`, the CLI, the web project editor and charts). It is a phase of its own,
with the existing fixtures as the safety net.

## 5. Phases

Each phase ends with:

* green CI (fmt, clippy, tests, WASM determinism, web unit and e2e);
* every existing fixture and case-study digest unchanged;
* updated docs (`architecture.md`, `mathematical-model.md`, `numerical-methods.md`,
  `performance.md`);
* a benchmark table.

Each phase is one or more PRs. Sizes are relative: S < M < L.

### Phase 0: Safety net (S)

*Status: done. `regression::RunDigest`, `tests/golden.rs`, `scripts/compare-cli-outputs.sh`.*

* Add determinism fixtures that cover options the two current fixtures miss: von Neumann,
  non-periodic edges, medium nucleation, per-type target areas, typing by position. Each
  is a small project with a digest after N MCS, checked natively and under Node/WASM.
* Add a CI check that runs every `projects/**/*.yaml` for a few MCS and compares digests
  with a checked-in table. Any refactor that changes a trajectory then fails loudly.
* Record benchmark baselines for this machine and for CI (relative numbers only).

### Phase 1: Extension points in 2D, behaviour unchanged (M)

*Status: done. `crates/tissue-sim-core/src/model/`, `surface_constraint`.*

* Introduce `EnergyTerm`, `Constraint`, `CellWatcher`, `Steppable`, `CellEditor`,
  `Fields` and the enum-dispatched `Model` (§2).
* Re-express adhesion and area as terms and the area bookkeeping as a watcher, behind
  the plain fast path. The plain path still compiles to today's code.
* Re-express the `morphogenesis` block as parts:
  - Terms: `HaptotaxisTerm`.
  - Constraints: `DomainConstraint`.
  - Steppables: `DomainGrowth`, `ReactionDiffusionStep`, `Secretion` (SAM),
    `Differentiation`, `GrowthAndDivision`.
  - They run in the order of `mathematical-model.md` §9.4.
  - **The morphogenesis fixture must stay unchanged.** This is the acceptance test of
    the architecture.
* Generalise the ΔH-versus-full-H test and the watcher-rebuild test (§2.3).
* Benchmark enum dispatch against `dyn` (§2.2) and record it in `performance.md`.
* Document a "how to add an energy term" walkthrough in `architecture.md`, replacing
  "Extension points (not implemented)".

### Phase 2: Named cell types and a Cell-Type-Map (M–L)

*Status: done. `cell_types`, `TypeMap`, `ContactTable`, generated measurement columns, `gradients`, `type_transitions` ([model §11](../mathematical-model.md#11-named-cell-types-and-the-cell-type-map)).*

* N named cell types (§4), with the default `[dark, light]` bit-identical.
* `type_transitions:` a list of `{from, to, when: [conditions]}`. Each condition
  compares a field's cell mean (activator, inhibitor, SAM, a prescribed gradient) with a
  threshold. Conditions are combined with AND. This expresses the paper's Fig. 8 state
  diagram, including the FGF condition.
* The existing `differentiation` block is rewritten internally as a one-row table. The
  morphogenesis fixture stays unchanged.
* Prescribed fields: a `gradient` field kind (piecewise linear along an axis, as the
  paper's FGF, eq. 10), usable by transitions, constraints and terms.

### Phase 3: 3D core (L)

*Status: done. `Geometry`, `depth`, neighbour orders and `proposal_neighbor_order`,
per-axis `Boundaries`, lookups A (table) and B (offsets) with `auto` choosing B in 3D,
3D box tiling, 3D golden cases (native and WASM), the equivalence test over orders 1–5
and every boundary mix, and the lookup benchmark ([performance](../performance.md#neighbour-lookup)).
Moved or dropped: PIF import moves to Phase 5 with PIF export; strategy C (ghost
padding) was not built, because B met the memory budget and was the faster of the two;
200³ was not benchmarked. Morphogenesis is refused on 3D lattices until Phase 4.*

* `depth`, the 3D index, `coords3` and `Geometry` (§3.1).
* Neighbour orders and the separate proposal order (§3.2). Unit test: the 2D offset
  order equals today's.
* Boundary conditions per axis (§3.3).
* Neighbour lookup strategies A, B and C, with the equivalence test and the benchmark
  that decides (§3.4).
* 3D initialisation: box tiling of a cuboid `region` with jitter, and PIF import (§3.6).
* 3D determinism fixture, native and WASM.
* Property tests (§2.3) run in 3D for orders 1–3 and every combination of boundary
  conditions.
* Benchmarks: attempts/s for 64³, 128³ and 200³ at orders 1–3; memory per site.

### Phase 4: 3D physics (M–L)

*Status: done. Morphogenesis on 3D lattices (`front`/`back` sides, transverse
coordinate), the 3D reaction–diffusion solver (seven-point Laplacian, 1/6 limit,
trilinear sampling), `growth.division: long_axis | random_plane`, the density trigger,
the 3D Crofton surface estimator, the `*_volume` aliases, a 3D morphogenesis golden case
and the physics checks (`examples/physics_3d.rs`,
[model §12.6](../mathematical-model.md#126-physics-checks)). Changed on the way: the
long axis is computed from the cell's sites when it divides instead of an incremental
`InertiaWatcher` (exact, and no cost per copy while nothing else needs it); per-axis
diffusion and the cubic restoring terms are not implemented; measurement column names
stay the same in 3D (no `volume` columns) so that tools read every run alike, and no 2D
column is dropped since each has a 3D meaning. The surface term needed no change: it
counts bonds of any order. The 3D measurement digests of the Phase 3 golden cases were
rewritten (Crofton areas instead of face counts); their trajectories are unchanged.*

* Surface term and watcher (2D perimeter and 3D surface), tested in 2D first (§3.5).
* RD solver in 3D (seven-point stencil, per-axis diffusion, the 1/(2·dim) stability
  rule, trilinear sampling).
* `InertiaWatcher` and oriented division; density-triggered domain growth.
* 3D measurements (§3.7).
* Physics checks, each with a test or a documented run:
  - A single cell relaxes to a near-sphere. Measure anisotropy against neighbour order;
    this shows why order 1 is a poor choice for bonds.
  - Two-type sorting in 3D reaches the configuration predicted by the J hierarchy
    (engulfment and sorting), the 3D analogue of the existing 2D cases.
  - Surface-tension consistency: an aggregate rounds off faster when the cell–medium J is
    larger (qualitative, after Mombach et al. 2005).

### Phase 5: CLI and I/O for 3D (M)

*Status: done. Binary `.tsnap` snapshots for 3D runs (2D keeps JSON), `tissue-sim
export` to VTK ImageData (checked with VTK 9.7's reader) and PIF, PIF import
(`initialization.pif`, moved here from Phase 3, with a round-trip test), xz/yz slice
PNGs, `figures/slices.svg`, the "one type only" projections and the cross-sections along
the growth axis, and the `lattice` record in `metadata.json`. The comparison script now
allows keys that the candidate adds to `metadata.json`; every 2D output file is
unchanged. Fields are not yet written into the `.vti` files of a run (the CLI keeps only
the field PNGs).*

* Binary snapshots, VTK `.vti` export, PIF export, slice PNGs, and the paper-style
  "one type only" and cross-section figures (§3.6).
* `metadata.json` records the dimension, neighbour orders, per-axis boundary conditions
  and the neighbour-lookup strategy.

### Phase 6: Web app for 3D (L)

*Status: done. Frames of a 3D run carry the xy slice as their lattice plus the xz and yz
slices (`SET_SLICE` moves them, clamped); `REQUEST_VOLUME` sends the whole lattice.
Recording, replay, video and PNG work on the xy slice. The tissue view shows the three
slices with sliders, a per-type visibility filter and field colouring per slice, and a
raw-WebGL2 3D view (about 300 lines: one instanced quad per exposed face, outlined along
cell borders, orbit and zoom). The project form has depth, the boundary along z and both
neighbour orders; the engine (`validateProject`, the constructor) and the form refuse 3D
lattices above 128³ sites, while 2D limits stay as they were (a 2048² lattice is still
accepted). The legend names declared cell types. Playwright runs a 24 × 20 × 16 project
through slices, the filter, the 3D view, replay and the zip export; every 2D browser test
passes unchanged. Not done: the 3D view shows the live state only (the recording holds
slices), and it draws cubes, not a marching-cubes surface.*

* Worker protocol: per-slice frames with UI-chosen slice positions, and volume transfer
  on request (§3.6). 2D frames unchanged.
* `TissueView`: three linked orthogonal slice panels with slice sliders, a cell-type
  filter, and field colouring per slice.
* Recording and video of slices. The byte budget is unchanged.
* Project editor: `depth`, neighbour orders, per-axis boundary conditions, the new
  terms, and validation messages for the browser size limit.
* **Later sub-phase:** a WebGL2 3D view that draws only the boundary voxels of selected
  types, as instanced cubes or a marching-cubes surface. **Open decision:** a library
  such as three.js, or about 300 lines of WebGL2. Recommendation: raw WebGL2 first,
  since the scene is one mesh with a camera.
* Playwright: a small 3D project loads, runs, scrubs, exports.

### Phase 7: Case study, Cickovski et al. (2005) in 3D (M)

*Status: done. Four projects in `projects/cickovski-2005/` (3D and 2D, each with and
without the apical zone), every value tagged published, chosen or from 2004.
`SimulationSnapshot::type_components` (face-connected components of a set of types,
no wrapping) measures the connectivity; `examples/cickovski_2005.rs` prints it over
time. Result: in 3D the zone stays connected with or without the apical zone (3 seeds
each); in 2D without it the condensations split the growing tip (14 of 50 late samples,
5 seeds; none with it), but the zone as a whole stays connected, so the 2D half of the
claim reproduces only in this weaker form. The 3D run takes 216 s against the paper's
25,273 s. The four projects are in the golden project digests, and the WebAssembly test
loads them. [Case study](../case-studies/cickovski-2005/).*

* `projects/cickovski-2005/`: the limb of paper §6. §6 does not give the lattice size;
  start from the 71 × 36 × 211 lattice of the paper's §5.3 benchmark. The project has:
  - activator / inhibitor RD;
  - fibronectin secretion above a TGF-β threshold, with haptotaxis;
  - the FGF gradient with an apical zone;
  - the NonCondensing ⇄ Condensing transition map (Fig. 8);
  - density-triggered growth (Fig. 9).
* Document which parameters the paper gives and which it does not, as the existing
  `mathematical-model.md` §9.5 does for 2004.
* Reproduce the Fig. 7 claim: in 2D without the apical zone the non-condensing zone
  disconnects; in 3D it stays connected. Report it with a measured connectivity
  observable, not by eye.
* Compare runtime: the paper reports 4,250 MCS in about 7 h (2005 hardware). Record ours.

## 6. Order and dependencies

```
Phase 0 ─► Phase 1 ─► Phase 2 ─────────────────────────────┐
                  └──► Phase 3 ─► Phase 4 ─► Phase 5 ─► Phase 7
                                       └──► Phase 6 ───────┘
```

* Extension points come before 3D. Then the 3D-only physics (surface, inertia,
  density-triggered growth) is written as plug-in parts from the start, and Phase 1's
  bit-identity check of the morphogenesis refactor proves the architecture before any
  3D change.
* Phases 2 and 3 are independent. Phase 7 needs named types (2) and 3D physics (4).
  Phase 7 can use only the CLI (5) and does not wait for the web app (6).

## 7. Open decisions

1. **Named cell types (Phase 2): now, or after 3D?** Recommendation: now. Every new
   term's per-type parameters would otherwise be written twice.
2. **Dispatch (§2.2).** Recommendation: enum dispatch, benchmarked. Confirm that
   compile-time-only extensibility (no user-written plugins without a rebuild) is
   acceptable.
3. **3D renderer (Phase 6).** Raw WebGL2 or a library.
4. **Browser size limit.** 128³ proposed.
5. **Project format version.** Stay at `version: 1` while everything is additive
   (proposed). Go to 2, with an automatic migration of v1 files, only if a change cannot
   be additive.

## 8. Risks

| Risk | Mitigation |
|---|---|
| A refactor silently changes 2D trajectories | Phase 0 fixtures for every option and every example project; CI fails on any digest change |
| Extended path slower than today's morphogenesis path | Benchmarks per phase; the plain path is never routed through dispatch |
| Neighbour memory in 3D | Lookup strategies B/C with a memory budget (§3.4) |
| Float summation order differs between term sets | Fixed order of terms, documented in the reproducibility contract; no fused operations (as today) |
| 3D Crofton weights wrong | Same validation as 2D: straight interfaces at sampled orientations, deviation bounds in a test |
| The paper underspecifies the 3D limb | Document gaps explicitly, as the 2004 case study already does; report what does and does not reproduce |
| Browser memory in 3D | Browser size limit, slice-only frames and recordings, volumes only on request |
