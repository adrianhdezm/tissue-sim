# Mathematical model

TissueSim implements the two-dimensional extended large-Q Potts model, also called the
Cellular Potts Model, of Graner & Glazier, *Phys. Rev. Lett.* **69**, 2013 (1992).
Every parameter below is set in the project file (see [Project files](project-format.md)).
The default physics are the published values. Sections 5 and 6 describe the protocol of
the [`graner-glazier-1992`](../projects/graner-glazier-1992.yaml) example project.

Each statement below carries one of four provenance tags:

* **[P]**: stated explicitly in the paper.
* **[D]**: derived mathematically from the published model.
* **[A]**: an implementation assumption, made where the paper is silent.
* **[E]**: an optional extension beyond the original model.

## 1. State

* Square lattice of W × H sites, stored row-major. Site *i* carries a spin σ(i) ∈ {0, 1, …, N} **[P]**.
  A project may add a depth D for a cubic lattice of W × H × D sites (§12) **[E]**.
* A *cell* is the set of sites that share a spin. Cells need not be simply connected **[P]**.
* Each spin has a type τ(σ) ∈ {M, d, l}: medium, dark (high cohesivity), light (low
  cohesivity) **[P]**. Spin 0 is the medium, a single unconstrained "cell" **[A]**. In
  the paper the medium is one cell with its own type **[P]**. Projects may declare other
  or more types (§11) **[E]**.
* Cell areas a(σ) are the number of sites with spin σ **[P]**.

## 2. Hamiltonian

The paper's eq. (2):

```
H = Σ_{⟨i,j⟩} J(τ(σ_i), τ(σ_j)) · (1 − δ(σ_i, σ_j))  +  λ Σ_σ (a(σ) − A_τ(σ))² θ(A_τ(σ))
```

* `⟨i,j⟩` ranges over neighbouring site pairs. The paper uses a "next-nearest-neighbor
  square lattice", which is the 8-site Moore neighbourhood **[P]**. Every bond has
  weight 1 regardless of its length **[A]**. The paper gives no distance weights.
* **Bond counting.** Each *unordered* pair is counted once **[D]**. The offset set is
  symmetric under d → −d, so H_adh = ½ Σ_i Σ_d f(i, i+d). The full evaluation counts a
  pair from its lower-indexed site only.
* J is symmetric **[P]**. Published values: J(d,d) = 2, J(d,l) = 11, J(l,l) = 14,
  J(d,M) = J(l,M) = 16 **[P]**. J(M,M) never enters H, because the medium is a single
  cell; it is set to 0 by convention **[A]**.
* Same-spin pairs contribute 0, even when J(τ,τ) ≠ 0. Distinct cells of the same type
  pay J(τ,τ) **[P]** (through the Kronecker δ).
* The paper excludes the medium from the area term by giving it a negative target area
  and a step function θ **[P]**. TissueSim uses the equivalent rule "no area term for
  type M" **[D]**.
* A = 40 for both cell types **[P]**, and λ = 1 **[P]**.
* A cell that has lost all its sites still contributes λA² **[D]**. This follows from
  summing over all spins, and it keeps the local ΔH of removing a cell's last site
  consistent with the full H.

The published J values satisfy the paper's sorting condition (its eq. 3):
0 < J(d,d) < [J(d,d)+J(l,l)]/2 < J(d,l) < J(l,l) < J(l,M) = J(d,M). In numbers:
2 < 8 < 11 < 14 < 16 **[D]**.

## 3. Local energy change

Copying spin σ′ from a neighbour into site s, whose spin is currently σ, changes only
the bonds (s, s+d) and the areas of σ and σ′ **[D]**:

```
ΔH_adh  = Σ_d [ J(τ′, τ_{s+d})(1 − δ(σ′, σ_{s+d})) − J(τ, τ_{s+d})(1 − δ(σ, σ_{s+d})) ]
ΔH_area = λ[1 − 2(a(σ) − A)]   (omitted if σ is the medium)
        + λ[1 + 2(a(σ′) − A)]  (omitted if σ′ is the medium)
```

The second line uses (a−1−A)² − (a−A)² = 1 − 2(a−A) and (a+1−A)² − (a−A)² = 1 + 2(a−A).
There is no factor ½ in ΔH_adh, because each changed bond appears exactly once in H.
The tests check that the local ΔH equals H(after) − H(before) on random states. They
cover Moore and von Neumann neighbourhoods, periodic and non-periodic edges,
non-integer J and λ, arbitrary relabelling including to the medium, and cell
disappearance (`simulation::tests`).

## 4. Dynamics

* At each attempt, a site is chosen at random and may take the spin of one of its
  neighbours **[P]**. The target is uniform over all sites, and the source direction is
  uniform over the 8 neighbour offsets **[A]**.
* Acceptance, with k_B = 1 **[P]**:
  * T > 0: P = 1 if ΔH ≤ 0, otherwise exp(−ΔH/T).
  * T = 0: P = 1 if ΔH < 0, ½ if ΔH = 0, 0 if ΔH > 0.
* T = 10 **[P]**.
* 1 MCS = 16 × (number of sites) attempts **[P]**. Null moves (source spin equal to
  target spin) count towards time **[A]**, which is standard for this proposal scheme.
* Updates are sequential. There is no connectivity constraint, and cells may disappear
  **[P]** (the paper says cells "need not be simply connected"). Disappearances are
  counted (`disappeared_cells`) and never occurred in the reference runs.
* **Detailed balance [D].** The proposal s ← s+d has probability 1/(W·H·8), and the
  reverse proposal s+d ← s has the same probability. With Metropolis acceptance the
  chain therefore satisfies detailed balance with respect to exp(−H/T). Absent
  neighbours on non-periodic edges are null moves, which keeps the proposal symmetric.

## 5. Protocol (Graner–Glazier project)

1. A square aggregate of rectangular cells "of various sizes", with A = 40 **[P]**.
   Tiling details **[A]**: side S = round(√(N·A)), R = round(√N) horizontal bands, and
   cut positions jittered by ±25% of the nominal spacing.
2. All cells share one type and equilibrate for 400 MCS until the aggregate is round
   **[P]**. Dark is used as the type **[A]**. Equilibrating with light cells leaves the
   aggregate squarish; see the [case study](case-studies/graner-glazier-1992/reproduction.md).
3. Cell types are assigned at random **[P]**. Exactly round(0.5·N) cells are dark **[A]**.
4. The clock is reset and sorting runs for 10 000 MCS **[P]** (`protocol.simulation_mcs`).
5. Displayed patterns and statistics come after 2 annealing MCS at T = 0 **[P]**. They
   are applied to an isolated copy, and the primary run continues unannealed **[A]**.
6. Boundary lengths are expressed as fractions of the total boundary length **[P]**.
   The estimator is a Cauchy–Crofton pair count **[A]**; see
   [numerical-methods.md](numerical-methods.md).
7. Fig. 2(a) is fitted with logarithmic fits over [5, 4000] MCS. The paper reports
   R² > 0.97 **[P]**. In a project this is `analysis.log_fits`.

## 6. Parameters the paper does not give

The values below are those of the `graner-glazier-1992` project. The defaults of a new
project differ only in size: 200 × 200 sites and 400 cells.

| Quantity | Graner–Glazier project | Expected influence |
|---|---|---|
| Number of cells | 1024 | Sets the ratio of edge to bulk boundary. Supported by Fig. 2(b), see the case study |
| Lattice size | 300 × 300 | None once the aggregate is far from its periodic images |
| Boundary condition | periodic | None, with a ≥ 36-site medium margin |
| Dark fraction | 0.5 | Strong effect on the absolute homotypic fractions, see the case study |
| Equilibration type | dark | Shape of the initial aggregate |
| Rectangle jitter | 0.25 | Initial size distribution; erased by equilibration |
| Proposal distribution | uniform over 8 directions | Time scale per MCS |
| Boundary estimator | Crofton | ≤ 0.005 effect on the fractions, measured |
| Seed | 42 (sweeps: 42–46) | Run-to-run variability |

## 7. Extensions present in 0.1.0

All of these are **[E]** with respect to the 1992 model. The options added for
Glazier & Graner, *Phys. Rev. E* **47**, 2128 (1993) are described in §8.

* The von Neumann neighbourhood and non-periodic boundaries, available as options.
* Extra observables: ⟨n⟩ and μ₂–μ₄ of interior cells (edge contacts, and with corner
  contacts as `*_moore`), mismatched-bond counts per type pair (`bonds_*`), counts of
  fragmented cells, mean area by cell type, and the type–type correlation C(r)
  (`type_correlation_{raw,annealed}.csv`; definition in
  `crates/tissue-sim-core/src/correlation.rs`).

## 8. Options for Glazier & Graner (1993)

The 1993 article uses the same Hamiltonian and dynamics, and four options that the
1992 model does not need. All are off unless set in the project, and a project that
does not set them runs exactly as before.

* **Per-type target areas** (`target_cell_area_dark`, `target_cell_area_light`). The
  paper's Eq. (2) already writes A_τ(σ) **[P]**. During equilibration every cell has the
  equilibration type and its area; the aggregate side is round(√(N·A)) with that area
  **[A]**. On typing, each cell takes the target area of its new type **[A]**. Used for
  the vacancy-nucleation experiment (A_l = 20, A_d = 40, Fig. 28).
* **Typing by position** (`initialization.typing: by_position`, `light_side`). The cells
  whose centroids lie nearest `light_side` become light, the rest dark; the number of
  dark cells is still round(dark_fraction · N) **[A]**. Draws no random numbers. Used
  for engulfment ("upper half light, lower half dark", Figs. 18–19 **[P]**). Lattice
  row 0 is the top of the rendered images.
* **Equilibration overrides** (`initialization.equilibration_temperature`,
  `equilibration_lambda_area`, `equilibration_adhesion_matrix`). The paper equilibrates
  one homotypic aggregate (J = 2, J(cell, M) = 8, T = 5, λ = 1) and uses it, randomly
  typed, as the initial condition of every experiment **[P]**. With the overrides the
  initial condition no longer depends on the run's T, λ or J, so all runs of a
  temperature or λ series with the same seed start from the same pattern **[D]**: the
  equilibration attempts consume the same random numbers whatever the run's parameters.
  The run's parameters take over at t = 0.
* **Medium nucleation** (`medium_nucleation_probability: p`). The paper's dynamics copy
  only a neighbour's spin, which "suppress[es] the nucleation of heterogeneous spins";
  Fig. 28 is run with "the constraint on vacancy nucleation removed" **[P]**. The paper
  does not say how, nor how often. In TissueSim each attempt proposes the medium spin
  with probability p, and a neighbour's spin otherwise **[A]**, from t = 0 on; the
  equilibration of the initial aggregate and the T = 0 annealing before a measurement
  never nucleate **[A]**. p is a free parameter,
  and whether a cavity forms depends on it (see the 1993 case study). Proposals are then no
  longer symmetric between a site and its neighbour, so detailed balance with respect to
  exp(−H/T) no longer holds exactly **[D]**.

## 9. Morphogenesis (Izaguirre et al. 2004)

The optional `simulation.morphogenesis` block adds the multi-model approach of
J. A. Izaguirre et al., *Bioinformatics* **20**, 1129 (2004) (CompuCell). In this
section **[P]** means stated in *that* article. With respect to the 1992 model all of it
is **[E]**. A project without the block runs exactly as described in §§1–8; with it,
§§1–4 still hold, extended as follows. See also
[`compucell-comparison.md`](compucell-comparison.md) and the
[limb case study](case-studies/izaguirre-2004/reproduction.md).

### 9.1 Geometry

* The limb grows away from `proximal_side` (default `bottom`). A site has a *lateral*
  coordinate (across the limb) and a *distal* one (distance in sites from the proximal
  edge) **[A]**.
* `initialization.region` makes the initial aggregate tile a rectangle (the band of
  mesenchyme the limb grows from) instead of the centred square; the tiling has
  round(√(N·h/w)) rows **[A]**.
* **Domain.** At the end of MCS t the domain length is
  L(t) = min(L₀ + g · max(0, t − t₀), distal length) **[A]** (the paper grows the
  domain without giving a rate **[P]**). A copy into a site whose distal coordinate is
  ≥ ⌊L⌋ is refused before ΔH is computed, without an acceptance draw **[A]**.

### 9.2 Hamiltonian: haptotaxis

The paper's eq. (3) adds E = μ(σ)·C(x) for chemotaxis/haptotaxis **[P]**. With the sign
that makes cells move *up* the SAM gradient (“condensing cells … adhere to SAM” **[P]**),
TissueSim adds

```
H_hapt = − Σ_sites μ(τ(σ(i))) · SAM(i)
ΔH_hapt = − (μ(τ′) − μ(τ)) · SAM(s)     for a copy of σ′ into site s held by σ
```

**[A]**: the potential is per site and depends only on the type, so the change of a
copy is local and exact; the tests check that the local ΔH (adhesion + area + haptotaxis)
equals the change of the full H. μ(condensing) = 25 **[P]**.

### 9.3 Fields

* **Schnakenberg RD** (eq. 5) **[P]**:
  ∂u/∂t = γ(a − u + u²v) + D_u∇²u, ∂v/∂t = γ(b − u²v) + D_v∇²v, with D_u = 1,
  D_v = d. Published: a = 0.017, b = 1.015, d = 7.1; γ = 80, 200, 800 in the proximal,
  middle and distal thirds **[P]**. Homogeneous steady state u* = a + b,
  v* = b/(a + b)² **[D]**.
* **Grid.** One grid cell covers `grid_scale` × `grid_scale` sites (the paper: 4
  **[P]**). Five-point Laplacian, forward Euler, no-flux edges **[P]**. The validator
  requires dt · max(D_u, D_v)/dx² ≤ 1/4 **[D]**. γ is evaluated at the centre of each
  grid row **[A]**.
* **Integrated rows.** Without `active_zone`, every row inside the domain. With it, the
  rows covering distal positions [L − apical − length, L − apical) **[A]** (the paper's
  apical, active and frozen zones **[P]**, sizes not given). Every other row keeps its
  values.
* **Initial state.** u*, v* multiplied by 1 + η·U(−1, 1) independently per grid cell and
  field, drawn at t = 0 from the simulation's stream **[A]**.
* **Sampling.** The lattice reads the grid by bilinear interpolation at site centres,
  clamped at the edges **[A]** (“interpolating the coarser spatial grid” **[P]**).
* **SAM.** One value per lattice site. Each MCS: SAM ← (1 − decay)·SAM + s(τ) at every
  site, where τ is the type of the cell holding the site **[A]**; s(condensing) = 0.005
  **[P]**.

### 9.4 Biology step

Once at the end of every whole MCS of the run (t ≥ 1), never during the equilibration of
the initial aggregate or the T = 0 annealing of a measured copy **[A]**, in this order
**[A]** (the paper's Algorithm 1 interleaves RD and CPM steps **[P]**):

1. the domain length is updated (9.1);
2. `steps_per_mcs` RD steps on the integrated rows (the paper: 5 in Table 2, 50 in the
   text **[P]**);
3. SAM decay and secretion;
4. **differentiation** (Algorithm 4 **[P]**): a cell of type `from` whose *mean
   activator over its sites* exceeds `threshold` becomes type `to` **[A]**, keeping any
   growth it had. It is the first row of the cell-type map (§11.3), followed by any
   `type_transitions`;
5. **growth and division** (Algorithm 3 **[P]**): if the cell density (occupied sites /
   domain sites) is below `target_density` **[A]**, every cell of a type with doubling
   time τ_d > 0 raises its target area by A/τ_d per MCS up to 2A **[A]**. A cell whose
   area reaches 2A divides: a breadth-first search through its 4-connected sites, from a
   boundary site drawn uniformly at random, assigns the first ⌊area/2⌋ sites visited to
   a new cell of the same type **[P]** (BFS) / **[A]** (start and size); both cells get
   the target area A. If the search cannot reach that many sites (a fragmented cell), the
   cell does not divide that step **[A]**.

### 9.5 What the paper does not let us use as published

* The differentiation threshold 0.75 **[P]** is below u* = 1.032 **[D]**, so it would
  turn every cell at once; the case study uses 1.27.
* The two CPM:RD ratios (1:5, 1:50) **[P]** at dt = 2e-6 make the patterns form far
  more slowly than the domain grows; the case study uses 2e-3 RD time units per MCS.

The case study discusses both.

## 10. Surface constraint (Cickovski et al. 2005)

The optional `surface_constraint` adds CompuCell3D's surface term (paper eq. 7)
**[P]**:

```
H_surface = λ_s Σ_{σ ≠ medium} (s(σ) − S_τ(σ))²
```

* s(σ) is the number of bonds, which are the site pairs of the Hamiltonian's
  neighbourhood, between a site of σ and a site of another cell, the medium included
  **[A]**. It is a perimeter in 2D and an area in 3D, in units of bonds. With the Moore
  neighbourhood a straight edge of length ℓ counts about 3ℓ bonds, so targets are
  given in bonds, not lattice lengths.
* A copy into site s changes only the surfaces of the losing and the gaining cell **[D]**:
  with k existing neighbours of s, of which n_old belong to the losing cell and n_new to
  the gaining one, Δs_old = 2 n_old − k and Δs_new = k − 2 n_new. Bonds to third cells
  keep counting for them.
* Cells that have disappeared contribute λ_s S² (s = 0), as in the area term **[D]**.
* The surfaces are kept incrementally by a cell watcher and checked against a full
  recount by `verify_invariants`.


## 11. Named cell types and the cell-type map

### 11.1 Cell types

`simulation.cell_types` lists the biological types by name, at most 15 **[E]**. The
default is `[dark, light]`, the types of Graner & Glazier (1992); a project that does not
list them reads, runs and saves exactly as before.

* Type k ≥ 1 is the k-th name; the medium is type 0. Names use `a–z`, `0–9` and `_`, and
  `medium` is reserved.
* `adhesion_matrix` has n + 1 rows: the medium, then the types in order. It must be
  symmetric.
* Per-type values are maps from names to values: `target_cell_areas`, `haptotaxis`,
  `sam.secretion`, `growth.doubling_mcs`, `surface_constraint.target`. Types that a map
  does not list take its default (0, or `target_cell_area` for areas). Saved projects list
  every declared type, in declaration order.
* `initialization.type_fractions` gives the fraction of each type after equilibration
  (it must sum to 1, and is required with more than two types). Cell k of the shuffled
  order takes the type whose cumulative count, ⌊N·Σ f + ½⌋, first exceeds k. For two
  types this is exactly the rule of `dark_fraction` **[D]**.
* `initialization.equilibration_cell_type` defaults to `dark`, which stands for the first
  declared type when there is no `dark` type.
* `typing: by_position` needs exactly two types.

Measurement columns are generated from the names: `<type>_cells`, `mean_area_<type>`,
`boundary_<a>_<b>` and `fraction_<a>_<b>`. Boundary categories list homotypic pairs in
declaration order, then heterotypic pairs a < b, then type–medium pairs. For the default
types these are the columns of earlier versions, in the same order.

### 11.2 Prescribed gradients

`morphogenesis.gradients` declares named fields that are not solved but prescribed: a
piecewise-linear profile along the axis, constant beyond its first and last points, as
the FGF of Cickovski et al. (2005), eq. 10 **[P]**:

```yaml
gradients:
  - name: fgf
    origin: tip            # positions measured from the domain tip (default: base)
    points: [[0, 1.0], [8, 1.0], [24, 0.0]]   # [position (sites), value]
```

The position of a site is its distal coordinate d (`origin: base`) or L(t) − d, with L(t)
the current domain length (`origin: tip`), so a tip gradient moves with the growing
domain **[A]**. Gradients are listed with the other fields (`field_names`) and are written
as field images by the CLI.

### 11.3 Cell-type map

`morphogenesis.type_transitions` is CompuCell3D's Cell-Type plugin driven by a table
**[P]** (the state diagram of Cickovski et al. 2005, Fig. 8):

```yaml
type_transitions:
  - from: non_condensing
    to: condensing
    when:
      - {field: activator, above: 1.27}
      - {field: fgf, below: 0.5}
```

* A condition compares the mean of a field (`activator`, `inhibitor`, `sam` or a
  gradient) over the cell's sites with a threshold: `above` holds for mean > value,
  `below` for mean < value. The conditions of a row are combined with AND **[A]**.
* Once per MCS, in the biology step (§9.4, item 4), the means of every field a condition
  reads are computed for the current state. Then each cell, in id order, takes the first
  row whose `from` is its type and whose conditions all hold **[A]**. A cell changes type
  at most once per step, and the order of the rows is a priority.
* A cell that changes type takes the target area of its new type, plus any growth it had.
* `differentiation: {from, to, threshold}` is the row
  `{from, to, when: [{field: activator, above: threshold}]}` placed before the table, so
  projects that use it run as before (the morphogenesis fixture is unchanged).

## 12. Three-dimensional lattices

A project with `simulation.depth: D` (D ≥ 3; the default 1 is a 2D lattice) runs on a
cubic lattice of W × H × D sites, as in CompuCell3D (Cickovski et al. 2005) **[E]**.
Sites are stored as `(z·H + y)·W + x`. The Hamiltonian, the dynamics and the constraints
are those of §2–§4 with "area" read as volume.

### 12.1 Neighbour orders

The neighbours of order n are every site whose squared distance is at most the n-th
distinct squared distance (CompuCell3D's `NeighborOrder`) **[P]**:

| Order | 2D sites | 3D sites |
|---|---|---|
| 1 | 4 (von Neumann) | 6 (faces) |
| 2 | 8 (Moore) | 18 (+ edges) |
| 3 | 12 | 26 (+ corners) |
| 4 | 20 | 32 |
| 5 | — | 56 |

* `neighbor_order` sets the bonds of the adhesion energy. It overrides `neighborhood`
  (`von_neumann` is order 1, `moore` order 2), which stays valid in 2D.
* `proposal_neighbor_order` (default: the bond order, at most the bond order) sets the
  candidate source sites of a copy attempt. CompuCell3D uses order 1 for proposals and a
  larger order for bonds **[P]**. A lower order changes the dynamics, not the energy.
* Every bond has weight 1 **[A]**, in 2D and 3D alike. Order 1 bonds give strongly
  anisotropic surface energies on a cubic lattice; orders 2–3 are the usual choice.

### 12.2 Boundary conditions per axis

`boundary_condition` is either one value for every axis (as before) or a map
`{x, y, z}` of `periodic` / `non_periodic` **[E]**. A 2D lattice ignores `z`.
Measurements, division and the neighbour lists all follow the same rule.

### 12.3 Initial aggregate

The aggregate is a centred cube of side ⌈(N·A)^{1/3}⌉ (A the target volume), or the box
`initialization.region: {x, y, z, width, height, depth}`. It is cut into
round(N^{1/3}) slabs along z, each slab into round(√n) bands along y and each band into
boxes along x, with the jittered cuts of the 2D tiling (§5) **[A]**. Equilibration and
typing then follow §5; typing by position reads the x and y coordinates (or z, for
`light_side: front` or `back`).

Instead, `initialization.pif` names a CompuCell3D PIF file (`cell type x1 x2 y1 y2 z1 z2`
boxes) that gives the cells and their types, in 2D or 3D. The tiling, the
equilibration and the typing are then skipped; cells take their type's target area, and
the random stream is first used at t = 0 **[E]**.

### 12.4 Morphogenesis in 3D

The morphogenesis block (§9) runs on 3D lattices **[E]**:

* **Axis.** `proximal_side` may also be `front` (z = 0) or `back` (z = D − 1). Each site
  has a lateral, a *transverse* (the second direction across the limb) and a distal
  coordinate. The domain, the zones and the gradients depend on the distal coordinate
  only, as in 2D.
* **Reaction–diffusion.** The grid is 3D (`grid_scale³` sites per grid cell), the
  Laplacian has seven points, sampling is trilinear, and the explicit scheme needs
  dt·max(D)/dx² ≤ 1/(2·dim) = 1/6 (1/4 in 2D), which the validator enforces **[A]**.
  Diffusion is isotropic; the paper's per-axis coefficients and cubic restoring terms are
  not implemented.
* **Division.** The breadth-first split (§9.4) searches face-connected sites (6 in 3D).
  `growth.division` may instead cut by a plane through the centroid perpendicular to the
  cell's longest axis of inertia (`long_axis`, Cickovski et al. 2005 §3.1 **[P]**) or
  with a uniformly random normal (`random_plane`). The axis is computed from the cell's
  sites at division (Jacobi rotations on the second-moment matrix, positions unwrapped
  across periodic edges), so no per-copy watcher is needed **[A]**. The sites strictly on
  the positive side form the daughter. These options work in 2D as well.
* **Density-triggered growth** (Cickovski et al. 2005 §6, Fig. 9 **[P]**):
  `domain.density_trigger: {threshold, window, growth, pause_mcs}`. Once per MCS, unless
  division is paused, the fraction of sites occupied by cells in the last `window`
  distal rows below the domain limit is compared with `threshold`; above it the domain
  grows by `growth` sites and no cell divides for the next `pause_mcs` MCS. The paper
  gives the mechanism but not the box or the numbers **[A]**. It adds to
  `growth_per_mcs`, which may be 0. It works in 2D as well.

The projects in `projects/cickovski-2005/` use all of these; the
[case study](case-studies/cickovski-2005/) lists which of their values the paper gives.

### 12.5 Measurements and names

* `boundary_*` columns are interface areas and `aggregate_perimeter` the aggregate's
  surface area, from a Crofton estimator on the 26-neighbour pair graph
  ([numerical methods](numerical-methods.md#boundary-length-estimator)). Contacts,
  neighbour numbers and fragmentation use face adjacency.
* Column names do not change with the dimension: in 3D, `mean_area_*` is a mean volume
  and `aggregate_area` a volume. In the project, `lambda_volume`,
  `target_cell_volume` and `target_cell_volumes` are accepted as aliases of the area
  names **[E]**.

### 12.6 Physics checks

`cargo run --release -p tissue-sim-core --example physics_3d` (numbers from one run):

1. **A single cell relaxes towards a sphere only with long-range bonds.** A 10³ cube
   (V = 1000, T = 3, λ = 1, J per order chosen so that a flat face costs the same) after
   400 MCS. The ratio of half-extents along the body diagonals and along the axes is
   √3 = 1.73 for a cube and 1 for a ball:

   | Bond order | Neighbours | Diagonal/axis extent |
   |---|---|---|
   | 1 | 6 | 1.73 → 1.73 (stays a cube) |
   | 2 | 18 | 1.73 → 1.09 |
   | 3 | 26 | 1.73 → 1.02 |

   With order-1 bonds the surface energy is that of the L1 metric, minimised by the cube
   itself; this is why order 1 is a poor choice for bonds in 3D **[A]**.
2. **Sorting follows the J hierarchy in 3D.** 125 cells (V = 64, half dark) with the
   Graner–Glazier ordering J_dd < J_dl < J_ll < J_dm = J_lm, order 3: the dark–light
   boundary fraction falls from 0.33 to 0.17 in 600 MCS, dark–medium from 0.15 to 0.07,
   and light–medium rises from 0.18 to 0.26: the light cells engulf the dark ones, as in
   2D.
3. **Rounding is faster with a larger cell–medium J** (after Mombach et al. 2005). A cube
   of 27 cells, J_cc = 1, T = 3. Sphericity π^{1/3}(6V)^{2/3}/A (1 for a ball; the
   Crofton areas give 0.89 for the starting cube) after 5 MCS: 0.918, 0.950 and 0.964
   for J_cm = 1.5, 3 and 6. Later, the shape at J_cm = 6 stops at 0.969: at this J/T the
   surface is below its roughening transition and keeps lattice facets, while at
   J_cm = 1.5 thermal roughness keeps the measured area high. Only the J_cm = 3 aggregate
   ends near a ball (0.995 at 200 MCS).

## 13. Per-type physics and cell death

These blocks follow the CompuCell3D plugins used by Shirinifard et al. (2009); the
CompuCell3D semantics are those of the source, listed in
[`plans/cell-death-and-tumour-growth.md`](plans/cell-death-and-tumour-growth.md) §2.7.
They cannot be combined with `morphogenesis`.

### 13.1 Volume constraint with a λ per type

`volume_constraint: { lambda: {τ: λ_τ} }` replaces the core area term with

  H_volume = Σ_{σ ≠ medium} λ(τ_σ) (a_σ − A_σ)²,

where A_σ is a **real** target per cell. It starts at the cell's integer target area
(`target_cell_areas`) and then changes with death (§13.3) and growth. The core λ_area
then acts as 0, and the breakdown reports this term as `area`.

### 13.2 Surface constraint with a λ per type and its own neighbourhood

`surface_constraint.lambda_by_type` gives λ_s per type (unlisted types use `lambda`), and
`surface_constraint.neighbor_order` counts the surface over a lower neighbour order than
the bonds of the Hamiltonian (CompuCell3D counts it over the 6 face neighbours, order 1).
With either, each cell has a real target surface that starts at its type's `target`.

### 13.3 Temperature per type

`temperature_by_type: {τ: T_τ}` (CompuCell3D's `CellMotility`). A copy between two cells
uses min(T_τ, T_τ′); a copy between a cell and the medium uses the cell's T_τ. Unlisted
types use `temperature`. At a run temperature of 0 (the annealing of measured copies),
every copy uses T = 0.

### 13.4 Death

`death: {τ: {shrink_per_mcs: k, floor: f}}` declares dying types. Every MCS, the target
volume of each live cell of a dying type falls by k, down to `floor` if given. Without
a floor (CompuCell3D's behaviour) the target keeps falling below zero, so the pressure
on the cell keeps growing until the dynamics take its last site. The cell has then
disappeared: its id never returns, and `disappeared` counts it. No site is ever
rewritten outside a Metropolis copy. A dying type is terminal: no rule may change it.

`apoptosis: [{from, to, probability}]`: every MCS, each live cell of type `from` (in id
order) draws one uniform number per row and turns into `to` below the probability.
`deaths` counts the cells that turned into a dying type this way or through the
cell-type map.

Order within an MCS (after the copy attempts): apoptosis, then death.

Observables (`Simulation::biology`, one CSV column each): `mcs`, `cells_<type>` and
`volume_<type>` (live cells and their sites), `deaths`, `apoptoses`, `disappeared`.

## 14. Diffusing fields

`fields: [...]` declares chemical fields c(x) on the cell lattice, one real value per
site. Each MCS, after the copy attempts and before every other biological rule, every
field first applies its sources and then diffuses (CompuCell3D's order: secretion,
then the solver).

### 14.1 Sources

At each site x of type τ (medium is a type here):

1. `fixed: {τ: c₀}` sets c(x) = c₀ (blood vessels hold the oxygen pressure);
2. `secretion: {τ: s}` adds s;
3. `uptake: {τ: {max, relative}}` removes min(max, relative · c(x)), with c(x) taken
   before the secretion of step 2 (CompuCell3D's `SecretionPlugin` order).

### 14.2 Solvers

**Explicit** (`solver: { explicit: { steps_per_mcs: n } }`): n forward-Euler steps of
∂c/∂t = D∇²c − k c with the face-neighbour Laplacian, each step

  c′(x) = c(x) + D Σ_faces (c(y) − c(x)) − k c(x),

where a face across a no-flux edge is left out and k is skipped in the types of
`no_decay_in`. Stability needs 2·dim·D + k ≤ 1 (checked at load; see §18.5).

**Kernel** (`solver: { kernel: { order: K, coarse_grain: g } }`): CompuCell3D's
`KernelDiffusionSolver`. The field is sampled on a coarse grid (one site in g per axis,
the lower corner of each g-block) and convolved with the discrete Gaussian

  w(d) ∝ exp(−g² d² / (4D)),  d² over the first K neighbour shells,

normalised to sum 1 and multiplied by exp(−k) when there is decay. The result is
written back to every site of the block. One application is the Green's function of
the diffusion equation over one MCS, truncated to K shells, so D can far exceed the
explicit stability bound. It needs periodic axes and g dividing every dimension.

Observables: `<field>_mean`, `_min`, `_max` over the lattice and `<field>_mean_medium`
over the medium sites.

## 15. Cell behaviour from the fields

`cell_behaviour` reads the fields of §14 once per MCS, after they are solved. A cell
reads a field at the site nearest its centre of mass: the centre, unwrapped across
periodic edges, rounded half away from zero per axis (CompuCell3D's
`int(round(xCM/volume))`). Centres are kept exactly, in integers, by a watcher that
every accepted copy updates. MCS are counted from 0 here, as in CompuCell3D, so
`after_mcs: 100` means "in MCS 101 and later".

Cells are visited in id order. For each cell, with the type it has at the start of the
step:

1. **Growth** (`growth: [{types, field, volume_rate, surface_rate, k, above,
   after_mcs, contact}]`): with c the field's value,

     A_σ += volume_rate · c/(k + c),  S_σ += surface_rate · c/(k + c)

   (eqs. 4–5 of Shirinifard et al. 2009), only where c > `above` if given, and only
   while the cell's common surface with cells of the `contact.with` types, counted over
   face bonds, is below `contact.below` (CompuCell3D's `commonSurfaceArea`).
2. **Type change** (`transitions: [{from, to, field, below | above, after_mcs}]`): the
   first rule whose `from` holds the cell's type and whose threshold holds changes its
   type. Targets are kept. A change into a dying type counts as a death.

Then apoptosis and death (§13), and last **division** (`division: [{types,
above_volume, daughter}]`): every cell whose volume exceeds `above_volume` divides. The
mother keeps its type; the daughter takes `daughter`; both restart from the base
targets of their types (`target_cell_areas` and the surface `target`). The cut is
`division_method`: by default a breadth-first search from a random boundary site
(CompuCell3D's `Mitosis` searches breadth-first from the site whose copy crossed the
volume), or a plane (`long_axis`, `random_plane`). CompuCell3D divides during the MCS,
right after that copy; here every structural change happens between MCS.

Observables: `transitions` and `divisions`.

## 16. Elastic links and chemotaxis

### 16.1 Links

`links: {types, lambda, target_length, max_length}` (CompuCell3D's `PlasticityTracker`
and `PlasticityEnergy`). At t = 0, every two cells of the listed types that share a face
are linked. A link of length l, the minimum-image distance between the two centres of
mass, adds

  H_link = λ (l − l_t)²  for l < l_max, and 0 beyond.

The ΔH of a copy is computed from the centres after the copy, exactly (the centres are
kept in integers): for every link of the two cells involved and shorter than l_max
before the copy, λ((l′ − l_t)² − (l − l_t)²). A cell that loses its last site loses its
links' energy. At the end of every MCS, links longer than l_max break for good
(`ruptured_links`); cells born later have none. Observables: `links`,
`ruptured_links`; the energy breakdown's `links`.

`update: compucell3d` follows CompuCell3D's own tracker instead (read in the 3.6.2 and
4.10 sources, and checked against a CompuCell3D 4.10 run of the same lattice):

* every cell keeps its own, sorted list of linked cells, not necessarily returned. At
  t = 0 every two face neighbours of the listed types link both ways;
* whenever a copy takes a site from a cell, its list becomes the cells of the listed
  types it then shares a face with, **whatever its own type**, and each of them adds it
  to its list. Nothing else removes a link: a link at least l_max long exerts no force
  but stays;
* ΔH of a copy sums, over the list of the cell that loses the site and then over the
  list of the cell that gains it, λ·Δl·(2(l − l_t) + Δl) for l < l_max, with l before
  the copy and Δl its change; a cell of one site adds −λ(l − l_t)² instead. A link of
  the gaining cell to the losing one repeats the term computed just before it, as
  CompuCell3D's loop does. ΔH is therefore not a difference of the energy breakdown's
  `links` (each linked pair once).

`links` counts the linked pairs and `ruptured_links` those at least l_max apart. In
CompuCell3D, and here, this rule links tumour cells to the vessel cells they touch,
and it holds vessel cells some 13 % smaller and tighter than links formed once
(the case study of Shirinifard et al., 2009).

### 16.2 Chemotaxis

`chemotaxis: [{field, type, lambda, saturation, towards}]`, CompuCell3D's `merks`
algorithm. A copy from the source site s into the target site t adds, for each row,

  ΔH = λ (f(c_s) − f(c_t)),  f(c) = c, or c/(saturation + c),

when the copying cell is of `type` and the replaced cell (the medium included) is of a
`towards` type; otherwise, with the same formula, when the replaced cell is of `type`
and the copying cell of a `towards` type. An empty `towards` list allows every type.
λ > 0 drives the cell up the field. A restricted `towards` list is the contact
inhibition of Shirinifard et al. (2009): endothelial cells extend only into medium and
tumour cells. The rule is not the gradient of a potential, so it has no share in the
full Hamiltonian.

## 17. Immune cells: frozen types, scattered cells, persistence and dendrites (Beltman et al. 2007)

The blocks of the T-cell–DC model of Beltman, Marée & de Boer (2007); the readings of
details the paper leaves open are listed in `docs/plans/t-cell-dc-interactions.md`, and
the case study is `docs/case-studies/beltman-2007/`.

### 17.1 Frozen types

`frozen: [types]` (CompuCell3D's `Freeze`): a copy into or out of a site of a cell of a
frozen type is refused before ΔH is computed. Frozen cells keep their sites for the
whole run; their bonds still count in H.

### 17.2 Scattered initial condition

`initialization.scatter: {cells: [{type, count, size, placement}], rods: {type, count,
radius, length}}` builds the initial lattice from the seed, with no equilibration and
no typing (the types are given, as with a PIF file), and the clock starts at t = 0:

1. the groups with `placement: grid`, in list order: `count` must be n^d, and cell k
   is a cube of `size` sites a side centred (corner at ⌊(2g + 1)·N/(2n)⌋ − ⌊size/2⌋ per
   axis, g the grid index, x fastest) in grid box k of the lattice divided into n^d boxes;
2. the rods: a segment of `length` with a uniform random centre and a direction uniform
   on the sphere; the rod is every site whose integer coordinates lie within `radius`
   of the segment, wrapped across periodic edges. A site already claimed stays with its owner;
   a rod left with no site is dropped;
3. the groups with `placement: random`, in list order: each cell a cube of `size`
   sites at a uniform random corner, retried (up to 100 000 times) until every site of
   the cube is free.

Cell ids follow that order. The cells then grow to their targets in the run itself.

### 17.3 Persistent motility and stop signals

`persistence: {types, max_propensity, decay, interval_mcs, retraction, min_displacement,
on_stop, restart, whole_site_centres, stop: {types, by, at_updates, passive}}`. Each cell σ of a listed type has a unit polarity p_σ and a propensity μ_σ. A copy
of σ into site s adds

  ΔH = −μ_σ cos α,  cos α = p_σ · (x_s − c_σ) / |x_s − c_σ|,

with c_σ the centre of mass before the copy (minimum image) and x_s the site's
coordinates; with `retraction: true`, a copy taking a site from such a cell τ also adds
+μ_τ cos α_τ (the same expression for τ). The rule is not the gradient of a potential
and has no share in the full H.

At t = 0 every polarity is uniform on the sphere (circle in 2D) and μ = μ_max. At the
end of every MCS t with t mod Δt = 0, the displacement d = c_σ(t) − c_σ(t − Δt) (minimum
image) becomes the polarity, and μ = μ_max·exp(−ρ(1 − cos β)), β the angle between d
and the previous polarity. A displacement shorter than `min_displacement` sites (default
0, so only a zero displacement) is a stop: with `on_stop: keep` (default) it changes
nothing, with `on_stop: random` the polarity becomes uniform on the sphere and
μ = `restart`·μ_max (default 1), and with `on_stop: turn` the polarity becomes uniform
on the sphere and μ follows the turning rule above for that new polarity. With
`whole_site_centres: true` the displacement is taken between centres rounded down to
whole sites (as a code that stores the mean position in integers would); α in the term
still uses the exact centre. While persistence is on, the centres are recomputed from
the lattice at the end of every MCS, so a cell spanning more than half the lattice (a
long dendritic cell) keeps a consistent centre.

`sweep: permutation` (a simulation field, default `random`) changes the attempt order:
each pass over the lattice visits every site exactly once, in an order reshuffled
(Fisher–Yates) at the start of the pass, instead of drawing targets independently. The
source direction and acceptance rule are unchanged, so with one attempt per site per MCS
every site is a target exactly once per MCS; this lowers the noise of a cell's
centre-of-mass displacement over a few MCS. The order is saved in checkpoints.

Stop signals: a cell of a `stop.types` type that shares at least one face (a pair of
first-order neighbours) with a cell of a `stop.by` type has μ = 0 in the term, checked
at the end of every MCS. When that contact ends, the update above is applied at once
to the displacement since the last update. With `at_updates: true` the contact is
checked only at the end of the MCS of a polarity update (t mod Δt = 0): a stopped cell
stays stopped until the next update, and a cell that loses its contact is released with
that update. With `passive: true` (needs `retraction`), a copy that gives a site of any
cell τ to a stopped cell σ adds only −μ_σ cos α_σ = 0, without τ's retraction term: a
stopped cell does not pull at its neighbours' rears. Observables: `propensity_mean` (over the
persistent cells) and `stopped_cells`.

### 17.4 Dendrites

`dendrites: {types, bundles, extension_energy, max_growth_mcs, max_failures,
retraction_probability, stop_types, anchor, start_half_width, contact: {with, types,
retraction_probability, reach, face}, protection}`. Each cell of a listed type has `bundles` straight
actin bundles. A bundle has a start site o, a direction u uniform on the sphere, and
sites b_k = o + round(k·u) per axis (wrapped), k = 0…L−1.

*Energy and constraint.* Let B(σ) be the sites of σ within the 3^d box of one of σ's
bundle sites. A copy of σ into a site of B(σ) adds ΔH = −E_extend; a copy that takes a
site of B(σ) from σ is refused. With `protection: face` the refusal covers only F(σ) ⊂
B(σ), the bundle sites of σ and the sites of σ that share a face with one; the bonus
still covers B(σ). (No potential either.)

*Dynamics*, at the end of every MCS, for every dendritic cell and every bundle in order:

* a bundle with no site starts: up to (2h + 1)^d sites are drawn uniformly in the cube of
  half-width h = `start_half_width` around the anchor (the centre at t = 0 with `anchor:
  initial`, the current centre with `current`), and the first that belongs to the cell
  becomes o, with a new random u; if none does, it tries again the next MCS;
* a growing bundle tries b_L: if that site belongs to the cell, it becomes a bundle site
  and the failure count is reset; if it belongs to a cell of a `stop_types` type (or
  lies outside a non-periodic lattice), the bundle starts retracting; otherwise the
  failure count rises and the bundle starts retracting at `max_failures`. A bundle also
  starts retracting `max_growth_mcs` MCS after it started;
* a retracting bundle loses its last site with probability `retraction_probability`, or
  `contact.retraction_probability` for a cell of a `contact.types` type when a site of a
  `contact.with` type lies within Chebyshev distance `reach` of one of its sites (with
  `face: true`, when a site of such a type shares a face with a site of B restricted to
  this bundle: a site of the cell in the 3^d box of one of its sites, the bundle's
  membrane); when it has lost every site it starts again at once.

Observables: `bundle_sites` and `growing_bundles`.

### 17.5 Contacts

The runner of the case study and the stop signals count contacts the same way: two
cells are in contact when they share at least one face. The `ContactTracker` keeps, for
each cell of the receiving types, the number of its face bonds with cells of the
signalling types, updated at every accepted copy.

## 18. Chemotaxis towards dendritic cells: desensitization and cell turnover (Vroomans et al. 2012)

The blocks of the chemotaxis model of Vroomans, Marée, de Boer & Beltman (2012); the
readings of details the paper leaves open are listed in
`docs/plans/t-cell-chemotaxis.md`, and the case study is
`docs/case-studies/vroomans-2012/`.

### 18.1 Chemotaxis on extensions of sensitive cells

Two options of a `chemotaxis` row (§16.2) restrict CompuCell3D's rule to eq. 3 of the
paper, ΔH = −μc (c(target) − c(source)) for a copy of a T cell into a site:

* `extension_only: true`: only a copy of a cell of `type` into a site counts (the row
  no longer applies with the roles swapped, when the replaced cell is of `type`);
* `sensitive_only: true`: the row applies only to cells that are sensitive under the
  `desensitization` block (18.2), which it requires.

### 18.2 Desensitization

`desensitization: {types, mechanism, by, bonds, recovery_mcs, desensitization_mcs,
field, threshold}`. Each cell of a listed type is sensitive or insensitive; every cell
starts, and enters (18.4), sensitive. At the end of every MCS t, for every live cell:

1. an insensitive cell whose recovery time has passed becomes sensitive;
2. `mechanism: contact`: a sensitive cell that shares a bond with a cell of a `by` type
   (`bonds: face`, a pair of first-order neighbours, or `all`, any bond of the
   Hamiltonian's neighbourhood) becomes insensitive until t + `recovery_mcs`;
   `mechanism: gradient`: a sensitive cell whose centre site (§15) holds a value of
   `field` above `threshold` starts a countdown; `desensitization_mcs` later it becomes
   insensitive until `recovery_mcs` after that.

Contacts are kept by a `ContactTracker` (§17.5) over the chosen bonds. Observable:
`insensitive_cells`.

### 18.3 Slabs, grid selection and discs

`initialization.scatter.slabs: [{type, axis, from, thickness}]` places, before
everything else, one cell per slab on the sites with `from ≤ coordinate < from +
thickness` along `axis` (a lymph-node capsule). A grid group (§17.2) can leave grid
boxes empty with `except: [k…]` or fill only `only: [k…]` (box k = (gz·n + gy)·n + gx),
so that one box of a grid can hold a cell of another type. Rods of `length: 0` are discs
(2D) or balls (3D) of `radius`, and `separate: true` redraws a rod's position (up to
10 000 times) until all its sites are free.

### 18.4 Turnover

`turnover: {types, exit: {axis, high}, entry: {min, max, size, into, attempts}}`. At the
end of every MCS, in this order:

1. a leaving cell that has no site left has exited (`exited`), and a cell of its type is
   due to enter;
2. every live cell of a listed type with a site in the outermost layer of the lattice
   along `exit.axis` (the last layer with `high: true`, the first otherwise; the axis
   must be non-periodic) gets target area 0 and starts leaving;
3. each due cell enters as a cube of `size` sites at a uniformly random corner in the
   box `min ≤ p < max`: the cube may hold only medium and sites of cells of the `into`
   types that are not leaving, and each such cell must keep at least one site. Up to
   `attempts` corners are drawn; if none fits, the cell waits for the next MCS. The new
   cell has its type's target area, a random polarity with μ = μ_max under
   `persistence`, and is sensitive.

The number of cells of the listed types therefore stays constant (counting the leaving
ones). Observables: `entered`, `exited` and `leaving`.

### 18.5 Stability of the explicit solver

The explicit solver (§14.2) now requires 2·dim·D + k ≤ 1 per step, the condition for
every step to be a convex combination of non-negative values. The former bound,
2·dim·D ≤ 1, let D = 1/(2·dim) with k > 0 through, where the checkerboard mode grows by
|1 − 4·dim·D − k| = 1 + k per step without bound.

## 19. The Act model and the connectivity constraint (Niculescu et al. 2015)

The blocks of the shape-driven migration model of Niculescu, Textor & de Boer (2015,
*PLoS Comput. Biol.* **11**, e1004280); the case study is
`docs/case-studies/niculescu-2015/`.

### 19.1 Activity

`act: [{type, lambda, max}]`. Every site s carries an integer activity a(s) **[P]**. A copy
that gives s to a cell of an Act type sets a(s) = Max_Act of that type; a copy that gives
it to the medium or to a cell of another type sets a(s) = 0 **[P]**. At the end of every
MCS every positive activity falls by one **[P]**, so a site remembers for Max_Act MCS that
its cell gained it.

### 19.2 Energy

A copy from site u (cell σ_u) into site v (cell σ_v ≠ σ_u) adds **[P]**

  ΔH_Act = −(λ_Act / Max_Act) · (GM(u) − GM(v)),

  GM(x) = (Π_{y ∈ V(x)} a(y))^{1/|V(x)|},

with V(x) the site x and the sites of x's bond neighbourhood (the 8 Moore neighbours with
`neighbor_order: 2`) that belong to x's cell, and GM = 0 for the medium. The site itself
belongs to V(x): the paper's Fig. 1 multiplies 5 values for u (its 4 same-cell neighbours
and u) and 4 for v, giving the printed 1.46 (1.455 to three decimals) **[D]**; a unit test
reproduces it. One zero in V(x) makes GM(x) = 0 **[P]**. λ_Act and Max_Act are those of
σ_u's type when it is an Act type, else those of σ_v's type **[I]**: a retraction of an
Act cell by the medium (or by a cell without activity) adds +(λ/Max)·GM(v) and so resists
it. The term is not the gradient of a potential and has no share in the full H.

### 19.3 Connectivity

`connectivity: [types]` (2D with bond order ≥ 2, or 3D with any bond order). In 2D, a
copy that takes site s from a cell of a listed type is refused when the cell's sites
among the 8 neighbours of s, walked round the ring NW, N, NE, E, SE, S, SW, W, change
between "in the cell" and "not in it" more than twice **[P]** (Merks et al. 2006, as
used by the paper for its multicellular runs). The check is local: it keeps cells in
one piece without searching the whole cell. As in the Tissue Simulation Toolkit, on
which the paper's code is built, the check is not enforced when the 8 neighbours hold
no medium and no cell other than the losing cell and one more (a site between two cells
only): without that exemption, cells packed without medium can hardly exchange sites.

In 3D the same rule reads the 3 × 3 × 3 box around s **[C]**. The cell's sites among the
26 neighbours of s are joined when they share a face; the copy is refused when they
form more than one piece. In 2D the ring joins exactly the neighbours that share an
edge, so this is the same rule one dimension up. The box is read from the coordinates,
so the bond order does not matter. The exemption is the same (no medium and at most
one other cell among the 26 neighbours).

What the check guarantees, without the exemption (`connectivity_strict: true`, 2D and
3D): every path of the cell through s, between two of its neighbours, can be rerouted
through the box around s, so the loss of s never splits the cell. A cell that is one
piece of 8-connected (2D) or 26-connected (3D) sites stays so; when copies come only
from face neighbours (`proposal_neighbor_order: 1`), a cell that is one piece of
face-connected sites also stays so. With copies from farther neighbours a cell can gain
a site that touches it only at an edge or a corner, which the face-connected count
(`fragmented_cells`) sees as a second piece. The check is sufficient, not necessary: it
refuses some copies (around a hole in the box) that a search of the whole cell would
allow. With the exemption a cell can split where it meets a single other cell.

`connectivity_exact: true` (3D) removes that last limit **[C]**. Where the check of the box
objects, the cell is searched from one of its sites around s, by steps to any of the 26
neighbours and without passing through s, until all its sites around s are found; the copy
is refused only when one cannot be reached, so only when it would split a connected cell.
There is no exemption. This matters where cells touch themselves: with the local check
alone (with or without the exemption) a loop, once formed, can never open, and the 5000
T cells of the 3D rare-antigen model of Vroomans et al. (2012), which grow from small
blocks through the gaps of a network, lock into a tangle of strands within minutes. With
the exact check they round up and crawl.

`connectivity_faces: true` (3D) is the local test of Durand & Guesnet (2016, *Comput.
Phys. Commun.* **208**, 54) in the form of Belousov et al. (2024, SM Fig. S3) **[P]**. Only the
cell's face neighbours of s must lie in one face-connected piece of the cell's sites in the
box; the other sites of the cell in the box (at an edge or a corner of s) do not take part,
since s never joins them by a face. Four face neighbours that form a ring in one plane
always refuse: the ring is joined, but the loss of s would open a tunnel through the cell
(the paper's change to the original test). There is no exemption. With copies from face
neighbours a face-connected cell stays face-connected, as with `connectivity_strict`, and
fewer copies are refused: a lone edge or corner site of the cell in the box does not
matter. In the Belousov ICM the two give the same sorting (case study).

`connectivity_penalty: P` (default 0) makes the constraint soft: such a copy is not
refused but adds P to ΔH (the toolkit's `conn_diss`, 1000 in the paper's code). With
P = 0 it is refused.

### 19.4 Prescribed linear gradients

A field's `initial_slope: [s_x, s_y, s_z]` adds s_x·x + s_y·y + s_z·z to its initial value.
With no diffusion, decay or source the field stays as it starts: the paper's chemokine
C(x, y) = y/3 on a 100 × 300 lattice **[P]**.


## 20. Poissonian kinetics and proliferation (Belousov et al. 2024)

R. Belousov, S. Savino, P. Moghe, T. Hiiragi, L. Rondoni & A. Erzberger, *Phys. Rev.
Lett.* **132**, 248401 (2024) replace the Metropolis dynamics with a Poissonian process
that has a physical time and transport coefficients. Code: `crates/tissue-sim-core/src/kinetics.rs`;
case study: [belousov-2024](case-studies/belousov-2024/).

### 20.1 Action rates and transition probabilities

`kinetics: {time_step: Δt, medium_action_rate: α_M, action_rates: {τ: α_τ}, active_exponent: φ}`
**[E]**. Every site attempts a change at the Poissonian rate α(τ) of the type τ that
occupies it **[P]**. When site i, of value σ, attempts, its candidate values σ⁽ᵐ⁾ are the
distinct values ≠ σ among its proposal neighbours **[P]** (the 6 von Neumann
neighbours with `proposal_neighbor_order: 1`; that the candidates are distinct values,
not neighbour sites, is our reading **[I]**: it is what makes two-valued sites obey
detailed balance). It takes σ⁽ᵐ⁾ with probability (eqs. 17–18)

```
p(σ → σ⁽ᵐ⁾) = w_m / (1 + Σ_n w_n),      w_m = α(σ⁽ᵐ⁾)/α(σ) · exp(−ΔH_m/T + φ),
```

and keeps σ with probability 1/(1 + Σ_n w_n). ΔH_m is the full local energy change of
the copy (core terms and every extension term). A candidate that a constraint refuses
(connectivity, a frozen cell, …) is not offered **[I]**. φ is the active exponent of
eq. 20, the same for every non-trivial change; the paper reports it as an energy φ̄ in
units of k_BT with negative values promoting changes, which we read as φ = −φ̄/k_BT **[I]**.
At T = 0, exp(−ΔH/T) is +∞, 1 or 0 for ΔH < 0, = 0, > 0, and the infinite weights share
the probability equally.

Between two values, the rates satisfy k(σ→σ′)/k(σ′→σ) = exp(−ΔH/T) whatever the action
rates **[D]** (eq. 3). The test `kinetics::tests::action_rates_do_not_change_the_equilibrium`
checks that a cell in the medium has the same mean energy for homogeneous and
heterogeneous rates. (The Metropolis dynamics of §4 does not quite sample exp(−H/T): its
source is a random neighbour, so a value is proposed in proportion to its count around
the site, which differs between a move and its reverse; the same test case gives a mean
energy 0.3 % lower.)

### 20.2 Time

One MCS is the time step Δt and holds one attempt per site (`attempts_per_site_per_mcs:
1`). The target site is drawn uniformly and attempts with probability α(τ)·Δt
(thinning; α·Δt ≤ 1 is enforced). Each site therefore attempts at rate α(τ) exactly:
this is the uniformised continuous-time process, not a τ-leap, and Δt only sets how
often the steppables (growth) run **[D]**. The paper uses a τ-leap with Δt = 0.1 min,
which approximates the same process. Random numbers per attempt: the target, one `u64`
for the thinning (unless α·Δt = 1), one `u64` for the choice when there is a candidate.

### 20.3 Proliferation

`proliferation: {types, volume_rate, division_volume | division_volumes,
targets_from_volume, continue_cycles, division_method}` (needs `volume_constraint`) **[E]**. Every MCS, the
real target volume V̄ of each live cell of the listed types grows by `volume_rate`
**[P]**; a cell whose volume V has reached its division volume Ṽ is cut by a plane
(`long_axis`: through the centroid, normal to the major axis of the gyration tensor
**[P]**). Each cell draws Ṽ when it is born, or at t = 0: the fixed `division_volume`, or
one of `division_volumes` uniformly at random (an empirical distribution) **[P]**. Both
halves keep the mother's type and take half her target volume **[I]**. With
`targets_from_volume: true` every cell starts with V̄ = V, so that an aggregate grown in
an earlier run keeps its cells' sizes **[E]**; with `continue_cycles: true` each cell draws
its Ṽ at t = 0 among the `division_volumes` above its V (the largest if none is), so that
cells already larger than a fresh draw do not all divide at once **[E]**. The step runs after the attempts of each
MCS; it is checkpointed with the per-cell Ṽ.

### 20.4 Observables

`kinetics::sorting_score(lattice, cells, inner, outer)` is the paper's score
s = (N_out N_in)⁻¹ Σ_i Σ_j sign(r_out,j − r_in,i), with r the distance of a cell's
centroid from the mean of the centroids **[P, I]** (the paper says "their common
geometric center"). `kinetics::cell_shapes` gives every cell's centroid and the
eigenvalues λ₁ ≥ λ₂ ≥ λ₃ of its gyration tensor; the aspect ratio of Fig. 3(d) is read as
√(λ₃/λ₁) **[I]**.

## 21. The vascular plexus: coupled fields, contact rules and the hexagonal lattice (Kleinstreuer et al. 2013)

N. Kleinstreuer, D. Dix, M. Rountree, N. Baker, N. Sipes, D. Reif, R. Spencer &
T. Knudsen, "A Computational Model Predicting Disruption of Blood Vessel Development",
*PLoS Comput. Biol.* **9**(4), e1002996 (2013) grow a capillary plexus from endothelial
tip and stalk cells, inflammatory cells and mural cells under seven diffusing signals,
and then perturb it with a thalidomide analog. Code: `crates/tissue-sim-core/src/lattice.rs`,
`neighborhood.rs`, `model/fields.rs`, `model/steppables.rs`; case study:
[kleinstreuer-2013](case-studies/kleinstreuer-2013/).

### 21.1 Coupled fields

A field may be driven by the others (`fields: [{coupling: [{field: g, coefficient: κ}]}]`)
**[E]**, which is CompuCell3D's `CouplingTerm`:

```
∂c/∂t = D ∇²c − γ c + Σ_g κ_g · c · c_g + (sources).
```

The term is **bilinear** in the two fields (`FlexibleDiffusionSolverFE.cpp`), not linear
in the other one **[I]** — the article's eq. 8 reads as the linear form, and the two
spellings differ by orders of magnitude once a field is above 1. A positive κ is local
exponential growth at the rate κ·c_g, so a coupled field is stable only while that rate
stays under the decay. The plexus model's two terms for VEGF165 (κ = +0.02 with the
proteases, −0.02 with sVEGFR1) sit just inside that bound with the sources applied once
per MCS (§21.2): together they are a mild net sink, halving the mean VEGF165 and leaving
the plexus as it is. With the sources applied on every solver step the same two terms
diverge past 10⁴⁸ within 1500 MCS, which is the sharpest check there is on that reading.
Numerically the coupling is explicit, applied with the sources.

### 21.2 Secretion once per Monte Carlo step

`fields: [{secretion_once_per_mcs: true}]` **[E]** applies a field's sources — secretion,
secretion on contact and uptake — on the first solver step of an MCS only, instead of on
every one. This is how CompuCell3D composes the two plugins the model uses **[I]**: its
`Secretion` plugin is a fixed stepper that `Potts3D` calls once per MCS, while
`PDESolverCaller` with `ExtraTimesPerMC 3` makes the diffusion solver run four times per
MCS. Reading the XML the other way — a secretion on every solver step — puts every field
about four times too high: with it the seven fields of the plexus model peak 1.6 to 4.0
times above the ends of the article's Fig. 2 colour bars, and the published coupling
terms of §21.1 diverge. Once per MCS, every one of the seven peaks within 13 % of those
colour bars and the coupling is stable (the case study tabulates both).

### 21.3 Secretion on contact, and sites a field stays out of

`fields: [{secretion_on_contact: [{type: τ, with: [...], rate: r}]}]` **[E]** adds `r` at
each site of a cell of type τ that has a face neighbour held by one of the listed types,
which is the article's contact-amplified signalling (mural–inflammatory CCL2,
tip-cell proteases where a macrophage touches). `no_diffuse_to: [...]` **[E]** is
`DoNotDiffuseTo`: no flux enters or leaves a site held by one of those types, so the
value there is frozen — but it still decays, as in CompuCell3D **[I]**. `no_decay_in:
[...]` **[E]** (`DoNotDecayIn`) suspends the decay instead.

### 21.4 Shared surface in bonds, own surface in surface units

`cell_behaviour` rules may be conditioned on how much of a cell's border it shares with
given types (`contacts: [{with: [...], above: a, below: b}]`), or on the border it shares
with none of them (`free: true`) **[E]**. The threshold counts **face bonds**, which is
what CompuCell3D's `commonSurfaceArea` holds: `NeighborTracker` increments a plain
integer per bond, where `SurfaceTracker` multiplies a cell's own surface by the
lattice's surface factor **[I]** (§21.5). The two readings of the same number differ by
1.61 on a hexagonal lattice, and the difference decides the model: the article stops a
stalk cell growing, and lets it apoptose, once this shared border passes 26 and 45. Read
as bonds, a 30-site cell (≈ 38 bonds) goes quiescent at about two thirds enclosure, which
is the brake that holds the plexus at the published density; read as surface units the
same cell would have to be enclosed outright, and the plexus thickens past every
published figure. A `free` threshold mixes the two — `surface_factor · bonds − shared` —
because that is what the published steppable's `cell.surface - totalArea` computes **[I]**.

Rules also take field conditions (`conditions: [{field: f, plus: [g, ...], above: a,
below: b}]`, a sum of fields at the cell's own site) and run on a stride
(`cell_behaviour: {interval_mcs: n}`, CompuCell3D's steppable frequency) **[E]**. A
surface target may follow the volume target as the model's steppables make it do
(`surface_constraint: {from_volume: {τ: k}}`: S̄ = k·√V̄ after every change to V̄) **[E]**.

### 21.5 The two-dimensional hexagonal lattice

`simulation: {lattice: hexagonal}` **[E]** is CompuCell3D's
`<LatticeType>Hexagonal</LatticeType>` in 2D: site (x, y) sits at

```
(x + ½·[y even],  y·√3/2),
```

so the rows are √3/2 apart and the even ones half a site to the right, and every site has
six nearest neighbours at distance 1 **[P]**. The neighbour shells are 6, 12, 18 and 30
sites at distances 1, √3, 2 and √7; which x reaches the two neighbours in an adjacent row
depends on the parity of y, so the offsets are held per parity and ordered so that the
same index is the same direction in both rows (`neighborhood::hex_offsets`). The lattice
must be two-dimensional, and its height even when y is periodic, or the two parities do
not meet.

Lengths, surfaces and volumes carry CompuCell3D's multiplicative factors **[P]**
(`BoundaryStrategy::generateLatticeMultiplicativeFactors`): a site still has volume 1,
and one bond is worth

```
surface_factor = √(2/(3√3)) = 0.6204
```

of surface, so that a compact cell of V sites has ≈ 4.30·√V of surface on the hexagonal
lattice as on the square one. The factor is folded into the model when it is built, not
into the energy: a surface target and the `from_volume` coefficient are divided by it and
a surface λ multiplied by its square, so that a project written for one lattice transfers
to the other unchanged. A `contacts` threshold is not converted, because it is in bonds
already (§21.4). Measurements fold it in too —
the pair-correlation estimator uses the hexagonal half-neighbourhood and its own
π√3/12 weight — and a snapshot records which lattice it came from, so the CLI draws the
rows offset and √3/2 apart.

What the lattice buys, besides the isotropy, is that the published thresholds mean what
they were written to mean. A compact cell of V sites has ≈ 6.93·√V face bonds on the
hexagonal lattice but only ≈ 4·√V on the square one, so a shared-surface threshold of 26
bonds (§21.4) is two thirds of a 30-site cell's border on the first and more than its
whole border on the second: the model's brake on growth never engages there. The plexus
of the case study is accordingly denser on a square lattice, 63.5 % of the explant
against 55.1 % on the hexagonal one and the article's 57.5 %.

### 21.6 Seeding a box uniformly

`initialization: {uniform: {region, width, gap, types, shuffle}}` **[E]** is CompuCell3D's
`UniformInitializer`: square cells of side `width` on a grid of pitch `width + gap`
inside `region`, taking the listed types in turn, so a repeated type is a fraction of the
seeding (the plexus model seeds 625 cells on a 200 × 200 box, 62.5 % of them stalk
cells). `shuffle: true` permutes that cycle over the cells from the project's seed,
which keeps the count of each type exactly and scatters them **[E]**: the article's
Fig. 1 at 0 MCS shows the types scattered, where a plain cycle over 25 cells a row lays
them in diagonal stripes that are still visible in the plexus at 1000 MCS **[I]**.
