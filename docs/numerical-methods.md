# Numerical methods

## Data layout

* **Lattice.** `Vec<CellId>`, row-major, with `CellId` a `u32` newtype; 0 is the medium.
* **Cell metadata.** Dense arrays indexed by id: `types: Vec<CellType>`,
  `areas: Vec<u32>`, `target_areas: Vec<u32>`. There are no hash maps.
* **Neighbours.** `Neighbors` holds the bond list of the configured order and, when
  the proposal order is lower, a map from direction to bond slot. Two lookups give the
  same list for every site (a test compares them for every order and boundary
  combination), so the choice never changes a trajectory:
  * the *table*: `Arc<[u32]>` with k entries per site (8 for Moore, 4 for von
    Neumann), precomputed for the boundary conditions. `u32::MAX` marks a missing
    neighbour on non-periodic edges;
  * the *offsets*: interior sites add k fixed linear offsets to their index; only the
    sites within reach of a face keep a precomputed list.

  `neighbor_lookup: auto` (the default) uses the table in 2D when it fits a budget
  (256 MB natively, 64 MB in WebAssembly) and the offsets in 3D, where they are both
  faster and 4–12× smaller ([performance](performance.md#neighbour-lookup)). The
  lookup is shared between a simulation and its annealed copies.

## Monte Carlo attempt

```
target    ← uniform_below(W·H)
if p > 0 and uniform_unit() < p: new ← medium     (p = medium_nucleation_probability, t ≥ 0)
else: direction ← uniform_below(k_p)     (k_p proposal neighbours; 8 for Moore)
      new ← σ(neighbour[target][map(direction)]); null move if that source is missing
if new = σ(target): null move
ΔH ← ΔH_adh (8 lookups) + ΔH_area (2 cells)
accept with the rule of mathematical-model.md §4; if accepted, write σ and update 2 areas
```

The hot loop does not allocate. Full Hamiltonian recomputation is used only for
measurements and tests.

With an extension (the `model` module), the attempt does three more things:
* It checks the constraints after the null-move tests. A refused copy draws no
  acceptance number.
* It adds the extra terms' ΔH to the core ΔH: first their sum in list order, starting
  from −0.0 (the IEEE additive identity, so one term adds exactly its own value), then
  that sum to the core ΔH.
* On acceptance, it updates the watchers before the lattice write.

None of this consumes random numbers.

## Random numbers: the reproducibility contract

* **Generator.** ChaCha8 (`rand_chacha` 0.10), seeded with
  `SeedableRng::seed_from_u64(seed)`. The output is defined by the algorithm and the
  seed, independent of platform.
* **Integers.** `uniform_below(n)` uses Lemire's nearly-divisionless method on 32-bit
  draws. It is exact and unbiased, and it consumes one `u32`, or more on rejection.
  `usize` never enters sampling, so 32-bit WebAssembly and 64-bit native consume the
  stream identically.
* **Reals.** `uniform_unit()` uses 53 random bits: `(next_u64 >> 11) · 2⁻⁵³`.
* **Acceptance.** One uniform is drawn **only if 0 < P < 1**. Certain outcomes consume no
  randomness. This is documented and tested.
* **exp.** Computed with the pure-Rust `libm` crate, so native and WebAssembly builds
  evaluate the same function bit-for-bit.
* **Stream order.** The tiling jitter (one draw per interior cut), then the equilibration
  attempts, then the Fisher–Yates shuffle that assigns types (none with
  `typing: by_position`), then the sorting attempts. A positive
  `medium_nucleation_probability` adds one `uniform_unit()` per attempt before the
  direction. Options left unset change nothing in the stream, so existing projects keep
  their trajectories bit for bit.
* **Annealing copies.** Each copy uses a separate generator seeded with
  `splitmix64(seed ⊕ splitmix64(attempts ⊕ c))`, so measuring never perturbs the
  primary stream.

At T = 0 the paper's ½ rule needs ΔH = 0 to be detected exactly. Values with
|ΔH| ≤ 10⁻⁹ are treated as zero, so non-integer J values that cancel only up to rounding
still receive P = ½. With the published integer parameters every ΔH is an exact integer.

## Time

`attempts` (u64) counts every attempt since t = 0. The time in MCS is
`attempts / (16·W·H)`. `run_until_mcs(t)` runs exactly to the attempt count t·16·W·H,
so MCS boundaries stay exact even after arbitrary `run_attempts` batches. The tests
check that batching does not change the trajectory, both natively and in WASM.
Wall-clock time and render frames never enter the dynamics.

## Annealed measurements

`Simulation::annealed(m)` clones the state, sets T = 0 (and turns medium nucleation
off), gives the clone its own generator, runs m MCS, and copies back the primary's attempt counters, so the copy
reports the same time. The CLI and the web app measure every sample on such a copy;
the raw state is measured too. Tests check that the primary's state hash and generator
are unchanged and that continuing the primary gives the same trajectory as a twin that
was never annealed.

## Boundary-length estimator

The paper does not state how boundary lengths were measured. TissueSim uses the discrete
Cauchy–Crofton estimator on the 8-neighbour pair graph. It is independent of the
interaction neighbourhood, and every pair is counted once:

```
L = (π/8) · #{axial pairs in different cells} + (π/(8√2)) · #{diagonal pairs in different cells}
```

A straight boundary at angle θ is crossed per unit length by |cos θ| + |sin θ| axial pairs
and by |cos θ − sin θ| + |cos θ + sin θ| diagonal pairs. With these weights the
estimator:

* is unbiased on average over orientations,
* responds identically at 0° and 45°, the directions favoured by the lattice
  (0.948 per unit length), and
* has an error of at most ±5.2% at any angle.

All three properties are unit-tested, and a digitised disc of radius 40 comes out within
3% of 2πr.

Two alternatives were rejected:

* A pixel-edge count measures L1 length: a rounding aggregate appeared to *grow* its
  perimeter.
* Weights exact at 0° and 45° (√2−1 and 1−√2/2) overestimate by up to 8% at 22.5°.

On reference snapshots all three estimators give fractions within 0.005 of each other.

Pairs are binned by the unordered type pair (d–d, l–l, d–l, d–M, l–M). Fractions divide
by the sum of the five categories, and the tests check that they sum to 1.

On a 3D lattice the `boundary_*` columns are interface areas, estimated in the same way
on the 26-neighbour pair graph:

```
S = w_f · #face pairs + w_e · #edge pairs + w_c · #corner pairs     (pairs in different cells)
w_f = 0.145242…,  w_e = 0.121823…,  w_c = 0.0765812…
```

A plane with unit normal n is crossed, per unit area, by Σ |n·e| pairs of a class, the
sum running over half of the class's offsets e. Averaged over orientations, |n·e| is
|e|/2. The three weights solve three conditions: the estimate is unbiased on average, and
its response is the same for planes normal to an axis, a face diagonal and a body
diagonal (0.939 per unit area, against 0.948 in 2D). The response stays within −6.1% /
+2.7% of the true area at every orientation, and a digitised ball of radius 14 comes out
within 3% of 4πr². All three properties are unit-tested. Contacts and fragmentation use
face pairs.

## Reaction–diffusion in 3D

The 3D grid stores a distal row as one contiguous slab (`(d · n_t + t) · n_l + l`), so
the integrated rows of the active zone are a contiguous range as in 2D. The 3D step uses
the seven-point Laplacian; its stability limit is dt·D/dx² ≤ 1/6. Sampling is trilinear.
The 2D step and the bilinear sampling are separate code paths, so 2D fields are
bit-identical to earlier versions.

## Logarithmic fits

The fit is ordinary least squares of y on log₁₀ t, using the annealed samples with
t_min ≤ t ≤ t_max and t > 0. R² is 1 − SS_res/SS_tot. The samples come from the
protocol grid: t = round(10^(k/20)) for 20 points per decade, plus snapshot times. That
gives 59 points in [5, 4000].

## Validation that the implementation is correct

| Test | Where |
|---|---|
| Local ΔH equals the difference of full H on random states (4 neighbourhood/boundary variants, non-integer J) | `simulation::tests::local_delta_matches_full_recomputation_on_random_states` |
| The sum of accepted ΔH equals the change in full H over 20 000 attempts | `simulation::tests::energy_tracks_accepted_moves_exactly` |
| Hand-computed adhesion and area energies | `hamiltonian::tests` |
| Metropolis frequency equals exp(−ΔH/T) within 5σ, and the T = 0 neutral rate is ½ | `monte_carlo::tests` |
| Stored areas match a recount, no invalid ids, finite energies, over long runs | `tests/invariants.rs` |
| Annealing leaves the primary untouched | `simulation::tests`, `tests/invariants.rs` |
| Bit-identical native vs WASM trajectory | `tests/determinism.rs` and `tissue-sim-wasm/tests/node.rs` |
