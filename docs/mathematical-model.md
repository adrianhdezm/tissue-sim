# Mathematical model

TissueSim implements the two-dimensional extended large-Q Potts model, also called the
Cellular Potts Model, of Graner & Glazier, *Phys. Rev. Lett.* **69**, 2013 (1992).
Every parameter below is set in the project file (see the [README](../README.md#projects)).
The default physics are the published values. Sections 5 and 6 describe the protocol of
the [`graner-glazier-1992`](../projects/graner-glazier-1992.yaml) example project.

Each statement below carries one of four provenance tags:

* **[P]**: stated explicitly in the paper.
* **[D]**: derived mathematically from the published model.
* **[A]**: an implementation assumption, made where the paper is silent.
* **[E]**: an optional extension beyond the original model.

## 1. State

* Square lattice of W × H sites, stored row-major. Site *i* carries a spin σ(i) ∈ {0, 1, …, N} **[P]**.
* A *cell* is the set of sites that share a spin. Cells need not be simply connected **[P]**.
* Each spin has a type τ(σ) ∈ {M, d, l}: medium, dark (high cohesivity), light (low
  cohesivity) **[P]**. Spin 0 is the medium, a single unconstrained "cell" **[A]**. In
  the paper the medium is one cell with its own type **[P]**.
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

All of these are **[E]** and none is part of the published model:

* The von Neumann neighbourhood and non-periodic boundaries, available as options.
* Extra observables: ⟨n⟩ and μ₂ of interior cells, counts of fragmented cells, and mean
  area by cell type.
