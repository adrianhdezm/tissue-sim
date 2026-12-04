# CompuCell (Izaguirre et al. 2004) and TissueSim

J. A. Izaguirre et al., *COMPUCELL, a multi-model framework for simulation of
morphogenesis*, Bioinformatics **20**, 1129 (2004), describes a framework that couples
three kinds of model:

1. **Cell dynamics**: a Cellular Potts Model (CPM) with contact energies (eq. 1), an area
   constraint (eq. 2), chemotaxis/haptotaxis E = μ(σ)·C(x) (eq. 3) and Metropolis
   acceptance at temperature T (eq. 4).
2. **Chemical fields**: a Schnakenberg reaction–diffusion (RD) system (eq. 5) on a grid
   coarser than the CPM lattice, integrated by forward Euler with no-flux boundaries, and
   a secreted extracellular matrix molecule (SAM) to which condensing cells adhere.
3. **Cell state**: growth and division (Algorithm 3: breadth-first split), and a
   differentiation automaton (Algorithm 4: a cell type changes when the local activator
   exceeds a threshold).

A driver (Algorithm 1) interleaves them: a number of RD steps per Monte Carlo step
(MCS), then the biology. The application is the skeletal pattern of the avian limb: a
domain that grows distally, with an *active zone* below an *apical zone* where the RD
pattern forms, and a *frozen zone* behind it where it stays; γ, which sets the pattern's
wavelength, increases from the proximal to the distal third, giving 1, 2 and 3 skeletal
elements (humerus; radius and ulna; digits).

## What was already the same

TissueSim's engine *is* the CPM of item 1, as in Graner & Glazier (1992): contact
energies with a matrix J(τ, τ′), the area constraint λ(a − A)², Metropolis acceptance at
T > 0 and copy attempts between neighbours. The paper's eqs. (1), (2) and (4) needed no
change; the limb's parameters (T = 7, λ = 3, A = 16, J values of Table 2) go into the
existing project fields. The two cell types of the limb map onto TissueSim's: **dark** =
condensing (precartilage, low J between themselves), **light** = non-condensing
mesenchyme.

## What was added

Everything else, as one optional block, `simulation.morphogenesis`, in which every
sub-model is optional too:

| CompuCell | TissueSim option | Notes |
|---|---|---|
| Haptotaxis, eq. (3) | `haptotaxis: {dark, light}` (μ per type) | A potential −Σ μ(τ)·SAM over the sites; ΔH of a copy is −(μ_new − μ_old)·SAM(site) |
| SAM secretion | `sam: {secretion, decay}` | Per site per MCS, by type |
| Schnakenberg RD, eq. (5) | `reaction_diffusion: {a, b, diffusion_*, gamma, dx, dt, steps_per_mcs, grid_scale, …}` | γ given by bands along the limb axis |
| Active / apical / frozen zones | `reaction_diffusion.active_zone: {length, apical_length}` | Rows outside the active zone are not integrated |
| Domain growth | `domain: {initial_length, growth_per_mcs, start_mcs}` | Copies beyond the tip are refused |
| Growth and division, Algorithm 3 | `growth: {doubling_mcs, target_density}` | BFS split at twice the target area |
| Differentiation, Algorithm 4 | `differentiation: {from, to, threshold}` | Mean activator over the cell |
| Initial band of cells | `initialization.region` | The aggregate tiles a rectangle instead of the centred square |

The per-MCS order and every choice the paper leaves open are in
[`mathematical-model.md` §9](mathematical-model.md#9-morphogenesis-izaguirre-et-al-2004).

### How the coupling is added without changing existing runs

* The Monte Carlo attempt is generic over a `Coupling` (an extra admissibility test and
  an extra ΔH term) with a compile-time flag. Plain projects use `Uncoupled`, whose
  flag is false: the compiler removes the extra code, so plain runs execute the same
  arithmetic and draw the same random numbers as before. This is checked by the
  determinism fixture (its hashes are unchanged), by byte-identical CLI outputs of the
  existing projects against the previous build, and in the browser by the case-study
  replay of Graner & Glazier (1992).
* The biology step runs only at whole MCS of the run, never during the equilibration of
  the initial aggregate or the T = 0 annealing of measured copies, so measurements are
  defined as before.
* Every random number of the biology comes from the simulation's single stream, so a
  morphogenesis run is bitwise reproducible across platforms and independent of how the
  run is split into calls, like any other run (second determinism fixture).

## Differences in the general approach

| | CompuCell (2004) | TissueSim |
|---|---|---|
| Purpose | A general framework of interchangeable models | A focused simulator with paper case studies: one Rust core, YAML projects, CLI and browser |
| Model choice | Models composed at run time | A fixed set of optional sub-models, validated together |
| Reproducibility | Not discussed | Bitwise determinism across native and WebAssembly builds; every value tagged with its provenance |
| Fields | Any set of chemicals | Activator, inhibitor and SAM |
| Cell types | Any number | Medium plus two (dark, light); the types of the limb map onto them |
| Dimension | 2D (3D later in CompuCell3D) | 2D |

## Limits of the current support

* Two biological cell types. A third (e.g. separate "precartilage" and "cartilage")
  would need a new `CellType` variant and a 4 × 4 adhesion matrix.
* RD only of Schnakenberg type; one secreted substance (SAM) with linear decay; no
  diffusing chemoattractant (chemotaxis to a diffusing field would reuse the same
  coupling term with another field).
* Fields are not part of the web app's replay recordings: a replayed run shows cell
  types only.
* The limb case study does not reproduce the article's proximal element; see
  [the case study](case-studies/izaguirre-2004/reproduction.md).
