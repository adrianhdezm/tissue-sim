# Plan: T-cell chemotaxis towards dendritic cells (Vroomans et al. 2012)

Status: **implemented**; the results are in the
[case study](../case-studies/vroomans-2012/).

Reference: R. M. A. Vroomans, A. F. M. Marée, R. J. de Boer & J. B. Beltman,
*Chemotactic migration of T cells towards dendritic cells promotes the detection of rare
antigens*, PLoS Comput. Biol. **8**, e1002763 (2012), doi:10.1371/journal.pcbi.1002763.
The authors' C code was not published; every rule below is read from the Methods and
Results of the paper.

Provenance tags: **[P]** stated in the paper, **[I]** our reading of a statement that
leaves a detail open, **[C]** chosen here, **[S]** a published value rescaled.

## 1. The model in the paper

The model extends the T-cell–DC model of Beltman et al. (2007; plan
[t-cell-dc-interactions.md](t-cell-dc-interactions.md)) with a chemokine:

* **Lattice** [P]: a 500 × 500 µm² field (2D) or a 100 µm cube (3D), 1 site = 1 µm,
  1 MCS = 1 s; Hamiltonian over the 8 (26) neighbours. A capsule spans the top; T cells
  that touch the bottom get target area 0 and leave, and a new T cell enters at once at
  a random position of an entry region (a 9 µm² block), so the number of T cells is
  constant (≈ 6700 in 2D, 5000 in 3D).
* **Cells** [P]: T cells (30 µm² / 150 µm³), DCs (100 µm² / 1400 µm³) at predefined,
  roughly even positions, a reticular network (900 discs of radius 4 µm in 2D, 18% of
  the space; 3000 rods of radius 1 and length 20 µm in 3D, 17%). Table 1 energies;
  T = 5, λ = 10.
* **T-cell motility** [P] (eq. 2): ΔH −= μp cos α, the target direction updated every Δt
  (8 s in 2D, 50 s in 3D) to the cell's displacement; μp = 16 (2D), 30 (3D).
* **Dendrites** [P]: as in Beltman et al. (2007), with E_extend = 10 000, R_obst = 10
  (20), R_max = 30 (100), P_retr = 0.3; bundles start in a 5 × 5 µm block around the
  initial position.
* **Chemokine** [P]: dc/dt = p − d·c + D∇²c, p in DC sites only, decay everywhere,
  diffusion irrespective of occupancy; p = 5, d = 0.01, D = 10 (2D); p = 5, d = 0.2,
  D = 5 (3D).
* **Chemotaxis** [P] (eq. 3): ΔH −= μc (c_target − c_source) for an extension of a
  sensitive T cell; μc = 0–2.5 (2D), 0–50 (3D).
* **Desensitization** [P]: none; DC contact (insensitive from a contact for t_rec =
  5, 15 or 30 min); or gradient contact (t_des after first sensing c > c_thresh, then
  t_rec).

## 2. Readings of open details

| Detail | Reading |
|---|---|
| "wrapped square" with a capsule at the top and an exit at the bottom | wrapped along x only [I] |
| number and positions of the DCs | 9 on a 3 × 3 grid (Fig. 1A shows 9); the centre one is the single producing DC of the rare-antigen runs [I] |
| capsule thickness | 3 µm [C] |
| discs overlapping | not overlapping (Fig. 1A) [I] |
| number of dendrites | 4 (3–5 arms in Fig. 1A) [C] |
| μp's dependence on the turning angle | none: μ = μp [I] |
| persistence on retractions | yes, as in the Beltman et al. (2007) case study [I] |
| extension of a T cell into a DC site | counts like any extension [I] |
| a contact | at least one face pair, as in the earlier case studies [I] |
| entry region | below the capsule, the top 92% of the height (Fig. 1A) [I]; a new cell may take medium and T-cell sites, never all of a cell's sites [I] |
| explicit diffusion | 50 forward-Euler steps per MCS (D = 0.2 per step) [S] |
| chemokine scale | the published p gives gradients far too shallow for the published μc; p is multiplied by 50, which rescales μc (see the case study) [C] |
| persistence strength | μp = 18 instead of 16, for the published speed and motility coefficient [C] |
| tracked T cells with a single producing DC | the first 1000 that enter after 00:00, followed for 6 h (2D, Fig. S3) [C]; in 3D (Fig. 5C), the first 5000 that enter from 600 MCS after 00:00 |

## 3. New engine parts

All are switched on by project blocks and absent otherwise; existing projects run as
before.

1. `chemotaxis[].extension_only` and `chemotaxis[].sensitive_only`.
2. `desensitization` (contact or gradient mechanism) with its own `ContactTracker`.
3. `turnover` (exit side, entry region).
4. `initialization.scatter.slabs`, grid `only`/`except`, discs (`length: 0`) and
   `separate` rods.
5. The explicit solver's stability check is corrected (2·dim·D + k ≤ 1) and its sources
   are computed once per MCS.

See [§18 of the model](../mathematical-model.md#18-chemotaxis-towards-dendritic-cells-desensitization-and-cell-turnover-vroomans-et-al-2012).
