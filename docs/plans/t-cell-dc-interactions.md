# Plan: T-cell motility, stop signals and dendritic cells (Beltman et al. 2007)

Status: **implemented**; the results are in the
[case study](../case-studies/beltman-2007/).

Reference: J. B. Beltman, A. F. M. Marée & R. J. de Boer, *Spatial modelling of brief
and long interactions between T cells and dendritic cells*, Immunology and Cell Biology
**85**, 306–314 (2007), doi:10.1038/sj.icb.7100054. The authors' C code was not
published; every rule below is read from the Methods and Results of the paper.

Provenance tags: **[P]** stated in the paper, **[I]** our reading of a statement that
leaves a detail open, **[C]** chosen here.

## 1. The model in the paper

A 3D Cellular Potts model of the T-cell area of a lymph node:

* **Lattice** [P]: a wrapped cube (3D torus) of 100 sites a side, 1 site = 1 µm³,
  1 MCS = 1 s. The Hamiltonian sums over the 26 neighbours of the 3×3×3 neighbourhood,
  and a copy goes into "a random neighbour" (26 neighbours [I]). One MCS considers every
  site once (one attempt per site).
* **Cells** [P]: 30 specific T cells (sT), 3500 non-specific T cells (nsT), 8
  antigen-bearing DCs (agDC) and 142 DCs without relevant antigen (DC). Target volumes
  150 (T cells) and 1400 (DCs), λ = 500, T = 500. Each cell starts as a 3×3×3 block at
  a random position, except the agDCs, which are evenly distributed, and grows to its
  target volume.
* **Reticular network (RN)** [P]: 3000 static rods of radius 1 µm and height 20 µm,
  about 17% of the space. Their orientation and placement are not given: random
  orientation and position [I], with overlaps allowed. The free fraction of a random
  rod arrangement is exp(−3000·π·20/10⁶) = 0.83, which matches the paper's 17%. The
  extracellular matrix (ECM) is the medium.
* **Adhesion** [P] (Table 1): J_T,T = 1000, J_DC,T = 998, J_DC,DC = 1000, J_RN,T = 100,
  J_RN,DC = 500, J_RN,RN = 0, J_ECM,DC = 500, J_ECM,RN = J_ECM,ECM = 0. The specific
  pair is set through γ_sT,agDC = J_sT,agDC − 1000. Table 1 lists J_ECM,T = 100, but it
  also lists γ_T,ECM = 0, and the text says there is no differential adhesion besides
  T–DC and T–RN. γ_T,ECM = J_ECM,T − J_T,T/2 = 0 needs **J_ECM,T = 500**, which we use
  [I]. With 100, T cells would like the ECM exactly as much as the RN, against the
  stated "strong preference to adhere to the RN".
* **T-cell persistence** [P] (eq. 2): a copy that extends a T cell into a site adds
  ΔH = −μ cos α, with α the angle between the cell's polarity and the vector from its
  centre of mass to the site. Every Δt = 20 s the polarity becomes the cell's
  displacement over the previous period, and μ = μ_max·exp(−ρ(1 − cos β)), with β the
  angle between that displacement and the previous polarity. μ_max = 6000, ρ = 3. The
  polarity is initially random.
* **Stop signals** [P]: a specific T cell in contact with an agDC has μ = 0. When the
  contact breaks, μ is "turned on" at a value set by its recent displacement (the
  formula above, applied to the displacement since the last update [I]).
* **Contacts** [P]: two cells with at least one face (non-diagonal) neighbour pair.
  Contacts and turning angles are registered every 20 s, positions every 10 s.
* **DC dendrites** [P]: each DC has N_bundles = 40 straight actin bundles. A bundle
  starts at a site of the DC in a random direction. Each MCS it extends one site along
  its direction if that site belongs to the DC. It starts retracting when extension has
  failed 20 MCS in a row, when it bumps into the RN, or 150 MCS after it started.
  It retracts one site per MCS with probability p_retr (p_retr,sp if its dendrite
  contacts a specific T cell, for agDCs). When it has retracted completely, a new
  bundle starts. A copy of the DC into a site next to one of its bundles gains
  −E_extend (E_extend = 20 000), and sites of the DC next to a bundle cannot be taken
  over (dendrites do not break). New bundles start within a 5×5×5 cube around the DC's
  initial centre (fixed DCs) or its current centre.
* **Protocol** [P]: measurements start after 5000 s (time 00:00). Default
  p_retr = p_retr,sp = 0.1.

## 2. Readings of open details [I]/[C]

| Detail | Reading |
|---|---|
| "next to a bundle" | for E_extend, the 26-neighbourhood (3×3×3 box) of a bundle site, the Hamiltonian's neighbourhood |
| "membrane elements adjacent to actin bundles are required to remain intact" | a bundle site and its 6 face neighbours (`protection: face`), "adjacent" as for contacts. Protecting the whole 3×3×3 box freezes a DC around specific T cells while its dendrites retract slowly: in 10-h runs with slow retraction (γ = −500) 42% of contacts last the whole window, against 6% in the paper and 6% with face protection |
| direction of a bundle, its sites | uniform on the sphere; site k is the start site plus k·direction, rounded per axis, wrapped |
| a site the bundle grows into that belongs to another cell or the ECM | counts as a failed extension (the bonus pushes the DC there) |
| "bumps into the RN" | the next site belongs to a frozen (RN) cell |
| 150 time steps | counted from the start of the bundle, whether or not it grew |
| a dendrite contacting a specific T cell | a site of a listed type within Chebyshev distance 2 of a bundle site, i.e. touching the 3×3 tube the bundle keeps |
| the start of a new bundle | a uniformly drawn site of the 5³ cube that belongs to the DC, up to 125 draws per MCS; the bundle waits a step if none |
| μ during a stop | polarity updates continue every Δt; μ is 0 while in contact |
| when a contact stops or releases a cell | at the 20-s updates only, when the paper registers contacts (`stop.at_updates`). Checked every MCS, contacts held by a few face pairs flicker on and off and the T cell restarts in between |
| a stopped cell and its neighbours' retraction | a copy giving a site to a stopped cell carries no retraction term of the cell losing it (`stop.passive`). Otherwise migrating T cells' rears pull stopped T cells along with the crowd at ~3 µm/min and long contacts peel off (−600: 59% of first-hour contacts ≥ 6 min instead of 89%); in the paper's extension-only Eq. 2 no such pull exists. With both readings −600 gives 86% |
| extensions and retractions | the persistence term applies to both cells of a copy: −μ cos α for a T cell gaining the site and +μ cos α for a T cell losing it (`retraction: true`). Eq. 2 can be read as extensions only, but then the cells move at 3.5 µm/min (paper: 10.1); with retractions they move at 9–10 µm/min with the paper's turning angles (calibration in the case study) |
| ΔH counting | each bond once, as everywhere in TissueSim (the paper's double sum over ordered pairs would double J; its C code is not public) |
| rods overlapping | each rod is a frozen cell; a site claimed by an earlier rod stays with it |
| order of placement | grid-placed agDCs first, then rods avoiding them, then the random blocks avoiding both |

## 3. New engine parts

All are switched on by project blocks and absent otherwise, so existing projects run
exactly as before (golden digests unchanged).

1. **`frozen: [types]`** (CompuCell3D's `Freeze`): a `Constraint` refusing any copy into
   or out of a frozen cell. The constraint hook gains the two cells of the copy.
2. **`initialization.scatter`**: a generated initial lattice: `rods` (count, radius,
   length, type) and `cells` (type, count, cube size, `random` or `grid` placement).
   Built from the seed, with no equilibration; like a PIF layout, the types are given.
3. **`persistence`**: types, `max_propensity` (μ_max), `decay` (ρ), `interval_mcs`
   (Δt), `retraction` (whether the cell losing a site also counts), and an optional
   `stop: {types, by, at_updates, passive}`. A `Term::Persistence` and a
   `Step::Persistence`; a `ContactTracker` watcher counts, for each cell of a receiving
   type, its face bonds with cells of the signalling types.
4. **`dendrites`**: types, `bundles`, `extension_energy`, `max_growth_mcs`,
   `max_failures`, `retraction_probability`, `stop_types`, `anchor` (initial or
   current centre) and `start_half_width`, optional `contact: {types,
   retraction_probability, reach}`. A `Term::Dendrites` (the bonus), a
   `Constraint::Dendrites` (protected sites) and a `Step::Dendrites` (bundle dynamics).
   Bundle sites are counted per site; a second per-site count of bundle sites in each
   3×3×3 box makes the tests in the hot loop a single load for most sites.

Checkpoints carry the polarity, propensities, stop flags, bundles and anchors, so the
2.5-day run can be split.

## 4. Experiments

All runs: 5000 MCS before time 00:00, then the measurement window. The runner
(`examples/beltman_2007.rs`) records T-cell centres every 10 MCS (unwrapped), contact
episodes sampled every 20 MCS, snapshots and checkpoints; `analyze.py` computes the
paper's observables.

| Run | γ_sT,agDC | stop | p_retr,sp | length | Figures |
|---|---|---|---|---|---|
| `no-antigen` | −2 | no | 0.1 | 1 h | 1, 2a, 3 (black) |
| `adhesion` | −800 | no | 0.1 | 1 h | 3 (red) |
| `stop` | −2 | yes | 0.1 | 1 h | 3 (green) |
| `stop-adhesion-600` | −600 | yes | 0.1 | 10 h | 3 (blue), 4a, 4b |
| `stop-adhesion-500` | −500 | yes | 0.1 | 10 h | 4a, 4b |
| `stop-adhesion-600-slow` | −600 | yes | 0.01 | 10 h | 4a, 4b |
| `stop-adhesion-500-slow` | −500 | yes | 0.01 | 2.5 days | 4a, 4b, 4c |

The paper ran separate 1-h simulations; here the 1-h results are the first hour of
the 10-h runs, and the 10-h results are the first 10 h of the 2.5-day run. Fig. 4c
needs "a parameter setting where approximately 80% of contacts remain intact in a 1-h
simulation"; in Fig. 4a that is γ = −500 with slow retraction.
