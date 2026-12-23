# Plan: embryonic vascular plexus formation and its disruption (Kleinstreuer et al. 2013)

Status: **in progress**.

Reference: N. Kleinstreuer, D. Dix, M. Rountree, N. Baker, N. Sipes, D. Reif, R. Spencer &
T. Knudsen, *A Computational Model Predicting Disruption of Blood Vessel Development*,
PLoS Comput. Biol. **9**, e1002996 (2013), doi:10.1371/journal.pcbi.1002996.

The article's Supplement S5 (`Vasculo_Code_2012`) contains the CompuCell3D v3.6.0 input
of all three runs: the XML (`2D_vasculogenesis_control.xml`,
`…_5HPP33_LD.xml`, `…_5HPP33_HD.xml`) and the Python steppables
(`steppableBasedMitosisSteppables_*.py`). Every rule and value below is read from that
code, with Tables 1–5 of the article as the cross-check; where the two disagree the code
is taken as the model that produced the figures, and the difference is noted.

Provenance tags: **[P]** published in the article, **[S]** in the supplementary code,
**[I]** our reading of a detail that the code leaves open, **[C]** chosen here.

## 1. The model

* **Lattice** [S]: 300 × 300, hexagonal, periodic on both axes, bond and copy
  neighbourhood of order 4, `Flip2DimRatio` 1 (one copy attempt per site per MCS).
  10 000 MCS ≈ 3 h; 1 site ≈ 3 µm, 1 MCS ≈ 1 s [P].
* **Cell types** [S]: `endothelial_S` (stalk), `endothelial_T` (tip), `macrophage`
  (inflammatory), `mural`, `Apoptotic`, plus the medium. (`Wall` is declared but unused:
  the PIF initializer that would place it is commented out.)
* **Initial condition** [S]: CompuCell3D's `UniformInitializer` over the box
  (50, 50)–(250, 250) with `Width` 6 and `Gap` 2, types cycling
  `endothelial_S ×5, endothelial_T, macrophage, mural`: 625 cells of 36 sites, 62.5 %
  stalk, 12.5 % tip, 12.5 % inflammatory, 12.5 % mural, which is the article's split
  (ECs 75 %, of which a sixth are tip cells; IC and MC 12.5 % each) [P].
* **Physics** [S]: `VolumeLocalFlex` and `SurfaceLocalFlex`, i.e. a real target volume and
  surface per cell: V_t = 30 (stalk, tip), 40 (IC), 50 (MC), λ_V = 6; S_t = 4√V_t, except
  tip cells with 5√V_t, λ_S = 4, except tip cells with 8. Contact energies as in Table 2
  of the article; motility (temperature) by type: tip 20, stalk 10, IC 30, MC 20,
  apoptotic 20.
* **Fields** [S]: seven, all `FlexibleDiffusionSolverFE` with `ExtraTimesPerMC` 3, i.e.
  four forward-Euler steps per MCS: `VEGF_ext` (VEGF165, D = 0.04, k = 0.001),
  `VEGF_sol` (VEGF121, 0.18, 0.001), `CCL2` (0.08, 0.002), `CXCL10` (0.08, 0.002),
  `sol_Flt1` (sVEGFR1, 0.14, 0.004, no decay in the medium), `Protease` (0.2, 0.005, no
  diffusion to either endothelial type) and `Tie2` (0.1, 0.005, no diffusion to tip
  cells). `VEGF_ext` starts at 0.05 everywhere (the ECM's bound store) and couples to
  `sol_Flt1` with −0.02 and to `Protease` with +0.02. Secretion and uptake per type, and
  secretion on contact between two types, are the values of Table 4.
* **Chemotaxis** [S]: `merks` form with `SaturationCoef` 1, i.e. λ·(c_s/(1 + c_s) −
  c_t/(1 + c_t)), by type and field: `VEGF_ext` 600 (tip), 300 (stalk); `VEGF_sol` 400,
  200; `CCL2` 400 (tip), 200 (stalk), 400 (IC); `sol_Flt1` −200 (tip, towards stalk
  cells); `Protease` −200 (IC, towards tip cells); `Tie2` 100 (MC, towards stalk cells).
* **Steppables** [S], every 10 MCS, in this order: secretion of sVEGFR1 by stalk cells
  that share more than 5 bonds with tip cells (0.01 per boundary site); the volume
  steppable; mitosis.

The volume steppable, per cell, with c_V the sum of `VEGF_ext` and `VEGF_sol` at the site
nearest the centre of mass, a the common surface with other cells and S the surface:

| Type | Rule |
|---|---|
| stalk | apoptosis with p = 1/20 000; then if a < 26 and c_V > 0.4: if c_CXCL10 > 0.6, apoptosis with p = 1/200; else if c_CXCL10 > 0.3, V_t −= 0.001; else if c_V > 1, become a tip cell; else V_t += 0.8. Otherwise, if a > 45, apoptosis with p = 1/2000 |
| IC | V_t += 0.01·u, u ~ U(0.8, 1.2); apoptosis with p = 1/100 000 |
| MC | V_t += 0.01·u; if the common surface with stalk cells > 5, V_t += 0.02·u; apoptosis with p = 1/100 000 |
| tip | if S − (common surface with either endothelial type) < 0.001, become a stalk cell |
| apoptotic | V_t −= 0.5 while V_t > 1, then V_t = 0 |

`a` is the common surface with stalk, tip and mural cells for the stalk-cell rule (the
control code; the 5HPP-33 code counts stalk cells only — see §4), and with stalk cells
only for the mural rule. Every change of V_t is followed by S_t = 4√V_t.

Mitosis, every 10 MCS: stalk cells above volume 55, mural above 90, IC above 75 divide
with a random cut; both halves take V_t/2, λ_V = 5, S_t = 4√V_t, λ_S = 4. A stalk cell's
daughter becomes a tip cell with probability 1/5 if c_V > 0.4 at the daughter's centre,
else a stalk cell.

## 2. Readings of open details

| Detail | Reading |
|---|---|
| `Flip2DimRatio` 1 on a hexagonal lattice | one attempt per site per MCS [I] |
| the hexagonal neighbourhood of order 4 | the 30 sites of the first four distance shells of the 2D hexagonal lattice, 6 + 6 + 6 + 12 at distances 1, √3, 2 and √7 (model §21.5) [I] |
| `SecretionOnContact` versus `Secretion` for the same type and field | both apply, additively, as CompuCell3D's secretion plugin processes its list [I] |
| `secreteOutsideCellAtBoundary` | the rate is added to every medium site that shares a face with the cell [I] |
| the steppables' order within an MCS | secretion, growth and type changes, then mitosis, as the Python registers them [S] |
| `cell.surface` of the tip-cell rule | the surface over the face neighbours, as `SurfaceLocalFlex` counts it [I] |
| `ExtraTimesPerMC 3` with the `Secretion` plugin | the solver runs four times per MCS, the sources once: `Secretion` is a fixed stepper, which `Potts3D` calls once per MCS (model §21.2). Read the other way every field comes out about four times too high, 1.6 to 4.0 times over the ends of the Fig. 2 colour bars [I] |
| the units of `commonSurfaceArea` (the thresholds 26, 45 and 5) | face bonds, not surface units: `NeighborTracker` keeps a plain integer where `SurfaceTracker` scales a cell's own surface by the lattice's surface factor (model §21.4). So a 30-site cell goes quiescent at about two thirds enclosure. Read as surface units it would have to be enclosed outright, and the plexus thickens past every published figure [I] |
| `CouplingTerm` | bilinear, `κ·c·c_other`, as `FlexibleDiffusionSolverFE` applies it, not linear in the other field as eq. 8 reads (model §21.1). With the sources applied once per MCS the published coefficients are stable, a mild net sink on VEGF165; on every solver step they diverge past 10⁴⁸ within 1500 MCS [I] |
| the `Types` list of `UniformInitializer` | drawn from, not cycled: the article's Fig. 1 at 0 MCS has the types scattered, where a cycle over 25 cells a row lays them in diagonal stripes. We shuffle the cycle, which keeps the proportions exactly (`shuffle: true`) [I] |
| apoptosis draws | one uniform per cell per rule, in cell-id order [I] |
| `targetSurface` after growth | recomputed from the target volume, 4√V_t, for every type including tip cells (the code uses 4, not 5, after the first step) [S] |
| the 5HPP-33 seeds | the article runs 30 simulations per condition; the code gives one seed each (541 control, 313 both doses). We run seeds 1–30 [C] |

## 3. New engine parts

| Part | Where |
|---|---|
| field coupling | model §21.1 |
| sources once per MCS (`secretion_once_per_mcs`) | §21.2 |
| secretion on contact, boundary secretion on contact, `no_diffuse_to`, `no_decay_in` | §21.3 |
| contact- and field-conditioned behaviour: constant growth rates, several field gates per rule, common-surface and free-surface gates, growth jitter, a steppable interval, conditional apoptosis, a daughter-type probability, target surface from target volume | §21.4 |
| hexagonal 2D lattice (`lattice: hexagonal`) | §21.5 |
| the uniform box initializer | §21.6 |

AngioTool-style network metrics (vessel area, vessel percentage area, segments,
branching index, lacunarity) are computed in the case study's Python, from the exported
snapshots, as AngioTool computes them from images; they never enter the trajectory.

## 4. The 5HPP-33 runs

The two exposure runs change parameters only; the rules are the control's. From the diff
of the supplementary XML and Python:

| Parameter | Control | Low (4.44 µM) | High (40 µM) |
|---|---|---|---|
| T(tip), T(stalk) | 20, 10 | 18, 9 | 16, 8 |
| T(mural) | 20 | 20 | 10 |
| J(stalk:stalk), J(stalk:tip) | −8, −8 | −8, −8 | −7, −7 |
| J(tip:tip) | −7 | −7 | −6 |
| J(stalk:mural) | −6 | −5 | −5 |
| J(stalk:IC) | −2 | −1 | −1 |
| J(IC:tip) | −5 | −4 | −4 |
| VEGF_sol secretion by stalk cells | 0.002 | 0.002 | 0.0002 |
| Protease secretion (tip, stalk, tip-on-IC) | 0.01, 0.001, 0.01 | same | 0.003, 0.0003, 0.001 |
| CCL2 secretion (stalk, tip, IC, on contact) | 0.002, 0.004, 0.006, 0.001 | same | 0.0004, 0.0008, 0.0006, 0.0002 |
| CXCL10 secretion by IC | 0.005 | 0.005 | 0.0007 |
| stalk-cell growth | +0.8 | +0.4 | +0.1 |
| stalk-cell VEGF threshold | 0.4 | 0.4 | 0.8 |
| IC growth | 0.01 | 0.005 | 0.001 |
| MC growth, MC growth on EC contact | 0.01, 0.02 | 0.01, 0.01 | 0.005, 0.01 |
| EC apoptosis probability | 1/20 000 | 1/20 000 | 1/10 000 |
| `a` of the stalk-cell rule counts | stalk, tip, mural | stalk only | stalk only |

The last row is a change of rule, not of a parameter: both exposure files count the
common surface with stalk cells only. The article does not mention it, and it makes the
growth gate easier to pass; we keep the code's version for each run and report what it
does.
