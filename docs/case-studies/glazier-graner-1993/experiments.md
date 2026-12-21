# The experiments of Glazier & Graner (1993)

J. A. Glazier and F. Graner, *Simulation of the differential adhesion driven
rearrangement of biological cells*, Phys. Rev. E **47**, 2128–2154 (1993),
doi:[10.1103/PhysRevE.47.2128](https://doi.org/10.1103/PhysRevE.47.2128).

The article uses one model, the extended large-Q Potts model of Graner & Glazier (1992),
and changes the contact energies, the temperature, the area constraint or the
initial condition to produce different biological behaviours. This page lists every
simulated experiment in the article and whether TissueSim can express it. The
[reproduction report](reproduction.md) gives the results.

## Common model and protocol (Sec. II)

| Item | Article | TissueSim |
|---|---|---|
| Hamiltonian | Eq. (2): contact energies J(τ, τ′) between unlike spins + λ(a − A_τ)² | same |
| Lattice | square, second-nearest neighbours (8) | `neighborhood: moore` |
| Dynamics | Metropolis copy of a random neighbour's spin; T = 0 accepts ΔH = 0 with P = ½ | same; Fig. 28 adds medium nucleation (`medium_nucleation_probability`) |
| MCS | 16 × number of sites attempts | `attempts_per_site_per_mcs: 16` |
| Cells | "approximately 40 lattice sites", "approximately N = 1000 cells" | 1024 cells, A = 40 |
| Initial condition | square aggregate of rectangular cells of one type (J = 2, J(cell, M) = 8), equilibrated 400 MCS at T = 5, λ = 1 (Figs. 4–5); then random typing, the same pattern for every experiment | the same: `equilibration_temperature`, `equilibration_lambda_area` and `equilibration_adhesion_matrix` in every project, so all runs with seed 42 start from one pattern |
| Measurement | after 2 MCS of T = 0 annealing on the displayed copy | `annealing_mcs: 2` |
| Observables | total boundary length (mismatched bonds), fractional boundary lengths, ⟨n⟩ and μ₂–μ₄ of bulk cells, type–type correlation | all in the CLI at every sample time: fractional lengths (Crofton estimator), mismatched bonds (`bonds_*`), ⟨n⟩ and μ₂–μ₄ (`neighbor_mu*`, with corner contacts `*_moore`), and a type–type correlation function C(r) (`type_correlation_*.csv`, our definition) |

## Inventory

Surface tensions are γ(τ,τ′) = J(τ,τ′) − [J(τ,τ) + J(τ′,τ′)]/2 and γ(τ,M) = J(τ,M) − J(τ,τ)/2
(Eq. 5). "Project" is the file in [`projects/glazier-graner-1993/`](../../../projects/glazier-graner-1993/).

| # | Experiment (section, figures) | J(l,l), J(d,d), J(l,d), J(l,M), J(d,M) | γ(l,d), γ(l,M), γ(d,M) | T, λ | Initial condition, length | Project | Expressible |
|---|---|---|---|---|---|---|---|
| 1 | Annealing convergence (II D 2, Figs. 2–3) | 2, –, –, 8, – (one type) | –, 7, – | T = 0 from the pattern of #2 | 0–40 MCS of T = 0 | #2 with `--annealing-mcs k` (the annealing of a measured copy is this experiment) | **yes** |
| 2 | Global equilibration (II D 3, Figs. 4–5) | 2, –, –, 8, – (one type) | –, 7, – | 5, 1 | rectangles, 700 MCS | `glazier-graner-1993-equilibration` | **yes** |
| 3 | Checkerboard (III A, Figs. 7–8, Table I at T = 10) | 10, 8, 6, 12, 12 | −3, 7, 8 | 10, 1 | random typing, 2000 MCS | `glazier-graner-1993-checkerboard` | **yes** |
| 4 | Checkerboard vs. temperature (III A 3, Fig. 9, Table I) | as #3 | as #3 | T = 0, 2, 5, 10, 15, 40 | identical initial condition, 2000 MCS | #3 with `--temperature` | **yes** |
| 5 | Cell sorting (III B, Figs. 12–14, Table II at T = 10) | 14, 2, 11, 16, 16 | 3, 9, 15 | 10, 1 | random typing, 13 500 MCS | `glazier-graner-1993-cell-sorting` | **yes** |
| 6 | Sorting vs. temperature (III B 4, Fig. 15, Table II) | as #5 | as #5 | T = 2, 5, 10, 15, 20, 40, 80 | identical initial condition | #5 with `--temperature` | **yes** |
| 7 | Sorting vs. area constraint (III B 5, Fig. 16, Table III) | as #5 | as #5 | T = 5, λ = 0.1 … 10 | identical initial condition | #5 with `--temperature 5 --lambda` | **yes** |
| 8 | Engulfment (III C, Figs. 18–19) | 14, 2, 11, 16, 16 | 3, 9, 15 | 10, 1 | **upper half light, lower half dark**, 10 000 MCS | `glazier-graner-1993-engulfment` | **yes** (`typing: by_position`) |
| 9 | Position reversal (III D, Figs. 20–21) | 14, 2, 11, 30, 16 | 3, 23, 15 | 10, 1 | random typing, 10 000 MCS | `glazier-graner-1993-position-reversal` | **yes** |
| 10 | Partial sorting (III E, Figs. 22–24) | 11, 2, 14, 16, 16 | 7.5, 10.5, 15 | 5, 1 | random typing, 2000 MCS | `glazier-graner-1993-partial-sorting` | **yes** |
| 11 | Light-cell dispersal (III F 1, Fig. 25) | 14, 4, 11, 2, 16 | 2, −5, 14 | 5, 1 | random typing, 480 MCS | `glazier-graner-1993-light-dispersal` | **yes** |
| 12 | Light–dark dispersal (III F 2, Fig. 26) | 14, 2, 35, 16, 16 | 27, 9, 15 | 5, 1 | random typing, 2000 MCS | `glazier-graner-1993-light-dark-dispersal` | **yes** |
| 13 | Extreme partial sorting (III F 2, Fig. 27) | 14, 2, 29, 16, 16 | 21, 9, 15 | 5, 1 | random typing, 2000 MCS | `glazier-graner-1993-extreme-partial-sorting` | **yes** |
| 14 | Vacancy nucleation / cavity (III F 3, Fig. 28) | 14, 2, 11, 16, 16 | 3, 9, 15 | 5, 1, **A_l = 20, A_d = 40** | random typing, 200 MCS, **vacancy nucleation allowed** | `glazier-graner-1993-vacancy-nucleation` | **yes** (`target_cell_area_light`, `medium_nucleation_probability`); the nucleation rate is not published |

The figures of real tissue (Figs. 6, 10, 11, 17) are experimental observations, not
simulations.

## What is still not covered

All 14 experiments can be set up. Four options were added to TissueSim for this article
([the model, §8](../../mathematical-model.md#8-options-for-glazier--graner-1993)):
per-type target areas (#14), typing by position (#8), equilibration parameters
separate from the run's, which give every run one initial pattern (#4, #6, #7), and
medium nucleation (#14). What remains outside the model or the CLI:

1. **The nucleation rate** (#14). The article removes "the constraint on vacancy
   nucleation" without saying how, or how often a vacancy is proposed. TissueSim
   proposes the medium with a probability p per attempt; p is chosen
   ([reproduction, Sec. 9](reproduction.md#9-vacancy-nucleation-sec-iii-f-3-fig-28)).
2. **Type–type correlation function** (Figs. 13d, 21b). The article does not define
   it precisely. The CLI writes C(r), the excess probability that two sites `r` apart
   in different cells have the same type ([CLI reference](../../cli.md#observables-beyond-the-boundary-lengths)),
   so curves are comparable in shape, not in value.

The total boundary length in the article's units (mismatched bonds; Figs. 5a, 8a, 13a,
15c, 16a) and μ₃, μ₄ (Tables I–III) were computed only by
[`analyze_snapshots.py`](analyze_snapshots.py) until the CLI gained the `bonds_*`,
`neighbor_mu3`, `neighbor_mu4` and `*_moore` columns. On the snapshots of the
checkerboard and equilibration runs both give the same values (to 10⁻¹⁴), and the same
values as the committed [`snapshot_statistics.json`](data/snapshot_statistics.json).
