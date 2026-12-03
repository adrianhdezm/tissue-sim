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
| Dynamics | Metropolis copy of a random neighbour's spin; T = 0 accepts ΔH = 0 with P = ½ | same |
| MCS | 16 × number of sites attempts | `attempts_per_site_per_mcs: 16` |
| Cells | "approximately 40 lattice sites", "approximately N = 1000 cells" | 1024 cells, A = 40 |
| Initial condition | square aggregate of rectangular cells of one type (J = 2, J(cell, M) = 8), equilibrated 400 MCS at T = 5, λ = 1 (Figs. 4–5); then random typing, the same pattern for every experiment | built per project with the project's own J, T and λ (see [Limitations](#what-the-model-cannot-express-yet)) |
| Measurement | after 2 MCS of T = 0 annealing on the displayed copy | `annealing_mcs: 2` |
| Observables | total boundary length (mismatched bonds), fractional boundary lengths, ⟨n⟩ and μ₂–μ₄ of bulk cells, type–type correlation | fractional lengths (Crofton estimator), ⟨n⟩ and μ₂ in the CLI; mismatched bonds and μ₃, μ₄ with [`analyze_snapshots.py`](analyze_snapshots.py); no correlation function |

## Inventory

Surface tensions are γ(τ,τ′) = J(τ,τ′) − [J(τ,τ) + J(τ′,τ′)]/2 and γ(τ,M) = J(τ,M) − J(τ,τ)/2
(Eq. 5). "Project" is the file in [`projects/glazier-graner-1993/`](../../../projects/glazier-graner-1993/).

| # | Experiment (section, figures) | J(l,l), J(d,d), J(l,d), J(l,M), J(d,M) | γ(l,d), γ(l,M), γ(d,M) | T, λ | Initial condition, length | Project | Expressible |
|---|---|---|---|---|---|---|---|
| 1 | Annealing convergence (II D 2, Figs. 2–3) | 2, –, –, 8, – (one type) | –, 7, – | T = 0 from the pattern of #2 | 0–40 MCS of T = 0 | #2 with `--annealing-mcs k` (the annealing of a measured copy is this experiment) | **yes** |
| 2 | Global equilibration (II D 3, Figs. 4–5) | 2, –, –, 8, – (one type) | –, 7, – | 5, 1 | rectangles, 700 MCS | `glazier-graner-1993-equilibration` | **yes** |
| 3 | Checkerboard (III A, Figs. 7–8, Table I at T = 10) | 10, 8, 6, 12, 12 | −3, 7, 8 | 10, 1 | random typing, 2000 MCS | `glazier-graner-1993-checkerboard` | **yes** |
| 4 | Checkerboard vs. temperature (III A 3, Fig. 9, Table I) | as #3 | as #3 | T = 0, 2, 5, 10, 15, 40 | identical initial condition, 2000 MCS | #3 with `--temperature` | **partly**: the initial pattern is equilibrated at each T |
| 5 | Cell sorting (III B, Figs. 12–14, Table II at T = 10) | 14, 2, 11, 16, 16 | 3, 9, 15 | 10, 1 | random typing, 13 500 MCS | `glazier-graner-1993-cell-sorting` | **yes** |
| 6 | Sorting vs. temperature (III B 4, Fig. 15, Table II) | as #5 | as #5 | T = 2, 5, 10, 15, 20, 40, 80 | identical initial condition | #5 with `--temperature` | **partly**: as #4 |
| 7 | Sorting vs. area constraint (III B 5, Fig. 16, Table III) | as #5 | as #5 | T = 5, λ = 0.1 … 10 | identical initial condition | #5 with `--temperature 5 --lambda` | **partly**: the initial pattern is equilibrated at each λ |
| 8 | Engulfment (III C, Figs. 18–19) | 14, 2, 11, 16, 16 | 3, 9, 15 | 10, 1 | **upper half light, lower half dark**, 10 000 MCS | – | **no**: no half/half typing |
| 9 | Position reversal (III D, Figs. 20–21) | 14, 2, 11, 30, 16 | 3, 23, 15 | 10, 1 | random typing, 10 000 MCS | `glazier-graner-1993-position-reversal` | **yes** |
| 10 | Partial sorting (III E, Figs. 22–24) | 11, 2, 14, 16, 16 | 7.5, 10.5, 15 | 5, 1 | random typing, 2000 MCS | `glazier-graner-1993-partial-sorting` | **yes** |
| 11 | Light-cell dispersal (III F 1, Fig. 25) | 14, 4, 11, 2, 16 | 2, −5, 14 | 5, 1 | random typing, 480 MCS | `glazier-graner-1993-light-dispersal` | **yes** |
| 12 | Light–dark dispersal (III F 2, Fig. 26) | 14, 2, 35, 16, 16 | 27, 9, 15 | 5, 1 | random typing, 2000 MCS | `glazier-graner-1993-light-dark-dispersal` | **yes** |
| 13 | Extreme partial sorting (III F 2, Fig. 27) | 14, 2, 29, 16, 16 | 21, 9, 15 | 5, 1 | random typing, 2000 MCS | `glazier-graner-1993-extreme-partial-sorting` | **yes** |
| 14 | Vacancy nucleation / cavity (III F 3, Fig. 28) | 14, 2, 11, 16, 16 | 3, 9, 15 | 5, 1, **A_l = 20, A_d = 40** | random typing, 200 MCS | – | **no**: one target area for all cells |

The figures of real tissue (Figs. 6, 10, 11, 17) are experimental observations, not
simulations.

## What the model cannot express yet

Each item names the smallest change that would make the experiment expressible.

1. **Per-type target area** (#14). `target_cell_area` is one number. Fig. 28 needs
   A_l = 20 and A_d = 40, i.e. a target area per cell type (and the paper's Eq. 2 already
   writes A_τ(σ)).
2. **Typing by position** (#8). Cells are typed at random. Engulfment needs the upper half
   of the equilibrated aggregate light and the lower half dark: an
   `initialization.typing: random | split` option (with an axis).
3. **One initial pattern for every run of a sweep** (#4, #6, #7). The initial
   condition is equilibrated with the run's own J, T and λ, so a temperature or λ sweep
   also changes the starting pattern. At T = 0 the square aggregate does not round
   at all, and at λ = 0.1 cells already vanish during equilibration. The article
   equilibrates once (J = 2, J(cell, M) = 8, T = 5, λ = 1) and reuses that pattern.
   Separate `equilibration_temperature`, `equilibration_lambda` and equilibration
   energies, or starting a run from a saved snapshot, would fix this.
4. **Type–type correlation function** (Figs. 13d, 21b). Not measured; the article does
   not define it precisely either.
5. **Total boundary length in the article's units** (Figs. 5a, 8a, 13a, 15c, 16a). The
   CLI reports a Crofton length; [`analyze_snapshots.py`](analyze_snapshots.py)
   counts mismatched Moore bonds from the saved snapshots, but only at snapshot times.
6. **μ₃ and μ₄** (Tables I–III). Computed by `analyze_snapshots.py`, not by the CLI.
