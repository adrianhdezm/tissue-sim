# Project files

A simulation is described by a **project file**: a small YAML document with the
lattice, the physics, the initial condition, the run protocol and optional analysis.
The [mathematical model](mathematical-model.md) defines every parameter, and
[architecture.md](architecture.md) describes how the format is parsed and versioned.

## Format

```yaml
version: 1
name: my-sorting-run
description: Two cell types sorting in a 200 × 200 box.
simulation:
  width: 200
  height: 200
  boundary_condition: periodic     # or non_periodic
  neighborhood: moore              # or von_neumann
  seed: 42
  temperature: 10.0
  lambda_area: 1.0
  target_cell_area: 40
  adhesion_matrix:                 # rows/columns: medium, dark, light
    - [0.0, 16.0, 16.0]
    - [16.0, 2.0, 11.0]
    - [16.0, 11.0, 14.0]
  attempts_per_site_per_mcs: 16
  initialization:
    cell_count: 400
    dark_fraction: 0.5
    equilibration_mcs: 400
    equilibration_cell_type: dark
    size_jitter: 0.25
protocol:
  simulation_mcs: 10000            # run length
  annealing_mcs: 2                 # T = 0 annealing of a copy before each measurement
  snapshot_mcs: [0, 1, 100, 1000, 4000, 10000]
  samples_per_decade: 20           # logarithmically spaced measurements
  sample_interval_mcs: 0           # plus an optional linear interval
analysis:                          # optional; never changes the trajectory
  log_fits:
    range_mcs: [5, 4000]
    columns: [fraction_dark_dark, fraction_light_light, fraction_dark_light]
  summary_mcs: [1, 10, 100, 1000, 10000]   # times reported by sweep summaries
```

Only `name` is required. Every other field falls back to the default shown above, and
`analysis` is off unless given. A few options are omitted from the example because they
are off by default: per-type target areas (`target_cell_area_dark`,
`target_cell_area_light`), `medium_nucleation_probability`, equilibration with other
parameters than the run (`initialization.equilibration_temperature`,
`equilibration_lambda_area`, `equilibration_adhesion_matrix`) and typing by position
(`initialization.typing: by_position`, `light_side`); see
[the model](mathematical-model.md#8-options-for-glazier--graner-1993). The initial
aggregate can tile a rectangle instead of the centred square
(`initialization.region: {x, y, width, height}`), and the `simulation.morphogenesis`
block adds the CompuCell sub-models, each optional: `domain`, `reaction_diffusion`,
`sam`, `haptotaxis`, `growth` and `differentiation`; see
[§9 of the model](mathematical-model.md#9-morphogenesis-izaguirre-et-al-2004) and
the commented [limb project](../projects/izaguirre-2004/izaguirre-2004-limb.yaml).
`simulation.surface_constraint: {lambda, target: {dark, light}}` adds CompuCell3D's
surface term ([§10](mathematical-model.md#10-surface-constraint-cickovski-et-al-2005)).
`simulation.cell_types: [a, b, c]` declares named cell types (default `[dark, light]`):
the adhesion matrix then has one row per type after the medium, per-type values are maps
keyed by name (`target_cell_areas`, `initialization.type_fractions`), and measurement
columns follow the names (`a_cells`, `fraction_a_b`, …).
`morphogenesis.gradients` and `morphogenesis.type_transitions` add prescribed fields and
a cell-type map
([§11](mathematical-model.md#11-named-cell-types-and-the-cell-type-map)).
`simulation.depth: D` (D ≥ 3) makes the lattice three-dimensional. `neighbor_order`
(1–4 in 2D, 1–5 in 3D) and `proposal_neighbor_order` set the bond and the copy-source
neighbourhoods, and `boundary_condition` may be a map `{x, y, z}`
([§12](mathematical-model.md#12-three-dimensional-lattices)). The morphogenesis
block runs in 3D too (`proximal_side: front` or `back`, a 3D reaction–diffusion grid),
and adds `growth.division: long_axis | random_plane` and a density-triggered
`domain.density_trigger`. `lambda_volume` and `target_cell_volume` are accepted as
aliases. `initialization.pif: start.pif` starts from a CompuCell3D PIF file (path
relative to the project) instead of the tiled aggregate; `tissue-sim export` writes PIF
and VTK ImageData (`.vti`) from any snapshot.
The CompuCell3D plugins of the tumour model of Shirinifard et al. (2009) are blocks of
`simulation`, each optional, and they cannot be combined with `morphogenesis`:
`volume_constraint` and `temperature_by_type` (per-type λ and T), `death` and
`apoptosis` ([§13](mathematical-model.md#13-per-type-physics-and-cell-death)),
`fields` (diffusing fields with a kernel or explicit solver, secretion, uptake and fixed
values; [§14](mathematical-model.md#14-diffusing-fields)), `cell_behaviour`
(growth, type transitions and division read from the fields;
[§15](mathematical-model.md#15-cell-behaviour-from-the-fields)), and `links`
(formed once, or relinked as CompuCell3D's tracker does with `update: compucell3d`) and
`chemotaxis` ([§16](mathematical-model.md#16-elastic-links-and-chemotaxis)).
Their observables (cell counts per type, deaths, divisions, field means, ruptured links)
go to `biology.csv`.
The T-cell–dendritic-cell model of Beltman et al. (2007) adds four more blocks
([§17](mathematical-model.md#17-immune-cells-frozen-types-scattered-cells-persistence-and-dendrites-beltman-et-al-2007)):
`frozen` types (a static reticular network), `initialization.scatter` (cubic cells on a
grid or at random positions, and random rods), `persistence` (persistent motility from
a polarity that follows each cell's displacement, with stop signals on contact and an
optional random restart when a cell barely moved) and `dendrites` (dendritic cells
probing with growing and retracting actin bundles). The simulation field
`sweep: permutation` visits every site once per pass in a shuffled order instead of
drawing targets at random.
The chemotaxis model of Vroomans et al. (2012) adds two more
([§18](mathematical-model.md#18-chemotaxis-towards-dendritic-cells-desensitization-and-cell-turnover-vroomans-et-al-2012)):
`desensitization` (cells that stop responding to a chemokine for a while after touching
a given type, or after sensing it above a threshold) and `turnover` (cells that touch one
face of the lattice shrink and leave, and each is replaced at once by a new cell at a
random position of an entry region). Chemotaxis rows gain `extension_only` (only the
extending cell responds, the paper's eq. 3) and `sensitive_only` (only sensitive cells
respond), and `initialization.scatter` gains `slabs` (a static layer such as a capsule),
`only`/`except` (grid boxes to fill or leave empty), and discs or balls (`rods` with
`length: 0`) that do not overlap (`separate: true`).
The Act model of Niculescu et al. (2015) adds two more
([§19](mathematical-model.md#19-the-act-model-and-the-connectivity-constraint-niculescu-et-al-2015)):
`act` (one row per type, `{type, lambda, max}`: sites a cell gains remember the copy for
`max` MCS, and copies from active into less active sites are favoured by up to `lambda`)
and `connectivity` (types whose cells may not be split by a copy; 2D and 3D;
`connectivity_penalty` makes it a ΔH penalty instead of a refusal, and
`connectivity_strict: true` drops the exemption for sites where only two cells meet, and
`connectivity_exact: true`, in 3D, refuses only the copies that would really split the
cell, so cells can open loops and untangle, and `connectivity_faces: true`, in 3D, is the
face-neighbour test of Durand & Guesnet as used by Belousov et al. 2024). A field gains
`initial_slope` (`[s_x, s_y, s_z]`, added to `initial`: a fixed linear gradient when it
neither diffuses nor decays).
The Poissonian cellular Potts model of Belousov et al. (2024) adds two more
([§20](mathematical-model.md#20-poissonian-kinetics-and-proliferation-belousov-et-al-2024)):
`kinetics` (`{time_step, medium_action_rate, action_rates: {type: α}, active_exponent}`:
every site attempts at the action rate of its type, one MCS is `time_step` of physical
time, and an attempt picks one of the distinct values of its neighbours, or keeps its
own, with Boltzmann weights scaled by the ratio of action rates) and `proliferation`
(`{types, volume_rate, division_volume | division_volumes, targets_from_volume,
continue_cycles, division_method}`: target volumes grow every MCS and a cell divides when
its volume reaches a division volume drawn at birth).
The vascular plexus model of Kleinstreuer et al. (2013) adds one lattice and a handful of
field and behaviour keys
([§21](mathematical-model.md#21-the-vascular-plexus-coupled-fields-contact-rules-and-the-hexagonal-lattice-kleinstreuer-et-al-2013)):
`simulation.lattice: hexagonal` is CompuCell3D's 2D hexagonal lattice, where every site
has six nearest neighbours and the surface of a bond is 0.620 (surface targets, the
`from_volume` coefficient and surface λ are converted for you, so a project transfers
between the lattices unchanged). A field gains `coupling` (`[{field, coefficient}]`, the
bilinear `CouplingTerm`), `secretion_once_per_mcs` (the sources applied once per MCS
rather than once per solver step, as CompuCell3D's `Secretion` plugin does),
`secretion_on_contact` (`[{type, with, rate}]`), `no_diffuse_to` and `no_decay_in`.
`cell_behaviour` gains `interval_mcs` (the steppable stride), `secretion` (boundary
secretion, conditioned), and on every rule `conditions` (`[{field, plus, above, below}]`,
a sum of fields at the cell's site) and `contacts` (`[{with, above, below, free}]`, the
border a cell shares with the listed types, counted in face bonds as CompuCell3D's
`commonSurfaceArea` is). Growth rules take a constant `volume_rate` and `jitter`,
transitions and `random_changes` a `probability`, division a `daughter_instead`
(`{to, probability, conditions}`), and `surface_constraint` a `from_volume` map
(S̄ = k·√V̄ after every change of the volume target).
`initialization.uniform` (`{region, width, gap, types, shuffle}`) is CompuCell3D's
`UniformInitializer`: square cells on a grid, taking the listed types in turn, or, with
`shuffle: true`, that cycle permuted over the cells from the project's seed.
`tissue-sim new my.yaml` writes the defaults, and
`tissue-sim validate my.yaml --resolved` prints a project with every default filled in.
Optional `reference` and `description` fields document where the parameters come from.

## Example projects

The examples in [`projects/`](../projects):

| Project | Lattice, cells | Length | Purpose |
|---|---|---|---|
| [`quick-demo.yaml`](../projects/quick-demo.yaml) | 120², 144 | 2 000 MCS | Sorting in a few seconds; the default in the web app |
| [`cell-sorting-3d.yaml`](../projects/cell-sorting-3d.yaml) | 40³, 216 | 2 000 MCS | Sorting in 3D in about ten seconds in the browser; open the 3D view |
| [`graner-glazier-1992-400-cells.yaml`](../projects/graner-glazier-1992-400-cells.yaml) | 200², 400 | 10 000 MCS | The published parameters on a smaller aggregate |
| [`graner-glazier-1992.yaml`](../projects/graner-glazier-1992.yaml) | 300², 1024 | 10 000 MCS | The published parameters; every value is marked as published or chosen |
| [`glazier-graner-1993/`](../projects/glazier-graner-1993/) (10 projects) | 300², 1024 | 200–13 500 MCS | The experiments of Glazier & Graner (1993): checkerboard, sorting, engulfment, position reversal, partial sorting, dispersal, vacancy nucleation. Not built-in examples in the web app; import them |
| [`izaguirre-2004/izaguirre-2004-limb.yaml`](../projects/izaguirre-2004/izaguirre-2004-limb.yaml) | 100 × 300, 113 → ≈ 800 | 10 000 MCS | Avian limb skeletal patterning with the CompuCell model (morphogenesis block). Import it in the web app |
| [`cickovski-2005/`](../projects/cickovski-2005/) (4 projects) | 71 × 36 × 211, 1491 → ≈ 2200 (3D); 71 × 211 (2D) | 4 250 MCS | The 3D limb of CompuCell3D with an apical zone, a two-way cell-type map and density-triggered growth, plus 2D counterparts and variants without the apical zone. Import them in the web app |
| [`beltman-2007/`](../projects/beltman-2007/) (7 projects) | 100³, 3500 T cells, 30 specific T cells, 150 DCs, 3000 rods | 8 600–221 000 MCS | T-cell motility and T-cell–DC contacts in a lymph node (Beltman et al. 2007): persistent T cells on a static network, DCs with dendrites, stop signals and stronger adhesion to antigen-bearing DCs. Run with the case study's runner; they also load in the web app (100³ ≤ 192³) |
| [`beltman-2007-topology/`](../projects/beltman-2007-topology/) (6 projects) | 100³, 3030 T cells, 145 DCs, 3000 rods | 2 800 MCS | T-cell migration shaped by lymph node topology (Beltman et al. 2007, *J. Exp. Med.*): persistent T cells, DCs with a large surface, a static network; variants of Δt and network density. Run with the case study's runner; they also load in the web app |
| [`vroomans-2012/`](../projects/vroomans-2012/) (5 projects) | 500² (2D), 6700 T cells, 9 DCs, 900 discs; 100³, 5000 T cells | 3 700–21 700 MCS | T-cell chemotaxis towards dendritic cells in a lymph node (Vroomans et al. 2012): a chemokine secreted by the DCs, desensitization after a DC contact, T cells that leave at the bottom and re-enter; one variant with a single producing DC. Run with the case study's runner |
| [`niculescu-2015/`](../projects/niculescu-2015/) (4 projects) | 200² with 1 cell; 100 × 300 in a gradient; 500² with 625 cells; 500² with 1 T cell in 1680 skin cells | 5 000–30 000 MCS | Shape-driven migration with the Act model (Niculescu et al. 2015): amoeboid and keratocyte-like single cells, chemotaxis in a linear gradient, collective migration, a T cell crawling through skin. They run with the CLI or the web app; the case study's runner records tracks and shapes |
| [`belousov-2024/`](../projects/belousov-2024/) (2 projects) | 84³, 1 → 26 cells; 26 → ≈ 45 EPI and PrE cells | 2 300 MCS; 1 920 MCS (8 h) | Sorting of epiblast and primitive endoderm cells in an inner cell mass with Poissonian kinetics (Belousov et al. 2024): the first grows the aggregate from one cell, the second sorts it, starting from a PIF file. Run with the case study's runner |
| [`shirinifard-2009/`](../projects/shirinifard-2009/) (2 projects) | 180³, 1 tumour cell and 1674 endothelial cells → ≈ 900–1000 live tumour cells | 30 000–75 000 MCS | A vascular tumour without and with angiogenesis (CompuCell3D's Code S1 of Shirinifard et al. 2009): oxygen and VEGF-A fields, hypoxia, necrosis, division, elastic vessels, chemotaxis. Run them with the CLI, or import the YAML together with its PIF file in the web app (180³ ≤ 192³; about a second per MCS there) |
| [`kleinstreuer-2013/`](../projects/kleinstreuer-2013/) (3 projects) | 300² hexagonal, 625 → ≈ 900 cells of five types | 10 000 MCS (≈ 3 h) | Embryonic vascular plexus formation and its disruption by a thalidomide analog (Kleinstreuer et al. 2013): endothelial tip and stalk cells, inflammatory and mural cells under seven diffusing signals, with the control and the two 5HPP-33 concentrations. Run them with the CLI or the case study's runner |
