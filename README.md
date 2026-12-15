# TissueSim

TissueSim is a reproducible simulation environment for Cellular Potts (extended
large-Q Potts) models of biological tissue. The engine is written in Rust and runs
natively as a command-line tool and in the browser as WebAssembly in a Web Worker.

A simulation is described by a **project file**: a small YAML document with the
lattice, the physics, the initial condition, the run protocol and optional analysis.
Create or import a project in the browser, run it, replay the run and export it as a
video. Or run it from the command line to get measurements, snapshots
and figures. The same project and seed give the same trajectory, bit for bit, in both.

The current model has two cell types with different adhesion (dark and light) in a
medium. Starting from a random mixture, they sort out. One of the example projects uses
the parameters of **F. Graner & J. A. Glazier, *Phys. Rev. Lett.* 69, 2013 (1992)**,
and the [case study](docs/case-studies/graner-glazier-1992/reproduction.md) compares
its results with the article.

An optional **morphogenesis** block adds the multi-model approach of CompuCell
(**J. A. Izaguirre et al., *Bioinformatics* 20, 1129 (2004)**): a Schnakenberg
reaction–diffusion pre-pattern, a secreted extracellular matrix with haptotaxis, cell
growth and division, differentiation and a growing domain. Projects without it run
exactly as before. See the [comparison with CompuCell](docs/compucell-comparison.md)
and the [limb case study](docs/case-studies/izaguirre-2004/).

![Sorting with the Graner–Glazier project, seed 42](docs/case-studies/graner-glazier-1992/figures/snapshots_seed42.svg)

## Highlights

* **Projects, not presets.** Every parameter lives in one versioned YAML file, which
  you can save, share, open in the web app or run from the CLI. Omitted fields take
  documented defaults, and unknown fields are rejected, so a typo cannot slip through.
* **A simulation environment in the browser.** Start, pause, continue, stop, step and
  reset the run. A timeline lets you scrub back through the run and replay it. The run
  exports as a WebM video, and the project plus its results export as a zip.
* **Verified numerics.** Local ΔH agrees with a full Hamiltonian recomputation on random
  states, energy accounting is exact over thousands of moves, and invariants hold
  through long runs.
* **Bit-identical native and WebAssembly trajectories.** A shared fixture is checked
  in both builds, and the 1024-cell Graner–Glazier project gives the same digest in
  Chrome and natively.

## Repository layout

```
crates/tissue-sim-core   physics engine and the project format (no browser or CLI dependencies)
crates/tissue-sim-cli    `tissue-sim` binary: new, validate, run, sweep, figures, summarize
crates/tissue-sim-wasm   thin wasm-bindgen layer
web/                     React + Vite simulation environment (worker, canvas, replay, charts)
projects/                example projects
docs/                    model, numerics, architecture, reproducibility, performance, case studies
```

See [docs/architecture.md](docs/architecture.md).

## Installation

Requirements:

* Rust stable, 1.85 or later (edition 2024)
* For the web app: `wasm-pack`, the `wasm32-unknown-unknown` target, Node 24 and pnpm 12

```bash
git clone https://github.com/adrianhdezm/tissue-sim && cd tissue-sim
cargo build --release            # builds ./target/release/tissue-sim
```

## Projects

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
[the model](docs/mathematical-model.md#8-options-for-glazier--graner-1993). The initial
aggregate can tile a rectangle instead of the centred square
(`initialization.region: {x, y, width, height}`), and the `simulation.morphogenesis`
block adds the CompuCell sub-models, each optional: `domain`, `reaction_diffusion`,
`sam`, `haptotaxis`, `growth` and `differentiation`; see
[§9 of the model](docs/mathematical-model.md#9-morphogenesis-izaguirre-et-al-2004) and
the commented [limb project](projects/izaguirre-2004/izaguirre-2004-limb.yaml).
`simulation.surface_constraint: {lambda, target: {dark, light}}` adds CompuCell3D's
surface term ([§10](docs/mathematical-model.md#10-surface-constraint-cickovski-et-al-2005)).
`simulation.cell_types: [a, b, c]` declares named cell types (default `[dark, light]`):
the adhesion matrix then has one row per type after the medium, per-type values are maps
keyed by name (`target_cell_areas`, `initialization.type_fractions`), and measurement
columns follow the names (`a_cells`, `fraction_a_b`, …).
`morphogenesis.gradients` and `morphogenesis.type_transitions` add prescribed fields and
a cell-type map
([§11](docs/mathematical-model.md#11-named-cell-types-and-the-cell-type-map)).
`simulation.depth: D` (D ≥ 3) makes the lattice three-dimensional. `neighbor_order`
(1–4 in 2D, 1–5 in 3D) and `proposal_neighbor_order` set the bond and the copy-source
neighbourhoods, and `boundary_condition` may be a map `{x, y, z}`
([§12](docs/mathematical-model.md#12-three-dimensional-lattices)). The morphogenesis
block runs in 3D too (`proximal_side: front` or `back`, a 3D reaction–diffusion grid),
and adds `growth.division: long_axis | random_plane` and a density-triggered
`domain.density_trigger`. `lambda_volume` and `target_cell_volume` are accepted as
aliases. `initialization.pif: start.pif` starts from a CompuCell3D PIF file (path
relative to the project) instead of the tiled aggregate; `tissue-sim export` writes PIF
and VTK ImageData (`.vti`) from any snapshot.
The CompuCell3D plugins of the tumour model of Shirinifard et al. (2009) are blocks of
`simulation`, each optional, and they cannot be combined with `morphogenesis`:
`volume_constraint` and `temperature_by_type` (per-type λ and T), `death` and
`apoptosis` ([§13](docs/mathematical-model.md#13-per-type-physics-and-cell-death)),
`fields` (diffusing fields with a kernel or explicit solver, secretion, uptake and fixed
values; [§14](docs/mathematical-model.md#14-diffusing-fields)), `cell_behaviour`
(growth, type transitions and division read from the fields;
[§15](docs/mathematical-model.md#15-cell-behaviour-from-the-fields)), and `links`
(formed once, or relinked as CompuCell3D's tracker does with `update: compucell3d`) and
`chemotaxis` ([§16](docs/mathematical-model.md#16-elastic-links-and-chemotaxis)).
Their observables (cell counts per type, deaths, divisions, field means, ruptured links)
go to `biology.csv`.
The T-cell–dendritic-cell model of Beltman et al. (2007) adds four more blocks
([§17](docs/mathematical-model.md#17-immune-cells-frozen-types-scattered-cells-persistence-and-dendrites-beltman-et-al-2007)):
`frozen` types (a static reticular network), `initialization.scatter` (cubic cells on a
grid or at random positions, and random rods), `persistence` (persistent motility from
a polarity that follows each cell's displacement, with stop signals on contact) and
`dendrites` (dendritic cells probing with growing and retracting actin bundles).
`tissue-sim new my.yaml` writes the defaults, and
`tissue-sim validate my.yaml --resolved` prints a project with every default filled in.
Optional `reference` and `description` fields document where the parameters come from.

The examples in [`projects/`](projects):

| Project | Lattice, cells | Length | Purpose |
|---|---|---|---|
| [`quick-demo.yaml`](projects/quick-demo.yaml) | 120², 144 | 2 000 MCS | Sorting in a few seconds; the default in the web app |
| [`cell-sorting-3d.yaml`](projects/cell-sorting-3d.yaml) | 40³, 216 | 2 000 MCS | Sorting in 3D in about ten seconds in the browser; open the 3D view |
| [`graner-glazier-1992-400-cells.yaml`](projects/graner-glazier-1992-400-cells.yaml) | 200², 400 | 10 000 MCS | The published parameters on a smaller aggregate |
| [`graner-glazier-1992.yaml`](projects/graner-glazier-1992.yaml) | 300², 1024 | 10 000 MCS | The published parameters; every value is marked as published or chosen |
| [`glazier-graner-1993/`](projects/glazier-graner-1993/) (10 projects) | 300², 1024 | 200–13 500 MCS | The experiments of Glazier & Graner (1993): checkerboard, sorting, engulfment, position reversal, partial sorting, dispersal, vacancy nucleation. Not built-in examples in the web app; import them |
| [`izaguirre-2004/izaguirre-2004-limb.yaml`](projects/izaguirre-2004/izaguirre-2004-limb.yaml) | 100 × 300, 113 → ≈ 800 | 10 000 MCS | Avian limb skeletal patterning with the CompuCell model (morphogenesis block). Import it in the web app |
| [`cickovski-2005/`](projects/cickovski-2005/) (4 projects) | 71 × 36 × 211, 1491 → ≈ 2200 (3D); 71 × 211 (2D) | 4 250 MCS | The 3D limb of CompuCell3D with an apical zone, a two-way cell-type map and density-triggered growth, plus 2D counterparts and variants without the apical zone. Import them in the web app |
| [`beltman-2007/`](projects/beltman-2007/) (7 projects) | 100³, 3500 T cells, 30 specific T cells, 150 DCs, 3000 rods | 8 600–221 000 MCS | T-cell motility and T-cell–DC contacts in a lymph node (Beltman et al. 2007): persistent T cells on a static network, DCs with dendrites, stop signals and stronger adhesion to antigen-bearing DCs. Run with the case study's runner; they also load in the web app (100³ ≤ 192³) |
| [`beltman-2007-topology/`](projects/beltman-2007-topology/) (6 projects) | 100³, 3030 T cells, 145 DCs, 3000 rods | 2 800 MCS | T-cell migration shaped by lymph node topology (Beltman et al. 2007, *J. Exp. Med.*): persistent T cells, DCs with a large surface, a static network; variants of Δt and network density. Run with the case study's runner; they also load in the web app |
| [`shirinifard-2009/`](projects/shirinifard-2009/) (2 projects) | 180³, 1 tumour cell and 1674 endothelial cells → ≈ 900–1000 live tumour cells | 30 000–75 000 MCS | A vascular tumour without and with angiogenesis (CompuCell3D's Code S1 of Shirinifard et al. 2009): oxygen and VEGF-A fields, hypoxia, necrosis, division, elastic vessels, chemotaxis. Run them with the CLI, or import the YAML together with its PIF file in the web app (180³ ≤ 192³; about a second per MCS there) |

## Web application

```bash
cd web
pnpm install
pnpm run wasm        # compile the engine to web/wasm/ (needs wasm-pack)
pnpm run dev         # http://localhost:5173/tissue-sim/
pnpm run build       # static site in web/dist/, base path /tissue-sim/
```

The engine runs in a dedicated Web Worker, so the page stays responsive during long
runs. The interface is React with [Base UI](https://base-ui.com/) components styled
like shadcn/ui, Tailwind CSS and Recharts. Application state lives in one reducer
exposed through React context; the engine object outside React turns worker events
into actions.

* **Projects.** The sidebar lists your projects, kept in the browser (local storage);
  the first visit adds the example projects. *New project* opens a form, prefilled from
  the defaults or any project, or imports a project file (`.yaml`/`.json`). A project's
  model is fixed once created, so its results stay reproducible: *Adapt…* in the
  project menu (⋯) creates a new project prefilled with its parameters. The menu also
  has *Configuration* (details, the fixed model, the YAML), *Export* and *Delete*.
* **Run.** The timeline bar has Run/Pause (Space toggles), Step (1–1000 MCS), Stop,
  Reset and Replay, the time line (log time by default) and the playback speed. Stop
  ends the run; Reset starts it again from t = 0 with the same seed.
* **Tissue view.** The lattice supports zoom, pan, fullscreen, colouring by type, cell
  or grayscale, and a boundary overlay. Projects with a morphogenesis block can also be
  coloured by the activator or SAM field. The side panel shows progress, live statistics
  (with a state digest) and the boundary fractions.
* **3D projects** (`depth` > 1, up to 192³ sites in the browser; above 128³ they run slowly). The tissue view shows
  three linked orthogonal slices: the xy slice large, with the xz and yz slices beside
  it, each placed with a slider. Switches hide cell types in every view, and colouring
  by a field works per slice. *3D* swaps the slices for a WebGL2 view of the cell
  surfaces, with outlines between cells (drag to turn, wheel to zoom). The xy slice is
  the one recorded for replay and video. The project form has depth, the boundary
  along z and the bond and proposal neighbour orders. Declared cell types appear by
  name in the legend.
* **Charts view.** Cell sorting, energy, edge boundaries, mean area and acceptance rate
  over time. For a project with the same model as a published case study (seed aside),
  the case-study curves are drawn underneath and a tile counts the samples identical
  to it: the browser run of `graner-glazier-1992` with seed 42 reproduces the case
  study's measurements exactly.
* **Replay and export.** States are recorded at whole MCS while the run advances. The
  recording thins itself to stay within memory on long runs. After a pause, stop or
  completion, scrub the time line or replay it. *Export* in the project menu downloads
  the project file, the measurements (CSV), run metadata, the lattice (PNG or JSON),
  the replay as WebM with a time caption, or everything as a zip with `project.yaml`,
  `measurements.csv`, `metadata.json` and the final state as JSON and PNG.

Set `VITE_BASE=/` to host the app at a domain root. `.github/workflows/deploy.yml`
publishes the app to GitHub Pages.

## Command-line usage

```bash
tissue-sim new my.yaml                       # a project with default parameters
tissue-sim validate my.yaml                  # check it and print a one-line summary
tissue-sim validate my.yaml --resolved       # print it with every default filled in

tissue-sim run projects/quick-demo.yaml                       # → results/quick-demo-seed7/
tissue-sim run projects/graner-glazier-1992.yaml --seed 43 --output results/gg-43
tissue-sim sweep projects/graner-glazier-1992.yaml --seeds 42,43,44,45,46   # → results/graner-glazier-1992-sweep/

tissue-sim figures results/gg-43             # regenerate fits and figures from saved outputs
tissue-sim summarize results/graner-glazier-1992-sweep
tissue-sim summarize results/graner-glazier-1992-sweep --analysis other.yaml   # re-analyse with another project's `analysis`

tissue-sim export results/cube-seed42                         # every snapshot → .vti (ParaView)
tissue-sim export results/cube-seed42/snapshots/t01000_raw.tsnap --format pif --output start.pif
```

`validate`, `run` and `sweep` accept overrides that are applied on top of the
project: `--name`, `--width`, `--height`, `--seed`, `--temperature`, `--lambda`,
`--target-area`, `--cells`, `--dark-fraction`, `--equilibration-mcs`, `--mcs`
(run length), `--annealing-mcs`, `--samples-per-decade`, `--sample-interval`,
`--snapshots 0,1,100`, `--neighborhood` and `--boundary`. The run directory records
the project as it was actually run.

Each run directory contains:

| File | Content |
|---|---|
| `project.yaml` | The complete project as run, overrides included. Rerun it with `tissue-sim run` |
| `metadata.json` | Version, git commit, project name and reference, seed, conventions, the lattice (dimension, per-axis boundary conditions, neighbour orders, lookup, initial condition), final-state digest, timings |
| `measurements_raw.csv`, `measurements_annealed.csv` | Every observable at every sample time |
| `snapshots/tNNNNN_{raw,annealed}.{json,png}` | Lattices at the snapshot times. 3D runs write `.tsnap` (binary: a JSON header line and little-endian `u32` ids), and the PNG shows the middle xy layer |
| `snapshots/tNNNNN_{raw,annealed}_{xz,yz}.png`, `figures/slices.svg`, `figures/projections.svg` | 3D runs: middle slices, and each type alone seen along z (deeper sites paler) |
| `figures/cross_sections.svg` | 3D morphogenesis runs: four slices perpendicular to the growth axis |
| `initial.pif` | The PIF initial condition, when the project starts from one |
| `fits.json` | Logarithmic fits with slope, R² and n (only when the project has `analysis.log_fits`) |
| `figures/snapshots*.svg`, `boundaries_internal*.svg`, `boundaries_edge*.svg` | Snapshot panel and boundary-fraction plots |
| `morphogenesis.csv` | Domain length, density, divisions, differentiations, activator range, SAM and haptotaxis energy at every sample time (morphogenesis projects only) |
| `snapshots/tNNNNN_{activator,sam}.png`, `figures/morphogenesis.svg` | The fields at the snapshot times, and a panel of cells, SAM and activator (morphogenesis projects only) |

A sweep writes one such directory per seed (`seed-42/`, …) plus `summary.csv`,
`summary.json` and the per-seed boundary plots. The summary lists the fits and the
boundary fractions at the `analysis.summary_mcs` times, each snapped to the nearest
sample time (default: every decade and the end of the run). A 10 000-MCS run of the 1024-cell
project takes about 4 minutes on an Apple M3 Pro; see
[docs/performance.md](docs/performance.md).

## Testing

```bash
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace                         # unit, numerical, invariant, determinism, project and CLI tests
wasm-pack test --node crates/tissue-sim-wasm   # WASM tests, incl. the native-vs-WASM fixture
cargo bench -p tissue-sim-core                 # Criterion benchmarks

cd web
pnpm run typecheck && pnpm run lint && pnpm run test   # Vitest
pnpm run build && pnpm exec playwright install chromium && pnpm run test:e2e   # browser tests on the real WASM build
```

GitHub Actions runs all of these ([.github/workflows/ci.yml](.github/workflows/ci.yml)).

## Case study: Graner & Glazier (1992)

[`projects/graner-glazier-1992.yaml`](projects/graner-glazier-1992.yaml) runs the
published model. The [case study](docs/case-studies/graner-glazier-1992/) reports the
results over seeds 42–46: the logarithmic sorting fits give R² ≥ 0.982 in all 15 fits,
against R² > 0.97 in the article, and the edge fractions match. Two quantitative
differences remain open, and the case study documents them rather than tuning them away.

## Case study: Glazier & Graner (1993)

J. A. Glazier & F. Graner, *Phys. Rev. E* 47, 2128 (1993) simulate 14 experiments with
the same model by changing the contact energies, T, λ or the initial condition. The
[case study](docs/case-studies/glazier-graner-1993/) lists them
([experiments.md](docs/case-studies/glazier-graner-1993/experiments.md)), runs all of
them from the projects in
[`projects/glazier-graner-1993/`](projects/glazier-graner-1993/), all from one shared
initial pattern as in the article, and compares the results
([reproduction.md](docs/case-studies/glazier-graner-1993/reproduction.md)). The
checkerboard, cell sorting (with its temperature and λ series), engulfment, position
reversal, partial sorting and dispersal reproduce the article. The exceptions: the
initial aggregate rounds more slowly, sorting at T = 80 loses cells too slowly, and the
cavity of Fig. 28 needs a vacancy-nucleation rate that the article does not give.

## Case study: Izaguirre et al. (2004)

[`projects/izaguirre-2004/izaguirre-2004-limb.yaml`](projects/izaguirre-2004/izaguirre-2004-limb.yaml)
applies the CompuCell model to the skeletal pattern of the avian limb, with the
published CPM, SAM, haptotaxis and reaction–diffusion parameters. The
[case study](docs/case-studies/izaguirre-2004/) runs seeds 1–4: as in the article, the
number of skeletal elements increases from the middle third (2) to the distal third
(3–4), set by γ. The single proximal element (humerus) does not form; linear stability
analysis shows that the published parameters do not select it, and the article's
differentiation threshold (0.75) lies below the steady state, so the case study uses
1.27. Both points are documented rather than tuned away.

## Case study: Cickovski et al. (2005)

[`projects/cickovski-2005/`](projects/cickovski-2005/) holds the 3D avian limb of the
CompuCell3D paper on the 71 × 36 × 211 lattice of its benchmark, a 2D counterpart, and
variants of both without the apical zone. The paper gives the mechanisms but few
numbers; the [case study](docs/case-studies/cickovski-2005/) lists what it gives, what
was chosen, and one inconsistency (its cell count does not fit its lattice). It tests
the paper's Fig. 7 claim with a measured connectivity observable. In 3D the
non-condensing zone stays connected with or without the apical zone (3 seeds each), as
the paper says. In 2D without the apical zone the condensations split the growing tip
(14 of 50 late samples over 5 seeds, against none with it); the zone as a whole stays
connected. The 4,250 MCS 3D run takes 216 s on one core; the paper reports 7 h on 2005
hardware.

## Case study: Shirinifard et al. (2009)

[`projects/shirinifard-2009/`](projects/shirinifard-2009/) converts the CompuCell3D
model published with the paper (Code S1) value by value, with the CompuCell3D semantics
read in its source. The [case study](docs/case-studies/shirinifard-2009/) reproduces
stage A, the tumour without angiogenesis: exponential growth for 10 days, then a
plateau at about 900 live cells and 200 µm across, with a hypoxic core, necrosis and a
viable rim towards the vessels; the onsets come a day later than in the paper, and the
vessels do not rupture. The host tissue's oxygen uptake is set by the paper's rule
(20 mmHg on average), not Code S1's value. In stage B the paper's switch activates
neovascular cells hours after hypoxia, but Code S1's contact limits stop them from
growing: the vessel walls compact here to twice the shared surface of the initial
state, for reasons not found. With the limits scaled by that factor (a documented
sensitivity run), sprouts, a peri-tumour network and a cylindrical tumour follow as in
the paper up to day 25–30, after which the neovascular cells overgrow. A 75-day run
takes 12 h on one core; the paper reports 7 days.

## Case study: Beltman et al. (2007)

[`projects/beltman-2007/`](projects/beltman-2007/) models a 100 µm cube of lymph node
from the paper's description (its code was not published): 3530 T cells that move
persistently, 150 dendritic cells with dendrites, and 3000 frozen rods of reticular
network. The [case study](docs/case-studies/beltman-2007/) reproduces the T cells'
motility (9.4 µm/min against 10.1, turning angle 27° against 29°) and their brief
contacts with dendritic cells without antigen. It also reproduces the paper's main
result: neither a stop signal nor strong adhesion alone makes contacts with
antigen-bearing cells last, and the two together do. As in the paper's Fig. 4, shown
next to its traced curves, slow dendrite retraction lengthens the contacts, and a
longer observation window shortens the measured contacts. Four readings of open
details were found by tracing deviations to their cause: persistence on retractions
too, stop signals at the 20-s updates, stopped cells not pulled along by their
neighbours, and protection of only the face neighbours of a dendrite. Three deviations
remain open: stronger adhesion lengthens the first-hour contacts less than in the
paper, some contacts last a day or more (mean 131 min against 80 over 2.5 days), and
intercontact times are shorter (10 min against 38). A 2.5-day run takes 9 h on one core.

## Case study: Beltman et al. (2007), lymph node topology

[`projects/beltman-2007-topology/`](projects/beltman-2007-topology/) models the
companion *J. Exp. Med.* paper with the same engine blocks. It has 3030 persistent T
cells, 145 DCs with a large target surface and 3000 frozen rods, and no dendrites or
antigen. The [case study](docs/case-studies/beltman-2007-topology/) reproduces a
random walk with a realistic motility coefficient at Δt = 15–20 s (55–65 µm²/min,
persistence time ~2 min). It also reproduces small, short-lived T-cell streams that
become global without the network, and contacts with DCs of the paper's duration
(1.45 min against 1.3). Scanning rates match the paper's Fig. 4B–C, and velocity
fluctuations show no periodicity in long series. Table I's J_DC,T is corrected from
its surface tension. Two deviations remain open: short update times slow the cells
less than in the paper, and global streams in sparse networks are weaker. The 24
runs take about 30 min on four cores.

## Known limitations

* At most 15 cell types plus medium.
* The web app runs 3D lattices of at most 192³ sites (above 128³, slowly: the 180³
  Shirinifard project takes about a second per MCS), records only the xy slice on
  screen for replay and video, and its 3D view shows the live state, not the replay.
  A PIF initial condition is imported together with its project file and kept in the
  browser (IndexedDB).
* The morphogenesis fields are not stored in the web app's replay recording; a replay
  shows cell colours only.
* Bitwise reproducibility holds within a version, not across versions that change the
  RNG consumption or the floating-point order. The determinism fixture makes any such
  change explicit.
* The web app keeps its replay recording in memory (at most 1500 frames or about
  192 MB, thinned evenly). Video export needs a browser with `MediaRecorder` WebM
  support (Chrome, Edge, Firefox).

## Roadmap

These are possible future extensions:

* perimeter and connectivity constraints
* other reaction–diffusion systems
* side-by-side comparison of runs

Proliferation, differentiation, haptotaxis on a secreted extracellular matrix and
reaction–diffusion fields are available through the morphogenesis block. Cell death,
diffusing fields with secretion and uptake, growth and division read from the fields,
elastic links and chemotaxis are available through the blocks of §13–16 of the model
([plan](docs/plans/cell-death-and-tumour-growth.md)). Persistent motility with a
polarity, stop signals, frozen cells and dendrites are available through the blocks of
§17 ([plan](docs/plans/t-cell-dc-interactions.md)).

## Documentation

* [Mathematical model](docs/mathematical-model.md)
* [Numerical methods, RNG contract, boundary estimator](docs/numerical-methods.md)
* [Architecture, project format, WASM interface, worker protocol](docs/architecture.md)
* [Reproducibility protocol](docs/reproducibility.md)
* [Performance measurements](docs/performance.md)
* [Case study: Graner & Glazier (1992)](docs/case-studies/graner-glazier-1992/)
* [Case study: Glazier & Graner (1993)](docs/case-studies/glazier-graner-1993/)
* [CompuCell (Izaguirre et al. 2004) and TissueSim](docs/compucell-comparison.md)
* [Case study: Izaguirre et al. (2004)](docs/case-studies/izaguirre-2004/)
* [Case study: Cickovski et al. (2005), the 3D limb](docs/case-studies/cickovski-2005/)
* [Case study: Shirinifard et al. (2009), a vascular tumour](docs/case-studies/shirinifard-2009/)
* [Case study: Beltman et al. (2007), T cells and dendritic cells](docs/case-studies/beltman-2007/)
* [Case study: Beltman et al. (2007), lymph node topology and T-cell migration](docs/case-studies/beltman-2007-topology/)

## License

MIT. See [LICENSE](LICENSE).
