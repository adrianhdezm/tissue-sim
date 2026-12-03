# TissueSim

TissueSim is a reproducible simulation environment for Cellular Potts (extended
large-Q Potts) models of biological tissue. The engine is written in Rust and runs
natively as a command-line tool and in the browser as WebAssembly in a Web Worker.

A simulation is described by a **project file**: a small YAML document with the
lattice, the physics, the initial condition, the run protocol and optional analysis.
Open a project in the browser, start, pause, continue or stop it, replay the run and
export it as a video. Or run it from the command line to get measurements, snapshots
and figures. The same project and seed give the same trajectory, bit for bit, in both.

The current model has two cell types with different adhesion (dark and light) in a
medium. Starting from a random mixture, they sort out. One of the example projects uses
the parameters of **F. Graner & J. A. Glazier, *Phys. Rev. Lett.* 69, 2013 (1992)**,
and the [case study](docs/case-studies/graner-glazier-1992/reproduction.md) compares
its results with the article.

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
web/                     Vite + TypeScript simulation environment (worker, canvas, replay, Plotly)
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
`analysis` is off unless given. `tissue-sim new my.yaml` writes the defaults, and
`tissue-sim validate my.yaml --resolved` prints a project with every default filled in.
Optional `reference` and `description` fields document where the parameters come from.

The examples in [`projects/`](projects):

| Project | Lattice, cells | Length | Purpose |
|---|---|---|---|
| [`quick-demo.yaml`](projects/quick-demo.yaml) | 120², 144 | 2 000 MCS | Sorting in a few seconds; the default in the web app |
| [`graner-glazier-1992-400-cells.yaml`](projects/graner-glazier-1992-400-cells.yaml) | 200², 400 | 10 000 MCS | The published parameters on a smaller aggregate |
| [`graner-glazier-1992.yaml`](projects/graner-glazier-1992.yaml) | 300², 1024 | 10 000 MCS | The published parameters; every value is marked as published or chosen |

## Web application

```bash
cd web
pnpm install
pnpm run wasm        # compile the engine to web/wasm/ (needs wasm-pack)
pnpm run dev         # http://localhost:5173/tissue-sim/
pnpm run build       # static site in web/dist/, base path /tissue-sim/
```

The engine runs in a dedicated Web Worker, so the page stays responsive during long
runs. The app has four parts:

* **Project.** Use New, Open… (or drop a `.yaml`/`.json` file on the page), the examples
  menu and Save (downloads the YAML). The title shows the project name and marks
  unsaved changes.
* **Parameters.** An editor for every project field. Temperature, λ, the target area
  and the run length apply live. Other changes take effect on *Apply & reset*.
* **Run.** The controls are Start, Pause, Continue (Space toggles), Stop, Step *n*
  MCS and Reset. Stop ends the run, and the next Start re-initialises from the same
  seed. The lattice view supports zoom, pan, fullscreen, colouring by type, cell or
  grayscale, and a boundary overlay. Live statistics include a state digest.
* **Replay and export.** States are recorded at whole MCS while the run advances. The
  recording thins itself to stay within memory on long runs. After a pause, stop or
  completion, scrub the timeline or replay it at 10/30/60 fps. *Export video* encodes
  the recording as WebM with a time caption. *Export results* downloads a zip with
  `project.yaml`, `measurements.csv`, `metadata.json` and the final state as JSON and
  PNG. The plots (H, internal and edge boundary fractions, mean area, acceptance rate)
  and the lattice also export individually.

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
| `metadata.json` | Version, git commit, project name and reference, seed, conventions, final-state digest, timings |
| `measurements_raw.csv`, `measurements_annealed.csv` | Every observable at every sample time |
| `snapshots/tNNNNN_{raw,annealed}.{json,png}` | Lattices at the snapshot times |
| `fits.json` | Logarithmic fits with slope, R² and n (only when the project has `analysis.log_fits`) |
| `figures/snapshots*.svg`, `boundaries_internal*.svg`, `boundaries_edge*.svg` | Snapshot panel and boundary-fraction plots |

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

## Known limitations

* Two cell types (dark and light) plus medium. The adhesion matrix is 3 × 3.
* Bitwise reproducibility holds within a version, not across versions that change the
  RNG consumption or the floating-point order. The determinism fixture makes any such
  change explicit.
* The web app keeps its replay recording in memory (at most 1500 frames or about
  192 MB, thinned evenly). Video export needs a browser with `MediaRecorder` WebM
  support (Chrome, Edge, Firefox).

## Roadmap

These are possible future extensions:

* more cell types
* proliferation and death
* differentiation
* motility and chemotaxis
* perimeter and connectivity constraints
* polarity
* extracellular matrix
* reaction–diffusion fields
* 3D lattices
* side-by-side comparison of runs

## Documentation

* [Mathematical model](docs/mathematical-model.md)
* [Numerical methods, RNG contract, boundary estimator](docs/numerical-methods.md)
* [Architecture, project format, WASM interface, worker protocol](docs/architecture.md)
* [Reproducibility protocol](docs/reproducibility.md)
* [Performance measurements](docs/performance.md)
* [Case study: Graner & Glazier (1992)](docs/case-studies/graner-glazier-1992/)

## License

MIT. See [LICENSE](LICENSE).
