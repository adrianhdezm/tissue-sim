# TissueSim

TissueSim is a reproducible Cellular Potts Model simulator for biological tissues. The
engine is written in Rust and runs both natively (as a CLI) and in the browser
(WebAssembly in a Web Worker).

Version 0.1.0 reproduces the cell-sorting simulation of **F. Graner & J. A. Glazier,
*Phys. Rev. Lett.* 69, 2013 (1992)**, [doi:10.1103/PhysRevLett.69.2013](https://doi.org/10.1103/PhysRevLett.69.2013).
It is a stochastic extended large-Q Potts simulation in which two cell types with
different adhesion sort out from a random mixture.

![Figure 1 reproduction, seed 42](experiments/graner-glazier-1992/figures/figure1_seed42.svg)

## Why

Differential adhesion is the textbook explanation for why mixed embryonic cells
re-segregate into coherent tissues. Graner & Glazier showed that a lattice model with
cell areas and type-dependent surface energies reproduces sorting, including its
logarithmic coarsening and a slow, boundary-independent late phase. TissueSim implements
that model exactly as published. Every choice the paper leaves open is documented. Each
result can be regenerated from a saved configuration and seed, and the same engine is
available interactively in a browser.

## Highlights

* **A faithful model.** It uses the Hamiltonian of eq. (2), the Moore neighbourhood,
  Metropolis dynamics including the paper's T = 0 rule (P = ½ at ΔH = 0),
  1 MCS = 16 × sites, 400-MCS homotypic equilibration and 2-MCS annealing before every
  measurement.
* **Verified numerics.** Local ΔH agrees with a full Hamiltonian recomputation on random
  states, energy accounting is exact over thousands of moves, and invariants hold
  through long runs.
- **Bit-identical native and WebAssembly trajectories.** A shared fixture is checked in
  both builds, and the full reference preset gives the same digest in Chrome and natively.
* **Honest reproduction.** The logarithmic sorting fits give R² ≥ 0.982 in all 15 fits
  (5 seeds × 3 series), against the paper's R² > 0.97. Fig. 2(b) matches
  quantitatively. Two discrepancies remain open and are documented rather than tuned
  away; see the [reproduction report](experiments/graner-glazier-1992/reproduction.md).

## Repository layout

```
crates/tissue-sim-core   physics engine (no browser or CLI dependencies)
crates/tissue-sim-cli    `tissue-sim` binary: run, reproduce, sweep, figures, summarize, preset
crates/tissue-sim-wasm   thin wasm-bindgen layer
web/                     Vite + TypeScript dashboard (worker, canvas, Plotly)
experiments/             experiment definitions and curated reproduction results
docs/                    model, numerics, architecture, reproducibility, performance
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

## Command-line usage

```bash
tissue-sim --help
tissue-sim preset                                    # list presets
tissue-sim preset graner-glazier-1992 > my.json      # print a preset as editable JSON

tissue-sim reproduce --experiment graner-glazier-1992 --seed 42 --output results/run-001
tissue-sim run --config experiments/graner-glazier-1992/config.json --output results/run-002
tissue-sim sweep --experiment graner-glazier-1992 --seeds 42,43,44,45,46 --output results/sweep-001

tissue-sim figures --run results/run-001      # regenerate fits and figures from saved outputs
tissue-sim summarize --sweep results/sweep-001
```

Any configuration value can be overridden on the command line. The options include
`--width`, `--height`, `--seed`, `--temperature`, `--lambda`, `--target-area`,
`--cells`, `--dark-fraction`, `--equilibration-mcs`, `--mcs` (duration),
`--annealing-mcs`, `--samples-per-decade`, `--sample-interval`, `--snapshots 0,1,100`,
`--neighborhood` and `--boundary`.

Each run directory contains:

| File | Content |
|---|---|
| `config.json` | The full resolved configuration (rerun with `tissue-sim run --config`) |
| `metadata.json` | Version, git commit, seed, reproduction/exploration mode, deviations, conventions, final state digest, timings |
| `measurements_raw.csv`, `measurements_annealed.csv` | Every observable at every sample time |
| `snapshots/tNNNNN_{raw,annealed}.{json,png}` | Lattices at the Fig. 1 times |
| `fits.json` | Logarithmic fits of Fig. 2(a) with R² and n |
| `figures/figure1*.svg`, `figure2a*.svg`, `figure2b*.svg` | The reproduction figures |

A 10 000-MCS reference run (1024 cells, 300 × 300) takes about 4 minutes on an Apple
M3 Pro. See [docs/performance.md](docs/performance.md).

## Web application

```bash
cd web
pnpm install
pnpm run wasm        # compile the engine to web/wasm/ (needs wasm-pack)
pnpm run dev         # http://localhost:5173/tissue-sim/
pnpm run build       # static site in web/dist/, base path /tissue-sim/
```

The dashboard runs the Rust engine in a dedicated Web Worker. It provides:

* play, pause, step and reset controls
* zoom, pan and fullscreen
* paper/type/individual-cell colouring and an optional cell-boundary overlay
* live statistics, including a state digest for checking reproducibility
* plots of H, Fig. 2(a), Fig. 2(b), mean area and acceptance rate, on log or linear
  time axes
* exports to CSV, run metadata, PNG and snapshot JSON

**Reproduction mode** locks the published parameters. **Exploration mode** unlocks
them, and both the UI and the exported metadata state that the run is not a
reproduction. Set `VITE_BASE=/` to host the app at a domain root.
`.github/workflows/deploy.yml` publishes the app to GitHub Pages.

## Configuration example

```json
{
  "name": "graner-glazier-1992",
  "simulation": {
    "width": 300, "height": 300, "boundary_condition": "periodic", "neighborhood": "moore",
    "seed": 42, "temperature": 10.0, "lambda_area": 1.0, "target_cell_area": 40,
    "adhesion_matrix": [[0, 16, 16], [16, 2, 11], [16, 11, 14]],
    "attempts_per_site_per_mcs": 16,
    "initialization": { "cell_count": 1024, "dark_fraction": 0.5, "equilibration_mcs": 400,
                        "equilibration_cell_type": "dark", "size_jitter": 0.25 }
  },
  "protocol": { "simulation_mcs": 10000, "annealing_mcs": 2,
                "snapshot_mcs": [0, 1, 100, 1000, 4000, 10000],
                "samples_per_decade": 20, "sample_interval_mcs": 0, "fit_range_mcs": [5, 4000] }
}
```

The adhesion matrix is indexed medium, dark, light. Unknown fields are rejected. The
full file is [experiments/graner-glazier-1992/config.json](experiments/graner-glazier-1992/config.json).

## Testing

```bash
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace                         # unit, numerical, invariant, determinism, CLI tests
wasm-pack test --node crates/tissue-sim-wasm   # WASM tests, incl. the native-vs-WASM fixture
cargo bench -p tissue-sim-core                 # Criterion benchmarks

cd web
pnpm run typecheck && pnpm run lint && pnpm run test   # Vitest
pnpm run build && pnpm exec playwright install chromium && pnpm run test:e2e   # browser tests on the real WASM build
```

GitHub Actions runs all of these ([.github/workflows/ci.yml](.github/workflows/ci.yml)).

## Reproduction results

Annealed statistics, 1024 cells, mean ± sd over seeds 42–46. Details are in the
[reproduction report](experiments/graner-glazier-1992/reproduction.md).

| Fig. 2(a) log fit over 5–4000 MCS | slope / decade | R² (min) |
|---|---|---|
| dark–light | −0.117 ± 0.005 | 0.984 |
| dark–dark | +0.061 ± 0.003 | 0.982 |
| light–light | +0.056 ± 0.003 | 0.986 |

* **Reproduced.** Rapid early clustering, merging of dark clusters, a light monolayer at
  the medium by about 300 MCS (dark–medium fraction 0.025 → 0.002), a single dark
  cluster surrounded by light cells, slow rounding and seed-dependent partial sorting.
  Edge fractions match Fig. 2(b) (light–medium ≈ 0.059 at 10⁴ MCS against ≈ 0.06 in the
  paper).
* **Discrepancies.** The dark–dark fraction is about 0.06–0.10 below the published
  curve (0.47 against ≈ 0.57 at 10⁴ MCS). The late heterotypic fraction is higher
  (0.076 against ≈ 0.03). The boundary estimator and the cell composition were
  investigated and ruled out as single explanations.

## Known limitations

* The paper does not state its cell count, lattice size, boundary conditions, dark
  fraction, proposal distribution or boundary-length estimator. TissueSim's choices are
  documented in [docs/mathematical-model.md](docs/mathematical-model.md).
* The quantitative discrepancies above are unresolved.
* Bitwise reproducibility holds within a version, not across versions that change the
  RNG consumption or the floating-point order. The determinism fixture makes any such
  change explicit.
* The web app copies the lattice (360 KB for 300²) for every frame. Frames are capped
  at 30/s, so this is not a bottleneck.

## Roadmap

These are possible future extensions, none of which is implemented in 0.1.0:

* additional cell types
* proliferation and death
* differentiation
* motility and chemotaxis
* perimeter and connectivity constraints
* polarity
* extracellular matrix
* reaction–diffusion fields
* 3D lattices

## Documentation

* [Mathematical model and provenance of each choice](docs/mathematical-model.md)
* [Numerical methods, RNG contract, boundary estimator](docs/numerical-methods.md)
* [Architecture, WASM interface, worker protocol](docs/architecture.md)
* [Reproducibility protocol](docs/reproducibility.md)
* [Performance measurements](docs/performance.md)

## License

MIT. See [LICENSE](LICENSE).
