# Architecture

```
tissue-sim-core  ──►  tissue-sim-cli   (native: experiments, sweeps, figures)
      │
      └────────────►  tissue-sim-wasm  ──►  web/ (Web Worker → main thread UI)
```

All of the physics lives in `tissue-sim-core`. The CLI, the WASM bindings and the web
app contain no Monte Carlo or energy code. The web app renders and plots values it
receives from the engine.

## `crates/tissue-sim-core`

The core is platform-independent. Its only dependencies are `rand_chacha`, `libm`,
`serde`, `serde_json` and `thiserror`.

| Module | Responsibility |
|---|---|
| `cell` | `CellId` (the reserved medium id 0), `CellType` (matrix index), `Cells` (dense types, areas and target areas) |
| `lattice` | Row-major `Vec<CellId>` and index/coordinate conversion. Read-only outside the crate |
| `neighborhood` | Moore and von Neumann offsets, periodic and non-periodic edges, the shared neighbour table |
| `hamiltonian` | `AdhesionMatrix` (symmetry is validated), full H and the local ΔH |
| `monte_carlo` | RNG helpers, the acceptance rule, a single attempt (`State::attempt`) |
| `initialization` | Square tiling, homotypic equilibration (`Initializer`, which can run in batches), random typing |
| `simulation` | The public `Simulation`: running, time, annealed copies, invariants, state hash |
| `measurements` | Observables, the Crofton boundary estimator, CSV columns |
| `snapshot` | A serialisable lattice state |
| `analysis` | Logarithmic fits and statistics across seeds |
| `config` | `SimulationConfig`, `ProtocolConfig`, `ExperimentConfig`, validation, presets |

### Invariants and encapsulation

* Fields of `Simulation`, `Lattice` and `Cells` are private. The only way to mutate the
  lattice is through the dynamics, which updates the areas in the same step.
* `verify_invariants()` checks the site count, that ids are valid, that areas match a
  recount, that the medium type sits only at id 0, that energies are finite, and that
  accepted ≤ attempted.
* Every configuration is validated before any state is built. `reset` leaves the old
  state untouched if the new configuration is invalid.

### Public API (abridged)

```rust
let mut sim = Simulation::new(config)?;          // tiling + equilibration + typing
sim.attempt_update();                            // one attempt → AttemptOutcome
sim.run_attempts(n); sim.step(); sim.run(mcs); sim.run_until_mcs(t);
sim.set_temperature(t)?; sim.set_lambda_area(l)?; sim.reset(config)?;
let m: Measurements = sim.measurements();
let s: SimulationSnapshot = sim.snapshot();
let paper_view = sim.annealed(2);                // isolated T = 0 copy
let mut init = Initializer::new(config)?;        // incremental equilibration
while !init.advance(batch) {}  let sim = init.finish();
```

### Extension points (not implemented)

* **New cell types:** add an enum variant, increase `CellType::COUNT` and extend the
  matrix.
* **New energy terms** (perimeter, chemotaxis, …): add a term to `hamiltonian` and to
  `State::delta_energy`.
* **Constraints on attempts** (connectivity): add a check in `State::attempt`.
* **Proliferation or death:** `Cells` is already dense and grows by push, and
  disappearance is already tracked.

None of these exist yet, and no generic abstraction was added for them.

## `crates/tissue-sim-cli`

| File | Responsibility |
|---|---|
| `main.rs` | clap commands (`run`, `reproduce`, `sweep`, `figures`, `summarize`, `preset`) and parameter overrides |
| `commands.rs` | The experiment protocol loop, labelling runs as reproduction or exploration, sweeps on threads, summaries |
| `export.rs` | JSON, CSV tables, PNG rendering of snapshots |
| `figures.rs` | Self-contained SVG figures (log-time plots and the panel grid) |

Independent seeds run in parallel threads. Each simulation stays sequential, which keeps
the reference dynamics.

## `crates/tissue-sim-wasm`

A thin `wasm-bindgen` class `TissueSimulation`. It validates every number that crosses
the boundary (non-negative integers ≤ 2⁵³−1 for counts) and returns the lattice as a
**copied** `Uint32Array`. Callers therefore never hold views into WebAssembly memory
that a memory growth could invalidate. Measurements are returned as plain objects.
Initialisation advances in batches (`advanceInitialization`), so the 400-MCS
equilibration never blocks the worker for long.

| JS method | Core call |
|---|---|
| `new TissueSimulation(json)` / `reset(json)` | `Initializer::new` |
| `advanceInitialization(n)` | `Initializer::advance` / `finish` |
| `runAttempts(n)`, `step(mcs)`, `runUntilMcs(t)` | `run_attempts`, `run_until_mcs` |
| `getLattice()`, `getCellTypes()` | `copy_lattice_into`, `cell_type_codes` |
| `getMeasurements()`, `annealedState(m)` | `measurements`, `annealed(m)` |
| `setTemperature`, `setAreaConstraint` | `set_temperature`, `set_lambda_area` |
| `stateHash()` | `state_hash` |
| `free()` (generated) | drop |

## `web/`

```
main thread                                   worker (simulation.worker.ts)
───────────                                   ─────────────────────────────
ui/parameters.ts  ── INITIALIZE/RESET ──►     SimulationRunner (runner.ts)
ui/controls.ts    ── PLAY/PAUSE/STEP ──►        └─ WASM TissueSimulation
controller.ts     ── UPDATE_PARAMETERS ─►
                  ── REQUEST_SNAPSHOT/EXPORT_DATA ─►
                  ◄── PRESETS/READY/STATUS/PROGRESS
renderer.ts       ◄── FRAME (transferred Uint32Array)  ── FRAME_ACK ──►
plots.ts, stats   ◄── MEASUREMENTS (at protocol sample times)
                  ◄── COMPLETED / SNAPSHOT / EXPORT / ERROR
```

* **Bounded batches.** Each worker tick runs about 24 ms of engine work, with the batch
  size learned from measured throughput. It then yields with `setTimeout`, so PAUSE,
  RESET and parameter messages are handled within about one tick.
* **Exact sampling.** Batches stop at the next protocol sample time, so measurements are
  taken exactly at t = 0, 1, …, round(10^(k/20)), as in the CLI.
* **Backpressure.** At most one FRAME is in flight. The main thread acknowledges a frame
  after the next animation frame. Frames are additionally limited to 30/s, and the raw
  measurements attached to frames to 4/s.
* **Speed limit.** An optional cap on MCS per second. It changes pacing only, never the
  dynamics.
* **Modes.** In reproduction mode the published parameters are locked to the preset.
  Exploration mode unlocks them, and the UI names every published value that differs
  from the paper. The presets come from Rust (`presetNames`, `presetJson`).

The main thread never runs Monte Carlo work. The scheduling logic (`runner.ts`) is
tested with a fake engine in Vitest. Playwright tests drive the real WASM build.
