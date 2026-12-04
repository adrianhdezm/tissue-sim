# Architecture

```
tissue-sim-core  ──►  tissue-sim-cli   (native: runs, sweeps, figures)
      │
      └────────────►  tissue-sim-wasm  ──►  web/ (Web Worker → main thread UI)
```

All of the physics lives in `tissue-sim-core`. The CLI, the WASM bindings and the web
app contain no Monte Carlo or energy code. The web app renders and plots values it
receives from the engine.

## `crates/tissue-sim-core`

The core is platform-independent. Its only dependencies are `rand_chacha`, `libm`,
`serde`, `serde_json`, `serde_yaml_ng` and `thiserror`.

| Module | Responsibility |
|---|---|
| `cell` | `CellId` (the reserved medium id 0), `CellType` (matrix index), `Cells` (dense types, areas and target areas) |
| `lattice` | Row-major `Vec<CellId>` and index/coordinate conversion. Read-only outside the crate |
| `neighborhood` | Moore and von Neumann offsets, periodic and non-periodic edges, the shared neighbour table |
| `hamiltonian` | `AdhesionMatrix` (symmetry is validated), full H and the local ΔH |
| `monte_carlo` | RNG helpers, the acceptance rule, a single attempt (`State::attempt`, and `attempt_with` over a `Coupling`) |
| `initialization` | Square (or `region`) tiling, homotypic equilibration (`Initializer`, which can run in batches), random typing |
| `simulation` | The public `Simulation`: running, time, annealed copies, invariants, state hash |
| `measurements` | Observables, the Crofton boundary estimator, CSV columns |
| `snapshot` | A serialisable lattice state |
| `analysis` | Logarithmic fits and statistics across seeds |
| `config` | `SimulationConfig`, `InitializationConfig`, `ProtocolConfig`: defaults and validation |
| `project` | `Project` (name, description, reference, simulation, protocol, `analysis`): the YAML/JSON project format |
| `morphogenesis` | The optional CompuCell sub-models (Izaguirre et al. 2004): configuration and validation, the growing domain, SAM, haptotaxis, differentiation, growth and division, and their measurements |
| `reaction_diffusion` | (private) The Schnakenberg solver on a coarse grid: integrated rows, forward Euler, bilinear sampling |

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
let annealed = sim.annealed(2);                  // isolated T = 0 copy
let mut init = Initializer::new(config)?;        // incremental equilibration
while !init.advance(batch) {}  let sim = init.finish();
```

### The project format

A project is the unit that the CLI runs and the web app opens and saves:

```rust
let project = Project::from_yaml(&text)?;        // also from_json; validates
let sim = Simulation::new(project.simulation.clone())?;
let times = project.protocol.sample_times();
let yaml = project.to_yaml();                    // commented header, readable layout
```

* `version` (currently 1) guards the format. A file from a newer version is refused
  rather than misread.
* Every struct uses `#[serde(default, deny_unknown_fields)]`. Omitted fields take
  the documented defaults, and misspelt fields are errors.
* Options added after the first release (per-type target areas, `medium_nucleation_probability`,
  the equilibration overrides, `typing` and `light_side`, `initialization.region` and the
  `morphogenesis` block) are omitted from the YAML while unset, so older projects are
  written, and run, exactly as before.
* `analysis` holds post-processing that does not affect the trajectory: `log_fits`
  (fit window and columns) and `summary_mcs` (the times reported by sweep summaries).
  It is omitted from the YAML when empty. Because it never changes a run,
  `tissue-sim summarize --analysis` can apply another project's analysis to saved runs.
* `to_yaml` is a small dedicated writer rather than a generic serialiser. It keeps
  numeric lists on one line and the adhesion matrix as one row per line. The output
  parses back to an identical project, which a test checks.
* `slug()` turns the name into a file-system-friendly stem for output directories and
  downloads. The web app applies the same rule.

### The coupling of the dynamics to other models

`State::attempt_with<C: Coupling>` runs one Monte Carlo attempt with two hooks: an
admissibility test of the target site (`allows`) and an extra term of ΔH (`delta`).
`Coupling::ACTIVE` is a compile-time constant. Plain projects use `Uncoupled`
(`ACTIVE = false`), for which the compiler removes both hooks, so their attempts are the
code of 0.1.0 and their trajectories are bitwise unchanged (the determinism fixture
checks it). `Morphogenesis::coupling()` returns a `DomainCoupling`: refused copies beyond
the domain tip, and the haptotaxis term −(μ_new − μ_old)·SAM.

`Simulation::run_attempts` keeps the plain path as it was. With a morphogenesis block it
cuts batches at whole MCS and runs the biology step there (`Morphogenesis::step`), so a
run gives the same trajectory however it is split into calls. The biology mutates the
lattice and the cells only through crate-private methods (`Cells::add_cell`,
`set_target_area`, `set_type`), and `verify_invariants()` also checks the morphogenesis
state (growth bookkeeping in step with the cell list, cells only inside the domain,
finite fields).

### Extension points (not implemented)

* **New cell types:** add an enum variant, increase `CellType::COUNT` and extend the
  matrix (and `TypeValues`).
* **New energy terms** (perimeter, chemotaxis to a diffusing field, …): add a term to
  `hamiltonian` and to `State::delta_energy`, or a field to a `Coupling`.
* **Constraints on attempts** (connectivity): add a check in `State::attempt`, or in
  `Coupling::allows`.

## `crates/tissue-sim-cli`

| File | Responsibility |
|---|---|
| `main.rs` | clap commands (`new`, `validate`, `run`, `sweep`, `figures`, `summarize`) and parameter overrides on top of a project |
| `commands.rs` | The protocol loop of a run (samples, snapshots, optional fits), output directories, sweeps on threads, summaries; for morphogenesis projects also `morphogenesis.csv`, field PNGs and `figures/morphogenesis.svg` |
| `export.rs` | JSON, CSV tables, PNG rendering of snapshots and of fields (grayscale) |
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

Free functions handle the project format, so the web app never parses YAML itself:

| JS function | Core call |
|---|---|
| `defaultProject()` | `Project::default` (as JSON) |
| `parseProject(text)` | `Project::from_yaml` (YAML or JSON in, validated JSON out) |
| `projectToYaml(json)` | `Project::to_yaml` |
| `validateProject(json)` | `Project::validate` |
| `sampleTimes(protocol)`, `measurementColumns()` | `ProtocolConfig::sample_times`, CSV columns |

| JS method | Core call |
|---|---|
| `new TissueSimulation(json)` / `reset(json)` | `Initializer::new` |
| `advanceInitialization(n)` | `Initializer::advance` / `finish` |
| `runAttempts(n)`, `step(mcs)`, `runUntilMcs(t)` | `run_attempts`, `run_until_mcs` |
| `getLattice()`, `getCellTypes()` | `copy_lattice_into`, `cell_type_codes` |
| `getMeasurements()`, `annealedState(m)` | `measurements`, `annealed(m)` |
| `setTemperature`, `setAreaConstraint` | `set_temperature`, `set_lambda_area` |
| `stateHash()` | `state_hash` |
| `fieldNames()`, `getField(name)` | `field_names`, `field` (a `Float32Array` per site, or `undefined`) |
| `getMorphogenesis()` | `morphogenesis` (measurements, or `null` for plain projects) |
| `free()` (generated) | drop |

## `web/`

```
main thread                                     worker (simulation.worker.ts)
───────────                                     ─────────────────────────────
main.ts           ── LOAD{project, settings} ──►  SimulationRunner (runner.ts)
ui/controls.ts    ── PLAY/PAUSE/STEP/STOP ──►       └─ WASM TissueSimulation
ui/parameters.ts  ── UPDATE_PARAMETERS ──►
                  ── PARSE_PROJECT/SERIALIZE_PROJECT ──►  (YAML via WASM)
                  ── SET_RECORD_INTERVAL, REQUEST_SNAPSHOT, EXPORT_DATA ──►
                  ◄── ENGINE_READY{default project, examples}
                  ◄── READY / STATUS / PROGRESS / PROJECT / PROJECT_YAML
renderer.ts       ◄── FRAME (transferred lattice)  ── FRAME_ACK ──►
replay/recording  ◄── RECORD (lattice at whole MCS)
plots.ts, stats   ◄── MEASUREMENTS (at protocol sample times)
                  ◄── COMPLETED / SNAPSHOT / EXPORT / ERROR
```

| Module | Responsibility |
|---|---|
| `simulation/protocol.ts` | Message and project types shared by the worker and the main thread |
| `simulation/runner.ts` | The run lifecycle in the worker: loading → initializing → ready → running ⇄ paused → stopped / completed |
| `simulation/controller.ts` | Main-thread proxy with typed events and promise-based requests |
| `ui/parameters.ts` | The project editor. Each field is *live* (applied at once), *reset* (needs Apply & reset) or *meta* (name, description, reference, snapshots) |
| `ui/controls.ts` | Transport (start, pause, continue, stop, step, reset), view and per-frame exports |
| `ui/timeline.ts` | Scrubbing, replay at 10/30/60 fps and the video button |
| `replay/recording.ts` | The in-memory recording of whole-MCS lattices |
| `replay/video.ts` | WebM encoding with `MediaRecorder` |
| `data/zip.ts` | A minimal store-only ZIP writer for *Export results* |

* **Run lifecycle.** Start initialises and plays. Pause and Continue hold and resume
  the run. Stop ends it: the state stays visible and can be replayed or exported, and
  the next Start re-initialises from the same seed. A run that reaches
  `protocol.simulation_mcs` is *completed*, and raising the run length continues it.
* **Bounded batches.** Each worker tick runs about 24 ms of engine work, with the batch
  size learned from measured throughput. It then yields with `setTimeout`, so PAUSE,
  STOP and parameter messages are handled within about one tick.
* **Exact sampling.** Batches stop at the next protocol sample time, so measurements are
  taken exactly at the same times as in the CLI.
* **Backpressure.** At most one FRAME is in flight. The main thread acknowledges a frame
  after the next animation frame. Frames are additionally limited to 30/s, and the raw
  measurements attached to frames to 4/s.
* **Recording.** Batches also stop at every multiple of the record interval, and the
  worker sends that lattice as a RECORD message, whatever the display frame rate. The
  main thread stores it as `Uint16Array` when the ids fit. When the recording reaches
  1500 frames or about 192 MB, it drops every other frame, doubles the interval and
  tells the worker. A long run therefore keeps evenly spaced frames over its whole
  length. The final state is always recorded on stop and on completion.
* **Video.** `replay/video.ts` draws each recorded frame, with a caption bar showing
  the project, seed and MCS, on an offscreen canvas. It feeds the frames to a
  `MediaRecorder` through `captureStream(0)` and `requestFrame()`, one frame per tick
  of the chosen frame rate. The output is VP9 or VP8 WebM, whichever the browser
  supports. Every recorded state becomes exactly one video frame. Encoding runs in real
  time, so 300 frames at 30 fps take 10 s, and a progress bar shows how far it has got.
* **Projects.** The example projects in `projects/*.yaml` are bundled at build time
  (`import.meta.glob`) and parsed by the engine. Open, Save and drag-and-drop go through
  `parseProject` and `projectToYaml`, so the browser and the CLI accept exactly the same
  files.
* **Speed limit.** An optional cap on MCS per second. It changes pacing only, never the
  dynamics.
* **Fields.** For a project with a morphogenesis block, frames also carry the activator
  and SAM fields (transferred buffers), and the run panel offers *Activator* and *SAM*
  colour modes, drawn with a 5-stop ramp scaled to each frame's range. Recordings keep
  lattices only, so a replay shows cell colours.

The main thread never runs Monte Carlo work. The scheduling logic (`runner.ts`) is
tested with a fake engine in Vitest, as are the recording, the project editor and the
ZIP writer. Playwright tests drive the real WASM build, including saving, opening,
replay, video and results export.
