# Architecture

```
tissue-sim-core  ──►  tissue-sim-cli   (native: runs, sweeps, figures, export)
      │
      ├────────────►  tissue-sim-wasm  ──►  web/ (Web Worker → React UI)
      │
      └────────────►  examples/  (case-study runners with checkpoints, digest tools)
```

All of the physics lives in `tissue-sim-core`. The CLI, the WASM bindings and the web
app contain no Monte Carlo or energy code. The web app renders and plots values it
receives from the engine.

## `crates/tissue-sim-core`

The core is platform-independent. Its only dependencies are `rand_chacha`, `libm`,
`serde`, `serde_json`, `serde_yaml_ng` and `thiserror`.

| Module | Responsibility |
|---|---|
| `cell` | `CellId` (the reserved medium id 0), `CellType` (a `u8` matrix index, at most 16 with the medium), `CellTypes` (the declared names), `Cells` (dense types, areas and target areas) |
| `type_map` | `TypeMap<T>`: per-type values keyed by name, normalised to declaration order |
| `lattice` | `Geometry` (W × H × D and per-axis boundaries) and the `Vec<CellId>` indexed `(z·H + y)·W + x`, with index/coordinate conversion. Read-only outside the crate |
| `neighborhood` | Neighbour orders 1–4 (2D) and 1–5 (3D), per-axis `Boundaries`, and `Neighbors`: the bond list and the proposal map over one of two lookups (a precomputed table or linear offsets with a boundary shell), shared by `Arc` |
| `hamiltonian` | `AdhesionMatrix` ((n + 1)², symmetry is validated) and the flat 16 × 16 `ContactTable` the hot loop reads without bounds checks; full H and the local ΔH |
| `monte_carlo` | RNG helpers, the acceptance rule, a single attempt (`State::attempt`, and `attempt_with` over a `Coupling`) |
| `initialization` | Square (or `region`) tiling, homotypic equilibration (`Initializer`, which can run in batches), random typing; or the scattered cells and rods of `initialization.scatter` |
| `simulation` | The public `Simulation`: running, time, annealed copies, invariants, state hash; read access to the model's fields (`field_names`, `field`, `field_at`) and measurements (`morphogenesis`, `biology`) |
| `checkpoint` | (private) `Simulation::checkpoint` and `Simulation::resume`: the full state (lattice, cells, random stream, counters, per-cell targets, fields, links, polarities and actin bundles) as `TSCKPT01`, a u64 length, the configuration YAML, then the state. A resumed run ends in the state of the run that never stopped (`a_resumed_run_continues_exactly`). Projects with `morphogenesis` cannot be checkpointed, and the format is not stable across engine versions |
| `measurements` | Observables, the Crofton boundary estimator, CSV columns (generated from the type names) |
| `snapshot` | A serialisable lattice state (`.tsnap`), its binary encoding (3D) and orthogonal slices |
| `pif` | CompuCell3D PIF files: parse into a `Layout` (for `Initializer::from_layout`) and write from a snapshot. Takes text, never touches the file system |
| `vtk` | VTK ImageData (`.vti`, raw appended arrays): cell ids, types and optional fields |
| `analysis` | Logarithmic fits and statistics across seeds |
| `regression` | `RunDigest`: the state and measurement digests of the golden tests |
| `config` | `SimulationConfig`, `InitializationConfig`, `ProtocolConfig`: defaults and validation |
| `project` | `Project` (name, description, reference, simulation, protocol, `analysis`): the YAML/JSON project format |
| `morphogenesis` | The optional CompuCell sub-models (Izaguirre et al. 2004): configuration and validation, the growing domain, SAM, haptotaxis, differentiation, growth and division, and their measurements |
| `biology` | The configuration of the optional blocks after CompuCell3D's plugins and steppables as Shirinifard et al. (2009) use them: per-type volume constraint and temperature, death and apoptosis, diffusing fields, cell behaviour read from the fields (growth with an optional contact limit, type changes, division), elastic links and chemotaxis; and `BiologyMeasurements` |
| `motility` | The configuration of the immune-cell blocks after Beltman et al. (2007): frozen types, `initialization.scatter`, `persistence` (with stop signals) and `dendrites`, and their validation |
| `reaction_diffusion` | (private) The Schnakenberg solver on a coarse grid: integrated rows, forward Euler, bilinear sampling |
| `model` | (crate-private) The extension points: `terms`, `watchers`, `steppables`, `fields` and `motility` (the polarity and bundle state of the immune-cell blocks) (below) |

The examples in `crates/tissue-sim-core/examples/` are runners and tools built on the
public API: `cickovski_2005` and `shirinifard_2009` (the case-study runners; the latter
resumes from checkpoints, calibrates the oxygen uptake, probes a checkpoint and
computes the tumour observables: extents, radii of gyration, distance of the normal
cells to the vessels), `beltman_2007` (runs a project of either Beltman et al. (2007) case study and records
T-cell tracks every 10 MCS, T-cell–DC contact episodes every 20 MCS (or `--contact-every`)
and DC volumes and surfaces, resuming from its checkpoints), `golden` and `fixture_digest` (regression digests),
`physics_3d` and `neighbor_lookup` (measurements of the engine itself).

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
let b: Option<BiologyMeasurements> = sim.biology(); // with biology blocks
let o2: Option<Vec<f64>> = sim.field("oxygen");  // one value per site
let s: SimulationSnapshot = sim.snapshot();
let annealed = sim.annealed(2);                  // isolated T = 0 copy
let bytes = sim.checkpoint()?;                   // full state …
let sim = Simulation::resume(&bytes)?;           // … continued bit for bit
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
  `morphogenesis` block, `surface_constraint`, `cell_types`, `target_cell_areas`,
  `type_fractions`, `gradients`, `type_transitions` and the biology blocks
  `temperature_by_type`, `volume_constraint`, `death`, `apoptosis`, `fields`,
  `cell_behaviour`, `links` and `chemotaxis`) are omitted from the YAML while unset, so
  older projects are written, and run, exactly as before.
* Per-type maps are normalised when a project is read (`SimulationConfig::normalize`):
  they list every declared type, in declaration order. For the default types this is the
  layout of the former `{dark, light}` structs, so saved files are byte-identical.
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

`State::attempt_with<C: Coupling>` runs one Monte Carlo attempt with three hooks: an
admissibility test of the target site (`allows`), an extra term of ΔH (`delta`) and
the temperature of the copy (`temperature`). `Coupling::ACTIVE` is a compile-time
constant. Plain projects use `Uncoupled` (`ACTIVE = false`), for which the compiler
removes every hook, so their attempts are the code of 0.1.0 and their trajectories are
bitwise unchanged (the determinism fixture checks it). Every other project has a
`Model` (below), and `Model::coupling()` returns a `ModelCoupling`:

* `allows`: every constraint of the model (the domain tip of a growing limb);
* `delta`: the sum of the model's energy terms, in list order;
* `temperature`: with `temperature_by_type`, the lower of the two cells' motilities, or
  the motility of the cell when the other side is the medium, as in CompuCell3D. At
  T = 0 (annealing) every copy uses T = 0.

`Simulation::run_attempts` keeps the plain path as it was. With a model it cuts batches
at whole MCS and runs the steppables there (`Model::step`), so a run gives the same
trajectory however it is split into calls. Steppables mutate the lattice and the cells
only through `CellEditor`, and `verify_invariants()` also checks the model's state
(growth and per-cell targets in step with the cell list, cells only inside the domain,
finite fields, watchers equal to their recomputation).

### Extension points (`model`)

Extensions follow the simulation objects of CompuCell3D (Cickovski et al. 2005, §4,
Fig. 3). A `Model` exists only when a project enables one: the `morphogenesis` block,
`surface_constraint` or any biology block (`SimulationConfig::has_biology`). Without
one, attempts run the plain, monomorphised code (`attempt_with::<Uncoupled>`), and the
golden digests check that it is unchanged.

| CompuCell3D | Runs | TissueSim (`crates/tissue-sim-core/src/model/`) |
|---|---|---|
| Energy function | every attempt | `terms::EnergyTerm`, implemented by the enum `Term` |
| (domain restriction) | every attempt | `terms::Constraint` (domain) |
| Cell-change watcher | every accepted copy | `watchers::CellWatcher`, collected in `Trackers` |
| Steppable | every whole MCS of the run | `steppables::Steppable`, implemented by the enum `Step` |
| Stepper | every attempt | not used: structural changes happen only between MCS, through `CellEditor` |
| Plugin | — | a project block that switches parts on |

The parts that exist, with the project block that switches each on:

| Part | Kind | Block | What it does |
|---|---|---|---|
| `Term::Haptotaxis` | term | `morphogenesis.haptotaxis` | −(μ_new − μ_old)·SAM |
| `Term::Surface` | term | `surface_constraint` | λ_s(s − S(τ))² per cell, s its bond count and S a target per type (Cickovski et al. 2005) |
| `Term::SurfaceFlex` | term | `surface_constraint` | λ_s(τ)(s − S(σ))² with per-type λ_s and a real per-cell target that growth raises (CompuCell3D's `SurfaceLocalFlex`) |
| `Term::Volume` | term | `volume_constraint` | λ(τ)(V − V(σ))² with per-type λ and a real per-cell target (CompuCell3D's `VolumeLocalFlex`); replaces the core area term |
| `Term::Links` | term | `links` | λ(ℓ − ℓ_t)² over linked cells shorter than `max_length`, ℓ the distance between centres of mass (CompuCell3D's `PlasticityEnergy`) |
| `Term::Chemotaxis` | term | `chemotaxis` | CompuCell3D's `merks` rule with saturation, only into sites of the listed types (contact inhibition); not a potential, so it has no share of the full H |
| `Term::Persistence` | term | `persistence` | −μ cos α for a persistent cell extending into a site (and +μ cos α for one retracting from it with `retraction`), α measured from its polarity; not a potential |
| `Term::Dendrites` | term | `dendrites` | −E_extend for a dendritic cell extending next to one of its actin bundles; not a potential |
| `Constraint::Domain` | constraint | `morphogenesis.domain` | refuses copies beyond the growing domain's tip |
| `Constraint::Frozen` | constraint | `frozen` | refuses copies into or out of cells of frozen types (CompuCell3D's `Freeze`) |
| `Constraint::Dendrites` | constraint | `dendrites` | refuses copies that take from a dendritic cell a site next to one of its bundles |
| `SurfaceTracker` | watcher | surface terms | each cell's surface, in bonds |
| `CentreTracker` | watcher | `links`, `cell_behaviour` growth and transitions, `persistence`, `dendrites` (anchor `current`) | each cell's centre of mass, exact and unwrapped across periodic edges (only the cells of the types that need it when no other block does) |
| `ContactTracker` | watcher | `persistence.stop` | for each cell of a receiving type, its face bonds with cells of the signalling types |
| `LinkTracker` | watcher | `links.update: compucell3d` | face contacts and link lists as CompuCell3D's `PlasticityTracker` updates them (3.6.2–4.10) |
| `Step::Fields` | steppable | `fields` | fixed values, secretion and uptake, then diffusion (`kernel` or `explicit`, `model/fields.rs`); runs first |
| `Step::DomainGrowth`, `ReactionDiffusion`, `Secretion`, `TypeTransitions`, `GrowthAndDivision` | steppables | `morphogenesis` | the limb sub-models (Izaguirre et al. 2004) |
| `Step::Behaviour` | steppable | `cell_behaviour.growth`, `.transitions` | growth of targets by the field at each cell's centre (optionally only while it shares fewer than N faces with listed types) and type changes on field thresholds |
| `Step::Apoptosis` | steppable | `apoptosis` | each live cell of a type changes type with a probability per MCS |
| `Step::Death` | steppable | `death` | dying types lose target volume each MCS, with no floor unless one is set (as in CompuCell3D) |
| `Step::Division` | steppable | `cell_behaviour.division` | division above a volume: breadth-first, through the long axis or through a random plane |
| `Step::Ruptures` | steppable | `links` (`update: fixed`) | removes links longer than `max_length` |
| `Step::Persistence` | steppable | `persistence` | polarity and propensity updates every `interval_mcs`, then the stop signals (every MCS, or only at the updates with `stop.at_updates`) |
| `Step::Dendrites` | steppable | `dendrites` | starts, extends and retracts every bundle |

The steppables run in this order: fields, then the morphogenesis steps, behaviour,
apoptosis, death, division, ruptures, persistence and dendrites, each only if
configured.

* **Order.** In an attempt: the core ΔH (adhesion, area), then the constraints in list
  order (the first refusal ends the attempt), then the terms, added in list order. After
  an accepted copy: the watchers, then the lattice write. At every whole MCS: the step
  counter, then the steppables in list order. The list order is fixed by `Model::new`,
  so the floating-point sum, and therefore the trajectory, is defined.
* **Dispatch.** Terms, constraints and steppables are enums. That means a `match`
  with no virtual call, and it works in WebAssembly. Each enum implements its trait, which
  is the specification a new part must meet.
* **Shared state.** Parts communicate only through `World`: the geometry, the domain,
  the fields (RD grid, SAM, diffusing fields, prescribed gradients), the per-cell
  bookkeeping (growth, real volume and surface targets, link lists) and the event
  counters (divisions, deaths, transitions, ruptured links). Watchers live in `State`
  next to the lattice, so the copy dynamics can update them.
* **Changing cells.** Steppables change cells only through `CellEditor` (`move_site`,
  `add_cell`, `set_type`, `set_target_area`). It keeps the lattice, the areas and every
  watcher consistent.
* **Verification.** `extension_terms_match_full_recomputation` (in `simulation.rs`) runs
  every combination of terms on every neighbourhood and boundary. It checks that the
  local ΔH equals the change in the full H, that accepted ΔH add up to the change in H,
  and that every watcher equals its recomputation (`verify_invariants`).

#### Adding an energy term

1. Add a variant to `Term`, with `delta` (the local ΔH of one copy) and `total` (its
   share of H, computed from scratch). Give it a field in `EnergyBreakdown`.
2. If it needs a per-cell quantity, add a watcher to `Trackers` (implementing
   `CellWatcher`) and switch it on in `Model::trackers`.
3. Add its configuration: validated, `#[serde(default, deny_unknown_fields)]`, omitted
   from the YAML while unset. Append the term in `Model::new`.
4. Add it to the generator of `extension_terms_match_full_recomputation`.

Steppables and constraints follow the same pattern, with `Step` and `Constraint`.

## `crates/tissue-sim-cli`

| File | Responsibility |
|---|---|
| `main.rs` | clap commands (`new`, `validate`, `run`, `sweep`, `figures`, `summarize`, `export`) and parameter overrides on top of a project; resolves `initialization.pif` relative to the project file |
| `commands.rs` | The protocol loop of a run (samples, snapshots, optional fits), output directories, sweeps on threads, summaries; with biology blocks also `biology.csv` (type counts and volumes, deaths, transitions, divisions, links, field statistics); for morphogenesis projects also `morphogenesis.csv`, field PNGs and `figures/morphogenesis.svg` |
| `export.rs` | JSON, CSV tables, PNG rendering of snapshots and of fields (grayscale) |
| `figures.rs` | Self-contained SVG figures (log-time plots and the panel grid) |
| `three_d.rs` | 3D outputs: binary snapshots, orthogonal slices, projections of one type, cross-sections along the growth axis, and the `export` command (VTK, PIF) |

Independent seeds run in parallel threads. Each simulation stays sequential, which keeps
the reference dynamics. The CLI does not write or resume checkpoints; long runs use the
case-study runners in `crates/tissue-sim-core/examples/`, which do.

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
| `engineVersion()` | `VERSION` |
| `defaultProject()` | `Project::default` (as JSON) |
| `parseProject(text)` | `Project::from_yaml` (YAML or JSON in, validated JSON out) |
| `projectToYaml(json)` | `Project::to_yaml` |
| `validateProject(json)` | `Project::validate` |
| `sampleTimes(protocol)`, `measurementColumns()`, `measurementColumnsFor(config)` | `ProtocolConfig::sample_times`, CSV columns (default types, or a configuration's) |

| JS method | Core call |
|---|---|
| `new TissueSimulation(json)` / `reset(json)` | `Initializer::new` |
| `advanceInitialization(n)`, `initializationProgress()`, `isReady()` | `Initializer::advance` / `finish` |
| `runAttempts(n)`, `step(mcs)`, `runUntilMcs(t)` | `run_attempts`, `run_until_mcs` |
| `getLattice()`, `getCellTypes()`, `typeNames()` | `copy_lattice_into`, `cell_type_codes`, `types` |
| `getSlice(axis, at)`, `getFieldSlice(name, axis, at)` | one plane of a 3D lattice or field (`Uint32Array`, `Float32Array`) |
| `getMeasurements()`, `annealedState(m)` | `measurements`, `annealed(m)` |
| `setTemperature`, `setAreaConstraint` | `set_temperature`, `set_lambda_area` |
| `stateHash()`, `getConfig()`, `width()`, `height()`, `depth()`, `mcs()`, `attempts()`, `accepted()`, `attemptsPerMcs()` | `state_hash`, `config` and the counters |
| `fieldNames()`, `getField(name)` | `field_names`, `field` (a `Float32Array` per site, or `undefined`) |
| `getMorphogenesis()` | `morphogenesis` (measurements, or `null` for plain projects) |
| `free()` (generated) | drop |

## `web/`

A React app (Vite, Tailwind). The simulation runs in a Web Worker; React holds the
application state, and one `Engine` object connects the two.

```
main thread                                          worker (simulation.worker.ts)
───────────                                          ─────────────────────────────
features/*.tsx  ── commands ──►  engine/engine.ts
     ▲                              │ SimulationController (controller.ts)
     │                              ├─ LOAD{project, settings} ──────────►  SimulationRunner (runner.ts)
 state/context  ◄── actions ──      ├─ PLAY/PAUSE/STEP/STOP ─────────────►    └─ WASM TissueSimulation
 state/store                        ├─ UPDATE_PARAMETERS (speed, statistics) ──►
 (one reducer)                      ├─ PARSE_PROJECT/SERIALIZE_PROJECT ──►  (YAML via WASM)
                                    ├─ SET_RECORD_INTERVAL, REQUEST_SNAPSHOT, EXPORT_DATA ──►
                                    ├─ SET_SLICE, REQUEST_VOLUME (3D), DISPOSE ──►
                                    ◄── ENGINE_READY{default project, examples}
                                    ◄── READY / STATUS / PROGRESS / PROJECT / PROJECT_YAML
  renderer.ts, volume.ts            ◄── FRAME (transferred lattice)  ── FRAME_ACK ──►
  replay/recording                  ◄── RECORD (lattice at whole MCS)
  measurements slice → charts       ◄── MEASUREMENTS (at protocol sample times)
                                    ◄── COMPLETED / SNAPSHOT / EXPORT / VOLUME / ERROR
```

| Module | Responsibility |
|---|---|
| `main.tsx`, `App.tsx` | Entry and layout. The one `Engine` (and its worker) is created outside React, so StrictMode never starts a second worker |
| `state/store.ts` | The application state as one pure reducer, Redux style, in slices: engine, library, run, live statistics, measurements, view, playback, replay, dialog, notice, lattice |
| `state/context.tsx` | One `useReducer`, exposed through one context per slice, so a component re-renders only when its slice changes |
| `state/library.ts` | The project library in `localStorage`. A project's model is fixed once created; *Adapt* makes a new project that remembers its parent |
| `engine/engine.ts` | The middleware: components call its commands; it talks to the worker, the recording, the canvas renderer and the exports, and every outcome comes back to the reducer as an action |
| `simulation/protocol.ts` | Message and project types shared by the worker and the main thread |
| `simulation/runner.ts` | The run lifecycle in the worker: loading → initializing → ready → running ⇄ paused → stopped / completed |
| `simulation/controller.ts` | Main-thread proxy with typed events and promise-based requests |
| `features/` | The views: `Header`, `ProjectSidebar` (configuration, adapt, export, delete), `NewProjectDialog` (from parameters or a YAML file), `ConfigurationDialog`, `TissueView` (the lattice, or the three slices and the 3D view), `RunPanel` (display options, progress, live statistics, 3D slice positions and type filter), `TimelineBar` (transport, log-time slider, playback speed), `ChartsView` |
| `project/fields.ts` | The project fields of the forms, each *meta* (editable at any time) or *model* (fixed once the project exists) |
| `reference/case-studies.ts` | The case studies' published measurements (`docs/case-studies/*/data/`), bundled as reference curves for the charts |
| `replay/recording.ts`, `replay/video.ts` | The in-memory recording of whole-MCS lattices; WebM encoding with `MediaRecorder` |
| `data/history.ts`, `data/zip.ts` | Measurement history, CSV/JSON export and downloads; a minimal store-only ZIP writer for *Export results* |
| `visualization/renderer.ts` | Canvas rendering of a 2D frame or slice: colour modes, outlines, hidden types, zoom and pan |
| `visualization/volume.ts` | The WebGL2 3D view: one instanced quad per exposed face, outlined along cell borders |
| `visualization/palette.ts`, `series.ts` | Colours by type and field; the chart series, read straight from the engine's measurements |
| `components/ui/` | UI primitives (buttons, dialogs, menus, tabs, charts) |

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
* **3D lattices.** A FRAME of a 3D run carries the xy slice at the chosen z as its
  `lattice` (and fields), so the renderer, the recording and the video treat it like a
  2D frame. Its `volume` member adds the xz and yz slices (with their fields) and the
  slice positions. `SET_SLICE` moves the slices and sends a frame at once. The whole
  lattice crosses only on `REQUEST_VOLUME`, which the 3D view sends at most every
  400 ms while it is open. Snapshots of a 3D run hold every layer plus `depth`; their
  PNG is the xy slice on screen. The engine and the project form refuse 3D lattices
  above 192³ sites; 2D limits are unchanged. On large lattices the worker spaces out
  frames and frame measurements by their own cost, so the simulation keeps most of
  the worker's time.
* **PIF files.** A project whose `initialization.pif` names a file is imported with
  that file (`checkPif` reads it against the lattice). The text is kept in IndexedDB
  under a hash of its content (`data/pif.ts`); the library entry stores only the key,
  so adapted projects share the copy. `LOAD` carries the text, and the worker builds
  the engine with `TissueSimulation.fromPif`. The results zip includes the file.
* **Projects.** The example projects in `projects/*.yaml` are bundled at build time
  (`import.meta.glob`) and parsed by the engine. Projects created from a file and YAML
  downloads go through `parseProject` and `projectToYaml`, so the browser and the CLI
  accept exactly the same files.
* **Speed limit.** An optional cap on MCS per second (the timeline's speed menu). It
  changes pacing only, never the dynamics.
* **Fields.** For a project with a morphogenesis block, frames also carry the activator
  and SAM fields (transferred buffers), and the run panel offers *Activator* and *SAM*
  colour modes, drawn with a 5-stop ramp scaled to each frame's range. Recordings keep
  lattices only, so a replay shows cell colours. The diffusing fields of the biology
  blocks (the tumour's oxygen and VEGF-A) have no colour mode yet.

The main thread never runs Monte Carlo work. The scheduling logic (`runner.ts`) is
tested with a fake engine in Vitest (`web/tests/`), as are the controller, the store,
the recording, the project fields, the rendering, the reference curves and the
exports. Playwright tests (`web/e2e/`) drive the real WASM build: the run lifecycle,
reproducibility by seed, charts and CSV, YAML export and import, replay, video and
results export, the Graner–Glazier case study, morphogenesis fields and a 3D project.
