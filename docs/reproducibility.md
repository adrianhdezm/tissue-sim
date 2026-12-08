# Reproducibility protocol

## Guarantees

1. **Same build, same configuration, same seed → the same trajectory**, bit for bit. Every
   random draw comes from one seeded ChaCha8 stream in a documented order (see
   [numerical-methods.md](numerical-methods.md#random-numbers-the-reproducibility-contract)).
   Taking measurements, annealing copies and splitting runs into batches never perturbs
   that stream.
2. **Native and WebAssembly builds agree bit for bit.** This is not assumed; it is tested.
   `crates/tissue-sim-core/tests/fixtures/determinism_*.json` pins the state digest after
   initialisation and after 20 MCS of a small system, together with the accepted count.
   The same fixture is checked by the native integration tests and, under Node, by
   `wasm-pack test --node crates/tissue-sim-wasm`. Both pass on macOS/arm64; the CI
   workflow runs the same checks on Linux x86_64. The design reasons are that sampling
   never uses `usize`, `exp` comes from `libm`, and no fused or reassociated
   floating-point operations are used.
3. **The trajectory digest is part of every export.** `metadata.json` (CLI) stores
   `final_state_hash`, and the web app shows the current digest in the statistics panel.

Bitwise identity across *versions* is not promised. Any change to the RNG consumption or
to the floating-point evaluation order changes trajectories. Such a change must update
the determinism fixture in the same commit, which makes it visible in review.

## Regression guards

Two further checks make sure that refactoring and new features never change an existing
result.

* **Golden digests** (`crates/tissue-sim-core/tests/golden.rs`). For each case,
  `tissue_sim_core::regression::RunDigest` records the state digest after
  initialisation, the state digest and the accepted count after a short run, and a digest
  of the measurement rows (raw, annealed and morphogenesis). Those rows are the ones the
  CLI writes to its CSV files, so a change in any measured value fails the test too.
  * `tests/fixtures/golden_options.json` covers every option of the engine on small
    lattices: neighbourhoods, boundaries, medium nucleation, per-type areas, typing by
    position, equilibration overrides, T = 0, regions and morphogenesis. It runs in
    `cargo test` and, under Node, in the WebAssembly tests.
  * `tests/fixtures/golden_projects.json` covers every project in `projects/`, each
    initialised in full. CI runs it in release mode:
    `cargo test --release -p tissue-sim-core --test golden -- --ignored`.
  * `cargo run --release -p tissue-sim-core --example golden -- --all` prints the
    current digests next to the stored ones. `--write` stores new ones. Use it only for
    a deliberate physics change, and say why in the commit.
* **Byte-identical CLI outputs** (`scripts/compare-cli-outputs.sh BASE CAND [MCS]`).
  The script runs every example project with two builds of the CLI. It compares every
  output file (CSV, JSON snapshots, PNG, SVG, `project.yaml`) byte for byte, and
  `metadata.json` without its timings, commit and version.

## Records written with every run

`project.yaml` is the complete project as it was run, with every default filled in and
every command-line override applied. It is enough to rerun:
`tissue-sim run DIR/project.yaml`.

`metadata.json` records:

* the software version and git commit (marked `-dirty` for uncommitted builds)
* the project name, its `reference` (if any) and the seed
* every implementation convention
* the lattice: dimension, size, per-axis boundary conditions, neighbour and proposal
  orders, the neighbour lookup used and its memory, and whether the initial condition
  was tiled or read from a PIF file (copied into the run directory as `initial.pif`)
* the sample times, the final state digest, the platform and the timings

`measurements_raw.csv` and `measurements_annealed.csv` hold every observable at every
sample time. `snapshots/*.json` hold the complete lattices (raw and annealed) at the
snapshot times (`snapshots/*.tsnap`, a binary encoding, for 3D runs). `fits.json` holds the logarithmic fits when the project asks for them
(`analysis.log_fits`). The figures can be regenerated from these files alone with
`tissue-sim figures DIR`, and sweep summaries with `tissue-sim summarize DIR`.

## Reproducing the case-study results

```bash
cargo build --release
./target/release/tissue-sim sweep projects/graner-glazier-1992.yaml \
    --seeds 42,43,44,45,46 --output results/gg1992-sweep
```

On the reference machine (Apple M3 Pro) this takes about 6 minutes, running five seeds
in parallel. The result should match
`docs/case-studies/graner-glazier-1992/data/summary_1024cells_seeds42-46.csv`. For seed 42
the final state digest is `ef15d93cb0c44fe2`
(`docs/case-studies/graner-glazier-1992/data/metadata_seed42.json`).

### Verified reruns

The case-study data were first produced before the project format existed, by a build
that named the configuration `"experiment": "graner-glazier-1992"`. They were then
regenerated from scratch, with the commands in the
[case study](case-studies/graner-glazier-1992/reproduction.md#1-what-was-run), by the
project-based CLI at commit `f63bae7` (recorded in every `metadata.json`). The old
outputs were removed. Compared with them:

* the seed-42 final digest (`ef15d93cb0c44fe2`) and its annealed measurement series are
  byte-identical;
* every boundary fraction in the four sweep summaries is identical, and every fit
  coefficient agrees to within 5 × 10⁻¹⁶ (relative), which is floating-point rounding.

The refactoring to projects therefore did not change a single trajectory. The summaries
were rebuilt with `tissue-sim summarize DIR --analysis PROJECT` after
`analysis.summary_mcs` was added to the Graner–Glazier projects. That field restores
the summary times of the original reports (1, 5, 100, 300, 1000, 4000 and 10 000 MCS,
snapped to the nearest sample, so 300 is reported as `t316`). Running the sweeps from
the current project files writes the same summaries directly.

## In the browser

The web app runs the same engine, compiled to WebAssembly, on the same project and
seed. This was checked on the 1024-cell Graner–Glazier project (seed 42): after
initialisation, which is 576 M equilibration attempts followed by typing, Chrome's
"State digest" panel and the native build both read `6e3ada95a0dedf2f`. To compare any
project yourself, use
`cargo run --release -p tissue-sim-core --example fixture_digest <project.yaml> <mcs>`.
*Export results* in the web app writes `project.yaml` (the project as run), the
measurements, the metadata (engine version, seed, run status and MCS) and the final
state into one zip.
