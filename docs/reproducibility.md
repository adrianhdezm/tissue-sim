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

## Records written with every run

`project.yaml` is the complete project as it was run, with every default filled in and
every command-line override applied. It is enough to rerun:
`tissue-sim run DIR/project.yaml`.

`metadata.json` records:

* the software version and git commit (marked `-dirty` for uncommitted builds)
* the project name, its `reference` (if any) and the seed
* every implementation convention
* the sample times, the final state digest, the platform and the timings

`measurements_raw.csv` and `measurements_annealed.csv` hold every observable at every
sample time. `snapshots/*.json` hold the complete lattices (raw and annealed) at the
snapshot times. `fits.json` holds the logarithmic fits when the project asks for them
(`analysis.log_fits`). The figures can be regenerated from these files alone with
`tissue-sim figures DIR`, and sweep summaries with `tissue-sim summarize DIR`.

## Reproducing the case-study results

```bash
cargo build --release
./target/release/tissue-sim sweep projects/graner-glazier-1992.yaml \
    --seeds 42,43,44,45,46 --output results/sweep-gg1992
```

On the reference machine (Apple M3 Pro) this takes about 6 minutes, running five seeds
in parallel. The result should match
`docs/case-studies/graner-glazier-1992/data/summary_1024cells_seeds42-46.csv`. For seed 42
the final state digest is `ef15d93cb0c44fe2`
(`docs/case-studies/graner-glazier-1992/data/metadata_seed42.json`).

### Verified reruns

Seed 42 was rerun from a clean build of the committed code and compared with the sweep
output. The final digest and both measurement CSVs were byte-identical. The original
sweep had been produced by a build whose CLI was not yet committed, so its metadata
says `-dirty`; the physics code was unchanged.

Commit messages were later reworded to Conventional Commits, which changed every commit
hash but no file contents. The `git_commit` value `a5f0e263096b` recorded in
`docs/case-studies/graner-glazier-1992/data/metadata_seed42.json` corresponds to commit
`a9110b3` (`feat(core): add Cellular Potts engine …`) in the current history.

The case-study data predate the project format. Their metadata name the configuration
`"experiment": "graner-glazier-1992"`, which carried the same parameters as
`projects/graner-glazier-1992.yaml`. Running that project for seed 42 with the
project-based CLI gives the same final digest, `ef15d93cb0c44fe2`, and a byte-identical
`measurements_annealed.csv`. Its `fits.json` has the same values, keyed by the full
column names (`fraction_dark_dark` rather than `dark_dark`).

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
