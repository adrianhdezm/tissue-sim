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

`config.json` contains the full resolved configuration and is enough to rerun:
`tissue-sim run --config config.json`.

`metadata.json` records:

* the software version and git commit (marked `-dirty` for uncommitted builds)
* the seed and mode (`reproduction` or `exploration`)
* the changed published parameters (`protocol_deviations`) and the changed implementation
  defaults
* every implementation convention
* the sample times, the final state digest, the platform and the timings

`measurements_raw.csv` and `measurements_annealed.csv` hold every observable at every
sample time. `snapshots/*.json` hold the complete lattices (raw and annealed) at the
Fig. 1 times. `fits.json` holds the logarithmic fits. The figures can be regenerated
from these files alone with `tissue-sim figures --run DIR`, and sweep summaries with
`tissue-sim summarize --sweep DIR`.

## Reproducing the reference results

```bash
cargo build --release
./target/release/tissue-sim sweep --experiment graner-glazier-1992 \
    --seeds 42,43,44,45,46 --output results/sweep-gg1992
```

On the reference machine (Apple M3 Pro) this takes about 6 minutes, running five seeds
in parallel. The result should match
`experiments/graner-glazier-1992/data/summary_1024cells_seeds42-46.csv`. For seed 42 the
final state digest is `ef15d93cb0c44fe2`
(`experiments/graner-glazier-1992/data/metadata_seed42.json`).

### Verified reruns

Seed 42 was rerun from a clean build of the committed code and compared with the sweep
output. The final digest and both measurement CSVs were byte-identical. The original
sweep had been produced by a build whose CLI was not yet committed, so its metadata
says `-dirty`; the physics code was unchanged.

Commit messages were later reworded to Conventional Commits, which changed every commit
hash but no file contents. The `git_commit` value `a5f0e263096b` recorded in
`experiments/graner-glazier-1992/data/metadata_seed42.json` corresponds to commit
`a9110b3` (`feat(core): add Cellular Potts engine …`) in the current history.

## In the browser

The web app takes the same `ExperimentConfig` and seed and runs the same engine compiled
to WebAssembly. Checked on the full reference preset (seed 42): after initialisation,
which is 576 M equilibration attempts followed by typing, Chrome's "State digest" panel
and the native build both read `6e3ada95a0dedf2f`. To compare any configuration
yourself, use
`cargo run --release -p tissue-sim-core --example fixture_digest <experiment.json> <mcs>`. The browser's "Export metadata" includes the full configuration, the settings
and the engine version.
