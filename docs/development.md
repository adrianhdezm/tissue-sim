# Development

## Repository layout

```
crates/tissue-sim-core   physics engine and the project format (no browser or CLI dependencies)
crates/tissue-sim-cli    `tissue-sim` binary: new, validate, run, sweep, figures, summarize
crates/tissue-sim-wasm   thin wasm-bindgen layer
web/                     React + Vite simulation environment (worker, canvas, replay, charts)
projects/                example projects
docs/                    model, numerics, architecture, reproducibility, performance, case studies
```

See [architecture.md](architecture.md).

## Building

Requirements:

* Rust stable, 1.85 or later (edition 2024)
* For the web app: `wasm-pack`, the `wasm32-unknown-unknown` target, Node 24 and pnpm 12

```bash
git clone https://github.com/adrianhdezm/tissue-sim && cd tissue-sim
cargo build --release            # builds ./target/release/tissue-sim
```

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

GitHub Actions runs all of these ([.github/workflows/ci.yml](../.github/workflows/ci.yml)).
