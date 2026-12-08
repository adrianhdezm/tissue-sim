# Performance

All numbers below were measured on one machine: an Apple M3 Pro (12 cores, 36 GB),
macOS, with Rust 1.100 (release profile, thin LTO, `codegen-units = 1`) and Chrome.
They describe this machine only. Run `cargo bench -p tissue-sim-core` to measure yours.

## Criterion micro-benchmarks (`crates/tissue-sim-core/benches/core.rs`)

The 1024-cell Graner–Glazier project (300 × 300) was prepared with 50 equilibration MCS and
20 sorting MCS.

| Benchmark | Time | Throughput |
|---|---|---|
| Local ΔH over 4096 boundary sites | 57.3 µs | 71.5 M ΔH/s |
| Full Hamiltonian, 300 × 300 | 700 µs | — |
| `attempt_update` × 10⁶ | 16.4 ms | 60.8 M attempts/s |
| `run_attempts(10⁶)` | 15.9 ms | 62.8 M attempts/s |
| One MCS (1.44 × 10⁶ attempts) | 23.1 ms | 62.2 M attempts/s |
| `measurements()` (all observables) | 1.97 ms | — |
| `snapshot()` | 6.4 µs | — |
| Annealed copy (clone + 2 MCS at T = 0) | 35.3 ms | — |

Full recomputation of H costs as much as about 43 000 copy attempts. The dynamics never
does it; it is used only for measurements and tests.

## End-to-end runs (CLI)

| Run | Wall time | Sorting throughput |
|---|---|---|
| `graner-glazier-1992.yaml`, 1 seed: 400 MCS equilibration + 10 000 MCS + 72 annealed samples | 254 s (init 10.8 s, sorting 240 s, measurements 2.8 s) | 60.0 M attempts/s |
| Same, 5 seeds in parallel (`sweep --jobs 5`) | 359 s | 42.6–42.8 M attempts/s per run |
| `graner-glazier-1992-400-cells.yaml` (400 cells, 200²), 300 MCS | 8.1 s | 66 M attempts/s |

Per-run throughput falls when runs share the chip, because of shared caches and
efficiency cores. The parallel sweep still finishes five runs in 1.4× the time of one.

## WebAssembly in the browser

These are the "Attempts per second" values from the dashboard's statistics panel while
running the 1024-cell project in Chrome on the same machine. The engine runs in a Web
Worker.

| Phase | Measured |
|---|---|
| Sorting dynamics | 33.7–36.8 M attempts/s (about 0.57× native) |
| Load + 400-MCS equilibration of the 1024-cell project | ≈ 18 s until ready at 0 MCS (Playwright test duration, headless Chrome) |

The worker runs about 24 ms of engine work per batch. Pause, reset and parameter changes
therefore take effect after at most one batch. Frames are limited to 30/s with at most
one in flight, so rendering never throttles the simulation.

## Optimisations tried

| Change | Result | Kept? |
|---|---|---|
| Precomputed neighbour table (8 × u32 per site, shared by annealed copies through `Arc`) | Baseline: 61 M attempts/s | yes |
| Compute neighbours arithmetically (div/mod + wrap) to save the table load | **26% slower** (45 M attempts/s) | no |
| Reuse the neighbour slice of the target for both the source lookup and ΔH | within noise (+1%) | yes (simpler code) |

Every optimisation must keep trajectories bit-identical. The determinism fixture enforces
this. Not done on purpose:

* Parallel or checkerboard lattice updates would change the reference stochastic
  dynamics.
* GPU offload is not needed at these sizes.
* A different RNG consumption, such as drawing the target and direction from one 64-bit
  word, would change every published trajectory.

## Neighbour lookup

`cargo run --release -p tissue-sim-core --example neighbor_lookup` times whole MCS with
each lookup; both give identical trajectories. 2D: the default 400-cell sorting run on
300². 3D: a cube aggregate of 125-site cells filling about a third of the box, T = 40,
λ = 5, without equilibration.

| Lattice | Order | Table: M attempts/s | Offsets: M attempts/s | Table bytes/site | Offsets bytes/site |
|---|---|---|---|---|---|
| 300² | 1 | 80.1 | 114.5 | 16 | 4.2 |
| 300² | 2 | 68.0 | 100.1 | 32 | 4.4 |
| 64³ | 1 | 27.5 | 33.3 | 24 | 6.2 |
| 64³ | 2 | 18.2 | 22.9 | 72 | 10.5 |
| 64³ | 3 | 14.4 | 18.2 | 104 | 13.4 |
| 128³ | 1 | 15.2 | 26.4 | 24 | 5.1 |
| 128³ | 2 | 10.4 | 13.3 | 72 | 7.3 |
| 128³ | 3 | 6.8 | 9.9 | 104 | 8.8 |

The absolute rates vary by up to 30% between runs on the shared VM; the ordering was
the same in both runs made. The offsets win in 3D at every order, so `auto` uses them
there.

In 2D the offsets were also faster by the clock (here, and 1.03× / 1.17× in an earlier
run), but they execute 29% more instructions on `quick-demo` (cachegrind: 14.53 G vs
11.26 G for 200 MCS, identical output). The table therefore stays the 2D default, as the
published 2D runs were measured with it; `neighbor_lookup: offsets` selects the other
lookup without changing any trajectory. Settling the 2D default needs a quieter machine.

A third strategy, padding the lattice with ghost sites, was not implemented: the offsets
already meet the memory budget and are the faster of the two measured. 200³ was not
measured.

## Throughput across refactors

`scripts/compare-throughput.sh BASE CAND PROJECT [MCS] [REPEATS]` runs two CLI builds
alternately on one project and compares the median attempts per second.

| Change | Project | Candidate / baseline | Notes |
|---|---|---|---|
| Extension points (`model`: terms, constraints, watchers, steppables) | `graner-glazier-1992-400-cells`, 300 MCS × 5 | 0.997 | plain path, monomorphised as before |
| Same | `izaguirre-2004-limb`, 2000 MCS × 9 | 0.964 | extended path; within the run-to-run spread (±10%) of the shared Linux VM used |
| Named cell types (flat 16 × 16 contact table, generated measurement columns, cell-type map) | `graner-glazier-1992`, 300 MCS × 7 | 1.044 | the contact lookup no longer indexes nested arrays |
| Same | `izaguirre-2004-limb`, 100 MCS × 7 | 0.996 | |
| 3D core (geometry, neighbour orders, proposal map, per-axis boundaries, two lookups) | `quick-demo`, 200 MCS, cachegrind instruction count | 1.018 | the hot loop ran 0.8% fewer instructions; the generalised measurement pass doubled, fixed in the next row |
| 3D physics (3D morphogenesis, Crofton areas, plane division, density trigger; per-row wrapping in the measurement pass) | `quick-demo`, 200 MCS, instruction count | 0.9998 | identical CSVs |
| Same | `izaguirre-2004-limb`, 150 MCS, instruction count | 0.9985 | |
