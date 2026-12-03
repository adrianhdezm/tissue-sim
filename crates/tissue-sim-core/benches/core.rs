//! Criterion benchmarks of the hot paths. Run with `cargo bench -p tissue-sim-core`.

use std::hint::black_box;

use criterion::{BatchSize, Criterion, Throughput, criterion_group, criterion_main};
use tissue_sim_core::{CellId, Simulation, SimulationConfig};

/// Default physics on a 300 × 300 lattice with 1024 cells and a shortened equilibration
/// (benchmark setup only).
fn prepared() -> Simulation {
    let mut config = SimulationConfig::default();
    (config.width, config.height) = (300, 300);
    config.initialization.cell_count = 1024;
    config.initialization.equilibration_mcs = 50;
    let mut sim = Simulation::new(config).unwrap();
    sim.run(20);
    sim
}

/// Sites on a boundary between two cells, with the neighbouring id to copy in.
fn boundary_moves(sim: &Simulation) -> Vec<(usize, CellId)> {
    let lattice = sim.lattice();
    let w = lattice.width() as usize;
    (w..lattice.len() - w)
        .filter_map(|s| {
            let (a, b) = (lattice.get(s), lattice.get(s + 1));
            (a != b && !(a.is_medium() && b.is_medium())).then_some((s, b))
        })
        .take(4096)
        .collect()
}

fn benches(c: &mut Criterion) {
    let sim = prepared();
    let moves = boundary_moves(&sim);

    let mut group = c.benchmark_group("hamiltonian");
    group.throughput(Throughput::Elements(moves.len() as u64));
    group.bench_function("local_delta_boundary_sites", |b| {
        b.iter(|| {
            let mut acc = 0.0;
            for &(site, id) in &moves {
                acc += sim.delta_energy(site, id);
            }
            black_box(acc)
        })
    });
    group.throughput(Throughput::Elements(1));
    group.bench_function("full_hamiltonian_300x300", |b| {
        b.iter(|| black_box(sim.energy()))
    });
    group.finish();

    let mut group = c.benchmark_group("monte_carlo");
    let batch = 1_000_000u64;
    group.throughput(Throughput::Elements(batch));
    group.bench_function("attempt_update_x1e6", |b| {
        b.iter_batched_ref(
            || sim.clone(),
            |s| {
                for _ in 0..batch {
                    black_box(s.attempt_update());
                }
            },
            BatchSize::LargeInput,
        )
    });
    group.bench_function("run_attempts_1e6", |b| {
        b.iter_batched_ref(
            || sim.clone(),
            |s| s.run_attempts(batch),
            BatchSize::LargeInput,
        )
    });
    group.sample_size(10);
    group.throughput(Throughput::Elements(sim.attempts_per_mcs()));
    group.bench_function("one_mcs_300x300", |b| {
        b.iter_batched_ref(|| sim.clone(), |s| s.step(), BatchSize::LargeInput)
    });
    group.finish();

    let mut group = c.benchmark_group("observables");
    group.bench_function("measurements_300x300", |b| {
        b.iter(|| black_box(sim.measurements()))
    });
    group.bench_function("snapshot_300x300", |b| b.iter(|| black_box(sim.snapshot())));
    group.sample_size(10);
    group.bench_function("annealed_copy_2mcs_300x300", |b| {
        b.iter(|| black_box(sim.annealed(2)))
    });
    group.finish();
}

criterion_group!(core, benches);
criterion_main!(core);
