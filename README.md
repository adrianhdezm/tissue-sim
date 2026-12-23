# TissueSim

TissueSim is a reproducible simulation environment for Cellular Potts (extended
large-Q Potts) models of biological tissue. The engine is written in Rust and runs
natively as a command-line tool and in the browser as WebAssembly in a Web Worker.

A simulation is described by a **project file**: a small YAML document with the
lattice, the physics, the initial condition, the run protocol and optional analysis.
Create or import a project in the browser, run it, replay the run and export it as a
video. Or run it from the command line to get measurements, snapshots
and figures. The same project and seed give the same trajectory, bit for bit, in both.

![Sorting with the Graner–Glazier project, seed 42](docs/case-studies/graner-glazier-1992/figures/snapshots_seed42.svg)

## Highlights

* **Projects, not presets.** Every parameter lives in one versioned YAML file, which
  you can save, share, open in the web app or run from the CLI. Omitted fields take
  documented defaults, and unknown fields are rejected, so a typo cannot slip through.
* **A simulation environment in the browser.** Start, pause, continue, stop, step and
  reset the run. A timeline lets you scrub back through the run and replay it. The run
  exports as a WebM video, and the project plus its results export as a zip.
* **Verified numerics.** Local ΔH agrees with a full Hamiltonian recomputation on random
  states, energy accounting is exact over thousands of moves, and invariants hold
  through long runs.
* **Bit-identical native and WebAssembly trajectories.** A shared fixture is checked
  in both builds, and the 1024-cell Graner–Glazier project gives the same digest in
  Chrome and natively.

## What it models

The base model has two cell types with different adhesion (dark and light) in a
medium. Starting from a random mixture, they sort out. Optional blocks of the project
file extend it, and each extension is checked against a published article in a
[case study](docs/case-studies/):

* **Cell sorting**: Graner & Glazier, *Phys. Rev. Lett.* 69, 2013 (1992), and the 14
  experiments of Glazier & Graner, *Phys. Rev. E* 47, 2128 (1993).
* **Morphogenesis**: the multi-model approach of CompuCell (Izaguirre et al.,
  *Bioinformatics* 20, 1129 (2004)): a Schnakenberg reaction–diffusion pre-pattern, a
  secreted extracellular matrix with haptotaxis, cell growth and division,
  differentiation and a growing domain. Projects without the block run exactly as
  before. See the [comparison with CompuCell](docs/compucell-comparison.md).
* **3D lattices**: the 3D avian limb of CompuCell3D (Cickovski et al. 2005).
* **Tumour growth**: cell death, diffusing fields, elastic links and chemotaxis, for the
  vascular tumour of Shirinifard et al. (2009).
* **Immune cells**: persistent motility, frozen networks and dendrites, for T cells and
  dendritic cells in a lymph node (Beltman et al. 2007).
* **Chemotaxis in a tissue with turnover**: a chemokine from dendritic cells,
  desensitization after contact, and T cells that leave and re-enter the lymph node
  (Vroomans et al. 2012).
* **Shape-driven migration**: the Act model, a memory of recent protrusions that turns
  membrane ruffles into amoeboid crawling or keratocyte-like gliding, and a
  connectivity constraint (Niculescu, Textor & de Boer 2015).
* **Physical time and kinetics**: Poissonian dynamics with action rates per cell type,
  active fluctuations that break detailed balance, and growth and division at measured
  volumes, for cell sorting in the mouse inner cell mass (Belousov et al. 2024).
* **Vascular plexus formation**: a hexagonal lattice, seven coupled diffusing signals,
  secretion where two cell types touch, and growth, apoptosis and differentiation
  conditioned on how much of its border a cell shares, for blood-vessel development and
  its disruption by a thalidomide analog (Kleinstreuer et al. 2013).

## Quick start

You need Rust stable 1.85 or later. For the web app, also `wasm-pack`, the
`wasm32-unknown-unknown` target, Node 24 and pnpm 12.

```bash
git clone https://github.com/adrianhdezm/tissue-sim && cd tissue-sim
cargo build --release                                     # ./target/release/tissue-sim

./target/release/tissue-sim run projects/quick-demo.yaml  # → results/quick-demo-seed7/
./target/release/tissue-sim new my.yaml                   # start your own project

cd web && pnpm install && pnpm run wasm && pnpm run dev   # http://localhost:5173/tissue-sim/
```

## Documentation

* [Project files](docs/project-format.md): the YAML format, its options and the example projects
* [Command-line usage](docs/cli.md): commands, overrides and the files a run writes
* [Web application](docs/web-app.md): building and using the browser environment
* [Case studies](docs/case-studies/): reproductions of nine published articles
* [Mathematical model](docs/mathematical-model.md)
* [Numerical methods, RNG contract, boundary estimator](docs/numerical-methods.md)
* [Architecture, project format, WASM interface, worker protocol](docs/architecture.md)
* [Reproducibility protocol](docs/reproducibility.md)
* [Performance measurements](docs/performance.md)
* [CompuCell (Izaguirre et al. 2004) and TissueSim](docs/compucell-comparison.md)
* [Development](docs/development.md): repository layout, building and testing
* [Known limitations and roadmap](docs/limitations-and-roadmap.md)

## License

MIT. See [LICENSE](LICENSE).
