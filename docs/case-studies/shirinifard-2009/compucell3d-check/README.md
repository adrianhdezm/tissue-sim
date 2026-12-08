# Cross-check of the vessel walls against CompuCell3D

Code S1's angiogenesis gates the growth of neovascular cells on their contact with
vessels: below 50 shared faces (active) or 70 (inactive), the cell grows. In TissueSim
the walls compacted to about 85 shared faces in the first 250 MCS, so the limits never
let a cell grow. To find out whether CompuCell3D does the same, Code S1's XML was run
in CompuCell3D 4.10 (C++ only, without the Python steppable) on the PIF of Code S1, and
the walls were compared with TissueSim's on the same input.

The answer is that CompuCell3D compacts the walls too, to about 100 shared faces. The
comparison also showed a difference in the links: CompuCell3D's PlasticityTracker
rebuilds a cell's links from its current neighbours each time it loses a site, while
TissueSim formed them once. The `update: compucell3d` option of `links` (see
[the model](../../../mathematical-model.md), §16.1) does what the tracker does, and the
projects of the case study use it.

## Results

Median volume, surface and shared faces (faces touching another vascular or inactive
neovascular cell) of the vascular and inactive neovascular cells, and the share of them
under Code S1's limits. The 90³ cube is cut from the PIF at offset 45 (102 cells); the
full lattice is 180³ (1674 cells). Seed 1 for TissueSim; CompuCell3D's own seed.

| Case | Code | MCS | Volume | Surface | Shared | < 50 | < 70 |
| --- | --- | --: | --: | --: | --: | --: | --: |
| PIF of Code S1 (90³) | | 0 | 36 | 130 | 46 | 67% | 97% |
| a0: contact, volume, surface | CompuCell3D | 250 / 500 | 55 / 55 | 150 / 150 | 98 / 98 | 0% | 1% |
| | TissueSim | 250 / 500 | 55 / 55 | 150 / 150 | 96 / 96 | 0% | 1% |
| a1: a0 + chemotaxis | CompuCell3D | 250 / 500 | 37 / 38 | 150 / 150 | 86 / 86 | 0% | 1% / 6% |
| | TissueSim | 250 / 500 | 38 / 38 | 150 / 150 | 88 / 88 | 0% | 2% / 0% |
| a2: a1 + links | CompuCell3D | 250 / 500 | 33 / 33 | 150 / 150 | 100 / 100 | 0% | 1% / 4% |
| | TissueSim, links formed once | 250 / 500 | 38 / 38 | 150 / 148 | 88 / 86 | 0% | 5% / 4% |
| | TissueSim, `update: compucell3d` | 250 / 500 | 33 / 33 | 151 / 150 | 100 / 99 | 0% | 3% / 2% |
| PIF of Code S1 (180³) | | 0 | 37 | 132 | 46 | 63% | 96% |
| a2 at full size | CompuCell3D | 250 / 500 | 33 / 33 | 150 / 150 | 101 / 99 | 0% | 3% |
| | TissueSim, links formed once | 250 / 500 | 38 / 38 | 150 / 150 | 84 / 85 | 0% | 7% / 6% |

So:

* without links (a0, a1), the two codes agree within a few faces;
* with links formed once, TissueSim's cells kept the volume the chemotaxis gave them (38)
  while CompuCell3D's shrank to 33 and packed tighter (100 faces);
* with `update: compucell3d`, TissueSim matches CompuCell3D;
* in both codes the walls are past Code S1's limits within 250 MCS: the limits of 50 and
  70 were set on the PIF (median 46), not on walls at rest.

Why the relinking shrinks the cells: a cell that loses a site is relinked to the cells
it touches at that moment, so its links follow the wall as it settles instead of pulling
it back to the PIF's geometry. Past `max` (Code S1's 30 μm, 15 sites) a link exerts no
force; it is dropped only when one of its cells is relinked. The links count only the cells of the
linked types, so a cell that touches no vessel keeps no links.

## Running it

CompuCell3D 4.10 builds without its Python layer; three small fixes are needed for the
C++ runner on Linux ([cc3d-4.10-cpp-runner.patch](cc3d-4.10-cpp-runner.patch), against
commit `9720568a` of `github.com/CompuCell3D/CompuCell3D`): the runner's CMake file
builds a Windows-only file and misses the XML parser library, one `operator<<` needs
its namespace, and the parser's `parse()` lacks its `return` (which crashes the run).

```bash
git clone https://github.com/CompuCell3D/CompuCell3D.git && cd CompuCell3D
git checkout 9720568a
git apply /path/to/cc3d-4.10-cpp-runner.patch
cmake -S CompuCell3D -B build -DBUILD_PYINTERFACE=OFF -DBUILD_CPP_ONLY_EXECUTABLE=ON \
  -DNO_OPENCL=ON -DBUILD_STANDALONE=OFF \
  -DEXPAT_INCLUDE_DIRECTORY=/usr/include \
  -DEXPAT_LIBRARY_DIRECTORY=/usr/lib/x86_64-linux-gnu/libexpat.so
cmake --build build -j4
```

The runner, `build/core/CompuCell3D/CompuCell3DCML`, finds its plugins and steppables
through `COMPUCELL3D_PLUGIN_PATH` and `COMPUCELL3D_STEPPABLE_PATH` (directories holding
the built `lib*.so` of `build/core/CompuCell3D/plugins/*` and `steppables/*`), and the
libraries through `LD_LIBRARY_PATH`. It takes the XML as its argument and writes the
PIF dumps (`<name>NNNN.piff`, every 250 MCS) next to it.

The inputs (needs PyYAML; run from this directory, writes into `cube/`):

```bash
python3 make_inputs.py cube 90 45
```

For the full lattice, `python3 make_inputs.py full 180 0` and use `a2.xml`. Then, in
`cube/`:

```bash
CompuCell3DCML a2.xml
```

```bash
SNAPSHOT_MCS=250 cargo run --release -p tissue-sim-core --example shirinifard_2009 -- \
  run a2c.yaml ts-a2c 500 250 1
```

```bash
python3 ../wall_stats.py a20250.piff 90
```

```bash
python3 ../wall_stats.py ts-a2c/t000250.tsnap
```

`make_inputs.py` writes, for each case, Code S1's XML with the per-cell targets (set by
the Python steppable at start) given per type, and with the oxygen and VEGF2 fields left
out (they act on tumour cells only), and stage A's project cut to the cube. `a2c.yaml`
has no XML: CompuCell3D's run is `a2.xml`.
