# Known limitations and roadmap

## Known limitations

* At most 15 cell types plus medium.
* The web app runs 3D lattices of at most 192³ sites (above 128³, slowly: the 180³
  Shirinifard project takes about a second per MCS), records only the xy slice on
  screen for replay and video, and its 3D view shows the live state, not the replay.
  A PIF initial condition is imported together with its project file and kept in the
  browser (IndexedDB).
* The morphogenesis fields are not stored in the web app's replay recording; a replay
  shows cell colours only.
* Bitwise reproducibility holds within a version, not across versions that change the
  RNG consumption or the floating-point order. The determinism fixture makes any such
  change explicit.
* The web app keeps its replay recording in memory (at most 1500 frames or about
  192 MB, thinned evenly). Video export needs a browser with `MediaRecorder` WebM
  support (Chrome, Edge, Firefox).

## Roadmap

These are possible future extensions:

* the connectivity constraint in 3D
* other reaction–diffusion systems
* side-by-side comparison of runs

Proliferation, differentiation, haptotaxis on a secreted extracellular matrix and
reaction–diffusion fields are available through the morphogenesis block. Cell death,
diffusing fields with secretion and uptake, growth and division read from the fields,
elastic links and chemotaxis are available through the blocks of §13–16 of the model
([plan](plans/cell-death-and-tumour-growth.md)). Persistent motility with a
polarity, stop signals, frozen cells and dendrites are available through the blocks of
§17 ([plan](plans/t-cell-dc-interactions.md)). A surface (perimeter) constraint is
available through `surface_constraint` (§10 of the model, Cickovski et al. 2005), and
a connectivity constraint for 2D lattices through `connectivity` (§19.3, Niculescu et
al. 2015).
