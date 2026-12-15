# Web application

```bash
cd web
pnpm install
pnpm run wasm        # compile the engine to web/wasm/ (needs wasm-pack)
pnpm run dev         # http://localhost:5173/tissue-sim/
pnpm run build       # static site in web/dist/, base path /tissue-sim/
```

The engine runs in a dedicated Web Worker, so the page stays responsive during long
runs. The interface is React with [Base UI](https://base-ui.com/) components styled
like shadcn/ui, Tailwind CSS and Recharts. Application state lives in one reducer
exposed through React context; the engine object outside React turns worker events
into actions.

* **Projects.** The sidebar lists your projects, kept in the browser (local storage);
  the first visit adds the example projects. *New project* opens a form, prefilled from
  the defaults or any project, or imports a project file (`.yaml`/`.json`). A project's
  model is fixed once created, so its results stay reproducible: *Adapt…* in the
  project menu (⋯) creates a new project prefilled with its parameters. The menu also
  has *Configuration* (details, the fixed model, the YAML), *Export* and *Delete*.
* **Run.** The timeline bar has Run/Pause (Space toggles), Step (1–1000 MCS), Stop,
  Reset and Replay, the time line (log time by default) and the playback speed. Stop
  ends the run; Reset starts it again from t = 0 with the same seed.
* **Tissue view.** The lattice supports zoom, pan, fullscreen, colouring by type, cell
  or grayscale, and a boundary overlay. Projects with a morphogenesis block can also be
  coloured by the activator or SAM field. The side panel shows progress, live statistics
  (with a state digest) and the boundary fractions.
* **3D projects** (`depth` > 1, up to 192³ sites in the browser; above 128³ they run slowly). The tissue view shows
  three linked orthogonal slices: the xy slice large, with the xz and yz slices beside
  it, each placed with a slider. Switches hide cell types in every view, and colouring
  by a field works per slice. *3D* swaps the slices for a WebGL2 view of the cell
  surfaces, with outlines between cells (drag to turn, wheel to zoom). The xy slice is
  the one recorded for replay and video. The project form has depth, the boundary
  along z and the bond and proposal neighbour orders. Declared cell types appear by
  name in the legend.
* **Charts view.** Cell sorting, energy, edge boundaries, mean area and acceptance rate
  over time. For a project with the same model as a published case study (seed aside),
  the case-study curves are drawn underneath and a tile counts the samples identical
  to it: the browser run of `graner-glazier-1992` with seed 42 reproduces the case
  study's measurements exactly.
* **Replay and export.** States are recorded at whole MCS while the run advances. The
  recording thins itself to stay within memory on long runs. After a pause, stop or
  completion, scrub the time line or replay it. *Export* in the project menu downloads
  the project file, the measurements (CSV), run metadata, the lattice (PNG or JSON),
  the replay as WebM with a time caption, or everything as a zip with `project.yaml`,
  `measurements.csv`, `metadata.json` and the final state as JSON and PNG.

Set `VITE_BASE=/` to host the app at a domain root. `.github/workflows/deploy.yml`
publishes the app to GitHub Pages.
