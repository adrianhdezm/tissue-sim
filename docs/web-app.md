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

## Code layout and lint rules

`pnpm run lint` (ESLint, with type information) holds the rules below; `web/eslint.config.js`
says why each one is there. Build the engine first (`pnpm run wasm`): without `web/wasm/`
the worker's imports have no types and lint fails.

Each folder of `web/src` imports only the folders below it, and lint refuses an import
that goes the other way:

| Folder | Is | May import |
| --- | --- | --- |
| `simulation/` | the worker, its runner and the message protocol | nothing else of the app; only it loads `web/wasm/` |
| `data/`, `visualization/`, `project/`, `reference/`, `replay/` | plain modules, testable without React | each other and `simulation/`; no React, state or UI |
| `state/` | the reducer and its contexts | the plain modules; not `engine/` or the UI |
| `engine/` | connects the worker to the state; `useEngine()` | `state/` and the plain modules; not the UI |
| `lib/`, `components/ui/` | app-agnostic helpers and the Base UI primitives | `lib/` (and, for primitives, each other) |
| `features/` | the panels, dialogs and views | anything but the worker internals |

* Imports across folders use the `@/` alias, never `../`.
* Strict type-checked and stylistic TypeScript rules, React (`@eslint-react`), React hooks
  and accessibility (`jsx-a11y-x`) presets.
* Braces around any body not on the line of its `if`/`for`; no nested ternaries; every
  `switch` over a union handles every member.
* Size guardrails warn (complexity 15, depth 4, 75 lines per function, 20 statements,
  4 parameters, 400 lines per file): split the code rather than raise the limit.
