//! Thin WebAssembly bindings of `tissue-sim-core`.
//!
//! No physics lives here: every method converts arguments, validates values crossing the
//! JavaScript boundary and forwards to the core engine. Large arrays are returned as typed
//! arrays (`Uint32Array`, `Uint8Array`) copied out of WebAssembly memory, so callers never
//! hold views that a later memory growth could invalidate. Small structured results
//! (measurements, configurations) are returned as plain JavaScript objects.

use js_sys::{JSON, Object, Reflect, Uint32Array};
use tissue_sim_core::{
    Initializer, Project, Simulation, SimulationConfig, SimulationError, VERSION,
};
use wasm_bindgen::prelude::*;

/// Largest integer a JavaScript number represents exactly.
const MAX_SAFE_INTEGER: f64 = 9_007_199_254_740_991.0;

/// Largest 3D lattice the browser runs: 192³ sites (28 MiB of ids; a run of the 180³
/// Shirinifard et al. project peaks near 500 MB). Larger ones run with the command-line
/// tool. 2D lattices keep their own limits (the configuration's).
pub const MAX_SITES_WEB: u64 = 192 * 192 * 192;

/// Why a 3D lattice is too large for the browser (`None` when it fits).
fn browser_size_issue(config: &SimulationConfig) -> Option<String> {
    let sites = config.width as u64 * config.height as u64 * config.depth.max(1) as u64;
    (config.depth > 1 && sites > MAX_SITES_WEB).then(|| {
        format!(
            "simulation: a {} × {} × {} lattice has {sites} sites, more than the browser's \
             limit of 192³ = {MAX_SITES_WEB}; run it with the command-line tool",
            config.width,
            config.height,
            config.depth.max(1)
        )
    })
}

/// Refuses 3D lattices above [`MAX_SITES_WEB`].
fn check_browser_size(config: &SimulationConfig) -> Result<(), JsError> {
    match browser_size_issue(config) {
        Some(issue) => Err(JsError::new(&issue)),
        None => Ok(()),
    }
}

#[wasm_bindgen(start)]
fn start() {
    console_error_panic_hook::set_once();
}

fn js_error(e: SimulationError) -> JsError {
    JsError::new(&e.to_string())
}

/// Validates a JavaScript number used as a non-negative integer count.
fn to_count(name: &str, value: f64) -> Result<u64, JsError> {
    if !value.is_finite() || value < 0.0 || value.fract() != 0.0 || value > MAX_SAFE_INTEGER {
        return Err(JsError::new(&format!(
            "`{name}` must be a non-negative integer no larger than 2^53 − 1 (got {value})"
        )));
    }
    Ok(value as u64)
}

fn to_js(value: &impl serde::Serialize) -> Result<JsValue, JsError> {
    let text = serde_json::to_string(value).map_err(|e| JsError::new(&e.to_string()))?;
    JSON::parse(&text).map_err(|_| JsError::new("could not convert value to JavaScript"))
}

fn parse_config(json: &str) -> Result<SimulationConfig, JsError> {
    let mut config: SimulationConfig =
        serde_json::from_str(json).map_err(|e| js_error(SimulationError::Parse(e.to_string())))?;
    config.normalize();
    config.validate().map_err(js_error)?;
    check_browser_size(&config)?;
    Ok(config)
}

/// Engine version.
#[wasm_bindgen(js_name = engineVersion)]
pub fn engine_version() -> String {
    VERSION.to_owned()
}

/// A new project with default parameters, as JSON (`Project`).
#[wasm_bindgen(js_name = defaultProject)]
pub fn default_project() -> String {
    Project::default().to_json()
}

/// Parses and validates a project document (YAML or JSON text, e.g. a file the user
/// opened). Returns the complete project as JSON; throws with a descriptive message.
#[wasm_bindgen(js_name = parseProject)]
pub fn parse_project(text: &str) -> Result<String, JsError> {
    Ok(Project::from_yaml(text).map_err(js_error)?.to_json())
}

/// Validates a project (JSON) and returns it as a complete YAML document for saving.
#[wasm_bindgen(js_name = projectToYaml)]
pub fn project_to_yaml(json: &str) -> Result<String, JsError> {
    Ok(Project::from_json(json).map_err(js_error)?.to_yaml())
}

/// Why a valid project cannot run in the browser: one message per reason (empty when it
/// can). `has_pif`: the text of the project's PIF file is at hand. The command-line tool
/// runs every valid project.
fn browser_issue_list(project: &Project, has_pif: bool) -> Vec<String> {
    let mut issues = Vec::new();
    issues.extend(browser_size_issue(&project.simulation));
    if let Some(pif) = &project.simulation.initialization.pif
        && !has_pif
    {
        issues.push(format!(
            "initialization.pif: the initial cells come from the PIF file {pif}; add that \
             file to the import"
        ));
    }
    issues
}

/// Validates a project (JSON) and returns why it cannot run in the browser, one message
/// per reason (an empty array when it can). `hasPif`: the text of its PIF file is at
/// hand. Throws when the project itself is invalid.
#[wasm_bindgen(js_name = browserIssues)]
pub fn browser_issues(json: &str, has_pif: bool) -> Result<Vec<String>, JsError> {
    let project = Project::from_json(json).map_err(js_error)?;
    Ok(browser_issue_list(&project, has_pif))
}

/// Validates a project (JSON) for a run in the browser. Throws with a descriptive message.
#[wasm_bindgen(js_name = validateProject)]
pub fn validate_project(json: &str, has_pif: bool) -> Result<(), JsError> {
    let project = Project::from_json(json).map_err(js_error)?;
    match browser_issue_list(&project, has_pif).into_iter().next() {
        Some(issue) => Err(JsError::new(&issue)),
        None => Ok(()),
    }
}

/// Reads a PIF text for a configuration (JSON `SimulationConfig`); returns the number of
/// cells. Throws with the line of the first problem (a box outside the lattice, an
/// unknown type, a site claimed twice, …).
#[wasm_bindgen(js_name = checkPif)]
pub fn check_pif(config_json: &str, pif: &str) -> Result<u32, JsError> {
    let config = parse_config(config_json)?;
    let layout =
        tissue_sim_core::pif::parse(pif, &config.geometry(), &config.types()).map_err(js_error)?;
    Ok(layout.cell_count())
}

/// Measurement times of a protocol (JSON `ProtocolConfig`), as a `Float64Array`.
#[wasm_bindgen(js_name = sampleTimes)]
pub fn sample_times(protocol_json: &str) -> Result<Vec<f64>, JsError> {
    let protocol: tissue_sim_core::ProtocolConfig = serde_json::from_str(protocol_json)
        .map_err(|e| js_error(SimulationError::Parse(e.to_string())))?;
    protocol.validate().map_err(js_error)?;
    Ok(protocol
        .sample_times()
        .into_iter()
        .map(|t| t as f64)
        .collect())
}

/// Column names of the measurement record of the default cell types (`dark`, `light`),
/// in CSV order.
#[wasm_bindgen(js_name = measurementColumns)]
pub fn measurement_columns() -> Vec<String> {
    tissue_sim_core::Measurements::default_columns()
}

/// Column names of the measurement record of a configuration (JSON), in CSV order: one
/// per-type column per declared cell type.
#[wasm_bindgen(js_name = measurementColumnsFor)]
pub fn measurement_columns_for(config_json: &str) -> Result<Vec<String>, JsError> {
    let config = parse_config(config_json)?;
    Ok(tissue_sim_core::Measurements::columns_for(&config.types()))
}

/// A simulation instance. Construction only tiles the aggregate; call
/// `advanceInitialization` until it returns `true` to perform the homotypic equilibration
/// in bounded batches, after which the sorting dynamics can be advanced.
#[wasm_bindgen]
#[derive(Debug)]
pub struct TissueSimulation {
    // Exactly one of the two is `Some`.
    initializer: Option<Box<Initializer>>,
    simulation: Option<Box<Simulation>>,
}

#[wasm_bindgen]
impl TissueSimulation {
    /// Creates a simulation from a `SimulationConfig` JSON document.
    #[wasm_bindgen(constructor)]
    pub fn new(config_json: &str) -> Result<TissueSimulation, JsError> {
        let config = parse_config(config_json)?;
        Ok(Self {
            initializer: Some(Box::new(Initializer::new(config).map_err(js_error)?)),
            simulation: None,
        })
    }

    /// Creates a simulation whose initial cells come from a PIF text (the file named by
    /// `initialization.pif`): no tiling or equilibration.
    #[wasm_bindgen(js_name = fromPif)]
    pub fn from_pif(config_json: &str, pif: &str) -> Result<TissueSimulation, JsError> {
        let config = parse_config(config_json)?;
        let layout = tissue_sim_core::pif::parse(pif, &config.geometry(), &config.types())
            .map_err(js_error)?;
        Ok(Self {
            initializer: Some(Box::new(
                Initializer::from_layout(config, layout).map_err(js_error)?,
            )),
            simulation: None,
        })
    }

    /// Replaces the state with a fresh initialisation of `config_json`. On error the
    /// current state is kept.
    pub fn reset(&mut self, config_json: &str) -> Result<(), JsError> {
        let config = parse_config(config_json)?;
        self.initializer = Some(Box::new(Initializer::new(config).map_err(js_error)?));
        self.simulation = None;
        Ok(())
    }

    /// Runs at most `max_attempts` equilibration attempts; returns `true` once the initial
    /// condition is complete (cell types assigned, clock at t = 0).
    #[wasm_bindgen(js_name = advanceInitialization)]
    pub fn advance_initialization(&mut self, max_attempts: f64) -> Result<bool, JsError> {
        let n = to_count("maxAttempts", max_attempts)?;
        let Some(init) = self.initializer.as_mut() else {
            return Ok(true);
        };
        if init.advance(n) {
            let init = self.initializer.take().expect("initializer present");
            self.simulation = Some(Box::new(init.finish()));
            return Ok(true);
        }
        Ok(false)
    }

    /// Equilibration progress in `[0, 1]` (1 once ready).
    #[wasm_bindgen(js_name = initializationProgress)]
    pub fn initialization_progress(&self) -> f64 {
        self.initializer.as_ref().map_or(1.0, |i| i.progress())
    }

    /// Whether the sorting dynamics can run.
    #[wasm_bindgen(js_name = isReady)]
    pub fn is_ready(&self) -> bool {
        self.simulation.is_some()
    }

    /// Runs `attempts` copy attempts of the sorting dynamics.
    #[wasm_bindgen(js_name = runAttempts)]
    pub fn run_attempts(&mut self, attempts: f64) -> Result<(), JsError> {
        let n = to_count("attempts", attempts)?;
        self.ready_mut()?.run_attempts(n);
        Ok(())
    }

    /// Runs `mcs` whole Monte Carlo steps.
    pub fn step(&mut self, mcs: f64) -> Result<(), JsError> {
        let n = to_count("mcs", mcs)?;
        let sim = self.ready_mut()?;
        sim.run_attempts(n.saturating_mul(sim.attempts_per_mcs()));
        Ok(())
    }

    /// Advances until the clock reaches exactly `mcs` (no-op if already past).
    #[wasm_bindgen(js_name = runUntilMcs)]
    pub fn run_until_mcs(&mut self, mcs: f64) -> Result<(), JsError> {
        let t = to_count("mcs", mcs)?;
        self.ready_mut()?.run_until_mcs(t);
        Ok(())
    }

    /// Row-major cell ids (0 = medium), copied into a new `Uint32Array`.
    #[wasm_bindgen(js_name = getLattice)]
    pub fn get_lattice(&self) -> Uint32Array {
        let sim = self.current();
        let out = Uint32Array::new_with_length(sim.lattice().len() as u32);
        let mut buffer = vec![0u32; sim.lattice().len()];
        sim.copy_lattice_into(&mut buffer);
        out.copy_from(&buffer);
        out
    }

    /// Cell ids of the slice perpendicular to `axis` (0 = x, 1 = y, 2 = z) at index `at`
    /// (clamped), as a new `Uint32Array`. Rows run along the remaining axes: (y, x) for
    /// z, i.e. width × height; (z, x) for y, width × depth; (z, y) for x, height × depth.
    #[wasm_bindgen(js_name = getSlice)]
    pub fn get_slice(&self, axis: u32, at: u32) -> Uint32Array {
        let lattice = self.current().lattice();
        let sites = lattice.sites();
        let ids: Vec<u32> = lattice
            .slice_indices(axis as usize, at)
            .into_iter()
            .map(|s| sites[s].get())
            .collect();
        Uint32Array::from(ids.as_slice())
    }

    /// A field sampled on the slice of [`get_slice`](Self::get_slice), as a new
    /// `Float32Array`, or `undefined` if the project has no such field.
    #[wasm_bindgen(js_name = getFieldSlice)]
    pub fn get_field_slice(&self, name: &str, axis: u32, at: u32) -> Option<js_sys::Float32Array> {
        let sim = self.current();
        let sites = sim.lattice().slice_indices(axis as usize, at);
        let values = sim.field_at(name, &sites)?;
        let narrow: Vec<f32> = values.iter().map(|&v| v as f32).collect();
        Some(js_sys::Float32Array::from(narrow.as_slice()))
    }

    /// Names of the biological cell types; type code `k` (k ≥ 1) is the `k`-th name.
    #[wasm_bindgen(js_name = typeNames)]
    pub fn type_names(&self) -> Vec<String> {
        self.current().types().names().to_vec()
    }

    /// Cell type codes indexed by cell id (0 = medium, then the declared types in order:
    /// 1 = dark, 2 = light by default).
    #[wasm_bindgen(js_name = getCellTypes)]
    pub fn get_cell_types(&self) -> Vec<u8> {
        self.current().cell_type_codes()
    }

    /// Measurements of the current (raw) state as a plain object.
    #[wasm_bindgen(js_name = getMeasurements)]
    pub fn get_measurements(&self) -> Result<JsValue, JsError> {
        to_js(&self.current().measurements())
    }

    /// Names of the fields of the project: those of the morphogenesis extension
    /// (`activator`, `inhibitor`, `sam`), then the gradients and the diffusing fields;
    /// empty for a plain project.
    #[wasm_bindgen(js_name = fieldNames)]
    pub fn field_names(&self) -> Vec<String> {
        self.current().field_names()
    }

    /// A field sampled at every lattice site (row-major), as a new `Float32Array`, or
    /// `undefined` if the project has no such field.
    #[wasm_bindgen(js_name = getField)]
    pub fn get_field(&self, name: &str) -> Option<js_sys::Float32Array> {
        let values = self.current().field(name)?;
        let narrow: Vec<f32> = values.iter().map(|&v| v as f32).collect();
        Some(js_sys::Float32Array::from(narrow.as_slice()))
    }

    /// Observables of the morphogenesis extension as a plain object, or `null` for a
    /// plain project.
    #[wasm_bindgen(js_name = getMorphogenesis)]
    pub fn get_morphogenesis(&self) -> Result<JsValue, JsError> {
        match self.current().morphogenesis() {
            Some(m) => to_js(&m),
            None => Ok(JsValue::NULL),
        }
    }

    /// A copy annealed for `mcs` MCS at T = 0 (the simulation itself is untouched). Returns `{ lattice: Uint32Array, cellTypes: Uint8Array, measurements }`.
    #[wasm_bindgen(js_name = annealedState)]
    pub fn annealed_state(&self, mcs: u32) -> Result<JsValue, JsError> {
        let copy = self.ready()?.annealed(mcs);
        let mut buffer = vec![0u32; copy.lattice().len()];
        copy.copy_lattice_into(&mut buffer);
        let result = Object::new();
        let set = |k: &str, v: &JsValue| {
            Reflect::set(&result, &JsValue::from_str(k), v)
                .map_err(|_| JsError::new("could not build result object"))
        };
        set("lattice", &Uint32Array::from(buffer.as_slice()).into())?;
        set(
            "cellTypes",
            &js_sys::Uint8Array::from(copy.cell_type_codes().as_slice()).into(),
        )?;
        set("measurements", &to_js(&copy.measurements())?)?;
        Ok(result.into())
    }

    /// Sets the temperature (k_B = 1).
    #[wasm_bindgen(js_name = setTemperature)]
    pub fn set_temperature(&mut self, value: f64) -> Result<(), JsError> {
        self.ready_mut()?.set_temperature(value).map_err(js_error)
    }

    /// Sets the area-constraint strength λ.
    #[wasm_bindgen(js_name = setAreaConstraint)]
    pub fn set_area_constraint(&mut self, value: f64) -> Result<(), JsError> {
        self.ready_mut()?.set_lambda_area(value).map_err(js_error)
    }

    /// Lattice width.
    pub fn width(&self) -> u32 {
        self.current().lattice().width()
    }

    /// Lattice height.
    pub fn height(&self) -> u32 {
        self.current().lattice().height()
    }

    /// Lattice depth (1 in 2D).
    pub fn depth(&self) -> u32 {
        self.current().lattice().depth()
    }

    /// Monte Carlo time (MCS) since the start of sorting.
    pub fn mcs(&self) -> f64 {
        self.current().mcs()
    }

    /// Attempts since the start of sorting (exact below 2^53).
    pub fn attempts(&self) -> f64 {
        self.current().attempts() as f64
    }

    /// Accepted copies since the start of sorting.
    pub fn accepted(&self) -> f64 {
        self.current().accepted() as f64
    }

    /// Attempts per MCS.
    #[wasm_bindgen(js_name = attemptsPerMcs)]
    pub fn attempts_per_mcs(&self) -> f64 {
        self.current().attempts_per_mcs() as f64
    }

    /// Configuration in effect (reflects runtime parameter changes).
    #[wasm_bindgen(js_name = getConfig)]
    pub fn get_config(&self) -> Result<JsValue, JsError> {
        to_js(self.current().config())
    }

    /// FNV-1a digest of lattice, types and counters, as 16 hex digits.
    #[wasm_bindgen(js_name = stateHash)]
    pub fn state_hash(&self) -> String {
        format!("{:016x}", self.current().state_hash())
    }

    fn current(&self) -> &Simulation {
        match (&self.simulation, &self.initializer) {
            (Some(sim), _) => sim,
            (None, Some(init)) => init.simulation(),
            (None, None) => unreachable!("one phase is always present"),
        }
    }

    fn ready(&self) -> Result<&Simulation, JsError> {
        self.simulation.as_deref().ok_or_else(not_ready)
    }

    fn ready_mut(&mut self) -> Result<&mut Simulation, JsError> {
        self.simulation.as_deref_mut().ok_or_else(not_ready)
    }
}

fn not_ready() -> JsError {
    JsError::new(
        "simulation is still initialising; call advanceInitialization until it returns true",
    )
}
