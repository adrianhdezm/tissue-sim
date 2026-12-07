//! Projects: the unit that is saved, loaded, shared and run.
//!
//! A project bundles everything needed to reproduce a simulation: a name and optional
//! description and literature reference, the model ([`SimulationConfig`]), the run protocol
//! ([`ProtocolConfig`]) and optional post-processing ([`AnalysisConfig`]). Projects are
//! stored as YAML; JSON documents are accepted too, since JSON is a subset of YAML.
//!
//! ```yaml
//! version: 1
//! name: my-sorting-run
//! simulation:
//!   width: 120
//!   height: 120
//!   temperature: 8.0
//!   initialization:
//!     cell_count: 144
//! protocol:
//!   simulation_mcs: 2000
//! ```
//!
//! Fields that are left out take their default values (see the `Default` implementations
//! of [`SimulationConfig`] and [`ProtocolConfig`]). Unknown fields are rejected, so typos
//! never go unnoticed. Projects written by TissueSim always list every field, so a saved
//! file does not depend on the defaults of the version that reads it.

use serde::{Deserialize, Serialize};
use serde_yaml_ng::Value;

use crate::config::{ProtocolConfig, SimulationConfig};
use crate::error::{Result, SimulationError};
use crate::measurements::Measurements;

/// Version of the project file format written by this build.
pub const PROJECT_FORMAT_VERSION: u32 = 1;

fn format_version() -> u32 {
    PROJECT_FORMAT_VERSION
}

/// A named, self-contained simulation definition.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Project {
    /// File-format version ([`PROJECT_FORMAT_VERSION`]).
    #[serde(default = "format_version")]
    pub version: u32,
    /// Short project name, used for default output locations and file names.
    pub name: String,
    /// Free-text description.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub description: String,
    /// Optional citation of the work this project is based on.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reference: Option<String>,
    /// Model, lattice and initial condition.
    #[serde(default)]
    pub simulation: SimulationConfig,
    /// Run length, measurement times and snapshots.
    #[serde(default)]
    pub protocol: ProtocolConfig,
    /// Optional post-processing of the measured series.
    #[serde(default, skip_serializing_if = "AnalysisConfig::is_empty")]
    pub analysis: AnalysisConfig,
}

/// Optional post-processing applied to the (annealed) measurement series of a run.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AnalysisConfig {
    /// Least-squares fits `y = a + b·log10(t)` over a time window.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub log_fits: Option<LogFitConfig>,
    /// Times (MCS) at which sweep summaries report the boundary fractions, each snapped to
    /// the nearest sample time. Default: every decade (1, 10, 100, …) and the end of the run.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub summary_mcs: Option<Vec<u64>>,
}

/// Logarithmic fits of measurement columns against time.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LogFitConfig {
    /// Inclusive time window in MCS, `[start, end]` with `0 < start < end`.
    pub range_mcs: [u64; 2],
    /// Measurement columns to fit (see [`Measurements::columns`]).
    #[serde(default = "LogFitConfig::default_columns")]
    pub columns: Vec<String>,
}

impl LogFitConfig {
    /// The three internal boundary fractions (dark–dark, light–light, dark–light).
    pub fn default_columns() -> Vec<String> {
        [
            "fraction_dark_dark",
            "fraction_light_light",
            "fraction_dark_light",
        ]
        .map(str::to_owned)
        .to_vec()
    }
}

impl AnalysisConfig {
    /// Whether no analysis is requested.
    pub fn is_empty(&self) -> bool {
        self.log_fits.is_none() && self.summary_mcs.is_none()
    }
}

impl Default for Project {
    fn default() -> Self {
        Self {
            version: PROJECT_FORMAT_VERSION,
            name: "untitled".into(),
            description: String::new(),
            reference: None,
            simulation: SimulationConfig::default(),
            protocol: ProtocolConfig::default(),
            analysis: AnalysisConfig::default(),
        }
    }
}

impl Project {
    /// Checks the whole project; returns the first violation found.
    pub fn validate(&self) -> Result<()> {
        if self.version == 0 || self.version > PROJECT_FORMAT_VERSION {
            return Err(SimulationError::invalid(
                "version",
                format!(
                    "project format version {} is not supported (this build reads versions 1 to {PROJECT_FORMAT_VERSION})",
                    self.version
                ),
            ));
        }
        if self.name.trim().is_empty() {
            return Err(SimulationError::invalid("name", "must not be empty"));
        }
        if self.name.chars().count() > 200 {
            return Err(SimulationError::invalid(
                "name",
                "must be at most 200 characters",
            ));
        }
        self.simulation.validate()?;
        self.protocol.validate()?;
        if let Some(fits) = &self.analysis.log_fits {
            let [lo, hi] = fits.range_mcs;
            if lo == 0 || lo >= hi {
                return Err(SimulationError::invalid(
                    "analysis.log_fits.range_mcs",
                    "must satisfy 0 < start < end (log axis)",
                ));
            }
            let known = Measurements::columns_for(&self.simulation.types());
            if let Some(bad) = fits.columns.iter().find(|c| !known.contains(c)) {
                return Err(SimulationError::invalid(
                    "analysis.log_fits.columns",
                    format!("`{bad}` is not a measurement column"),
                ));
            }
        }
        if let Some(times) = &self.analysis.summary_mcs
            && (times.is_empty() || times.contains(&0))
        {
            return Err(SimulationError::invalid(
                "analysis.summary_mcs",
                "must list at least one time, all greater than 0 (log axis)",
            ));
        }
        Ok(())
    }

    /// Parses and validates a project document (YAML or JSON).
    pub fn from_yaml(text: &str) -> Result<Self> {
        let mut project: Self =
            serde_yaml_ng::from_str(text).map_err(|e| SimulationError::Parse(e.to_string()))?;
        project.simulation.normalize();
        project.validate()?;
        Ok(project)
    }

    /// Parses and validates a JSON project document.
    pub fn from_json(text: &str) -> Result<Self> {
        let mut project: Self =
            serde_json::from_str(text).map_err(|e| SimulationError::Parse(e.to_string()))?;
        project.simulation.normalize();
        project.validate()?;
        Ok(project)
    }

    /// Compact JSON (used to pass projects across the WebAssembly boundary).
    pub fn to_json(&self) -> String {
        serde_json::to_string(self).expect("project serialises")
    }

    /// The project as a complete, readable YAML document: mappings in block style,
    /// lists of numbers on one line, every field written out.
    pub fn to_yaml(&self) -> String {
        let value = serde_yaml_ng::to_value(self).expect("project serialises");
        let mut out = String::from("# TissueSim project\n");
        write_block(&value, 0, &mut out);
        out
    }

    /// A file-system friendly version of the name (`[a-z0-9-]`, never empty).
    pub fn slug(&self) -> String {
        let mut slug = String::new();
        for c in self.name.trim().chars() {
            if c.is_ascii_alphanumeric() {
                slug.push(c.to_ascii_lowercase());
            } else if !slug.ends_with('-') && !slug.is_empty() {
                slug.push('-');
            }
        }
        let slug = slug.trim_end_matches('-').to_owned();
        if slug.is_empty() {
            "project".to_owned()
        } else {
            slug
        }
    }
}

// ------------------------------------------------------------------ YAML writer

fn is_scalar(v: &Value) -> bool {
    !matches!(v, Value::Sequence(_) | Value::Mapping(_) | Value::Tagged(_))
}

/// One scalar as a YAML token. Multi-line strings use JSON double-quoted syntax, which is
/// valid YAML and keeps every entry on one line.
fn scalar(v: &Value) -> String {
    match v {
        Value::String(s) if s.contains('\n') || s.contains('\r') => {
            serde_json::to_string(s).expect("string serialises")
        }
        _ => serde_yaml_ng::to_string(v)
            .expect("scalar serialises")
            .trim_end()
            .to_owned(),
    }
}

/// A sequence written inline (`[a, b]`) when it only holds scalars or such sequences.
fn inline(v: &Value) -> Option<String> {
    match v {
        Value::Sequence(items) => {
            let parts: Option<Vec<String>> = items.iter().map(inline).collect();
            Some(format!("[{}]", parts?.join(", ")))
        }
        v if is_scalar(v) => Some(scalar(v)),
        _ => None,
    }
}

fn write_block(v: &Value, indent: usize, out: &mut String) {
    let pad = " ".repeat(indent);
    match v {
        Value::Mapping(map) => {
            for (k, item) in map {
                out.push_str(&pad);
                out.push_str(&scalar(k));
                out.push(':');
                let is_matrix = matches!(item, Value::Sequence(s)
                    if !s.is_empty() && s.iter().all(|r| matches!(r, Value::Sequence(_))));
                match (item, inline(item)) {
                    (Value::Sequence(rows), Some(_)) if is_matrix => {
                        out.push('\n');
                        for row in rows {
                            out.push_str(&pad);
                            out.push_str("  - ");
                            out.push_str(&inline(row).expect("inline row"));
                            out.push('\n');
                        }
                    }
                    (_, Some(text)) => {
                        out.push(' ');
                        out.push_str(&text);
                        out.push('\n');
                    }
                    (_, None) => {
                        out.push('\n');
                        write_block(item, indent + 2, out);
                    }
                }
            }
        }
        Value::Sequence(items) => {
            for item in items {
                out.push_str(&pad);
                out.push_str("- ");
                match inline(item) {
                    Some(text) => {
                        out.push_str(&text);
                        out.push('\n');
                    }
                    None => {
                        out.push('\n');
                        write_block(item, indent + 2, out);
                    }
                }
            }
        }
        other => {
            out.push_str(&pad);
            out.push_str(&scalar(other));
            out.push('\n');
        }
    }
}

#[cfg(test)]
#[allow(clippy::field_reassign_with_default)]
mod tests {
    use super::*;

    #[test]
    fn default_project_validates_and_round_trips_through_yaml_and_json() {
        let mut p = Project::default();
        p.description = "two lines:\nsecond \"quoted\"".into();
        p.reference = Some("A. Author, J. Example 1, 2 (2000)".into());
        p.analysis.log_fits = Some(LogFitConfig {
            range_mcs: [5, 4000],
            columns: LogFitConfig::default_columns(),
        });
        p.validate().unwrap();
        let yaml = p.to_yaml();
        assert_eq!(Project::from_yaml(&yaml).unwrap(), p, "{yaml}");
        assert_eq!(Project::from_json(&p.to_json()).unwrap(), p);
        // JSON documents are accepted by the YAML reader too.
        assert_eq!(Project::from_yaml(&p.to_json()).unwrap(), p);
    }

    #[test]
    fn yaml_is_readable() {
        let yaml = Project::default().to_yaml();
        assert!(yaml.starts_with("# TissueSim project\nversion: 1\nname: untitled\n"));
        assert!(
            yaml.contains("  adhesion_matrix:\n    - [0.0, 16.0, 16.0]\n"),
            "{yaml}"
        );
        assert!(yaml.contains("  snapshot_mcs: [0, 1, 100, 1000, 4000, 10000]\n"));
        assert!(!yaml.contains("analysis"));
        assert!(!yaml.contains("description"));
    }

    #[test]
    fn omitted_fields_take_defaults() {
        let p = Project::from_yaml(
            "name: partial\nsimulation:\n  temperature: 4\n  initialization:\n    cell_count: 100\n",
        )
        .unwrap();
        assert_eq!(p.simulation.temperature, 4.0);
        assert_eq!(p.simulation.initialization.cell_count, 100);
        assert_eq!(p.simulation.width, SimulationConfig::default().width);
        assert_eq!(p.protocol, ProtocolConfig::default());
        assert_eq!(p.version, PROJECT_FORMAT_VERSION);
    }

    #[test]
    fn rejects_unknown_fields_and_invalid_values() {
        let parse = |text: &str| Project::from_yaml(text);
        assert!(matches!(
            parse("name: x\nsimulation:\n  temprature: 3\n"),
            Err(SimulationError::Parse(_))
        ));
        assert!(matches!(
            parse("name: x\ncolour: blue\n"),
            Err(SimulationError::Parse(_))
        ));
        assert!(matches!(
            parse("simulation: {}\n"),
            Err(SimulationError::Parse(_))
        ));
        assert!(parse("name: x\nversion: 2\n").is_err());
        assert!(parse("name: '  '\n").is_err());
        assert!(parse("name: x\nsimulation:\n  temperature: -1\n").is_err());
        assert!(parse("name: x\nanalysis:\n  log_fits:\n    range_mcs: [0, 10]\n").is_err());
        assert!(
            parse("name: x\nanalysis:\n  log_fits:\n    range_mcs: [1, 10]\n    columns: [nope]\n")
                .is_err()
        );
        assert!(parse("name: x\nanalysis:\n  summary_mcs: []\n").is_err());
        assert!(parse("name: x\nanalysis:\n  summary_mcs: [0, 10]\n").is_err());
        let times = parse("name: x\nanalysis:\n  summary_mcs: [1, 300]\n").unwrap();
        assert_eq!(times.analysis.summary_mcs, Some(vec![1, 300]));
        assert!(times.analysis.log_fits.is_none());
        let ok = parse("name: x\nanalysis:\n  log_fits:\n    range_mcs: [1, 10]\n").unwrap();
        assert_eq!(
            ok.analysis.log_fits.unwrap().columns,
            LogFitConfig::default_columns()
        );
    }

    #[test]
    fn slug_is_file_system_friendly() {
        let mut p = Project::default();
        p.name = "  Cell Sorting (T = 4) ".into();
        assert_eq!(p.slug(), "cell-sorting-t-4");
        p.name = "???".into();
        assert_eq!(p.slug(), "project");
    }
}
