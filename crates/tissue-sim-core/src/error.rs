//! Error type shared by every fallible operation in the engine.

use thiserror::Error;

/// Errors produced while validating configurations or driving a simulation.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum SimulationError {
    /// A configuration value is outside its valid domain.
    #[error("invalid parameter `{parameter}`: {reason}")]
    InvalidParameter {
        /// Name of the offending parameter (project field name).
        parameter: String,
        /// Human-readable explanation.
        reason: String,
    },

    /// The contact-energy matrix is not symmetric.
    #[error(
        "adhesion matrix is not symmetric: J[{row}][{col}] = {forward} but J[{col}][{row}] = {backward}"
    )]
    AsymmetricAdhesionMatrix {
        /// Row index of the first offending entry.
        row: usize,
        /// Column index of the first offending entry.
        col: usize,
        /// J[row][col].
        forward: f64,
        /// J[col][row].
        backward: f64,
    },

    /// A project or configuration document could not be parsed.
    #[error("could not parse project: {0}")]
    Parse(String),
}

impl SimulationError {
    pub(crate) fn invalid(parameter: impl AsRef<str>, reason: impl Into<String>) -> Self {
        Self::InvalidParameter {
            parameter: parameter.as_ref().to_owned(),
            reason: reason.into(),
        }
    }
}

/// Convenience alias used throughout the crate.
pub type Result<T> = std::result::Result<T, SimulationError>;
