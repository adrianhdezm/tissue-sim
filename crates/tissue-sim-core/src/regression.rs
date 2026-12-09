//! Run digests for regression checks.
//!
//! A [`RunDigest`] condenses a run into four values: the state digest after the initial
//! condition is built, the state digest and accepted-move count after `run_mcs` MCS, and a
//! digest of the measurement rows written by the CLI (raw, annealed and, for
//! morphogenesis projects, the morphogenesis row). Golden digests of small fixture
//! configurations and of every example project are checked into
//! `crates/tissue-sim-core/tests/fixtures/golden_*.json`. A change that alters any
//! trajectory or any measured value of an existing configuration therefore fails a test.
//!
//! Every value is computed with the same deterministic arithmetic as the run itself, so
//! the native and WebAssembly builds give the same digests.

use serde::{Deserialize, Serialize};

use crate::config::SimulationConfig;
use crate::error::Result;
use crate::measurements::Measurements;
use crate::morphogenesis::MorphogenesisMeasurements;
use crate::simulation::{Fnv1a, Simulation};

/// Zero-temperature MCS applied to the copy whose measurements enter the digest.
pub const DIGEST_ANNEALING_MCS: u32 = 2;

/// The digests of one run.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct RunDigest {
    /// [`Simulation::state_hash`] after initialisation, as 16 hex digits.
    pub hash_after_init: String,
    /// [`Simulation::state_hash`] after the run.
    pub hash_after_run: String,
    /// Accepted copies during the run.
    pub accepted_after_run: u64,
    /// FNV-1a digest of the CSV header and rows of the final measurements.
    pub measurements: String,
}

impl RunDigest {
    /// Builds the simulation, runs `run_mcs` MCS and digests the result.
    pub fn compute(config: SimulationConfig, run_mcs: u64) -> Result<Self> {
        let mut sim = Simulation::new(config)?;
        let hash_after_init = hex(sim.state_hash());
        sim.run(run_mcs);
        Ok(Self {
            hash_after_init,
            hash_after_run: hex(sim.state_hash()),
            accepted_after_run: sim.accepted(),
            measurements: hex(measurement_digest(&sim)),
        })
    }
}

/// Digest of the measurement rows of a simulation's current state: the raw row, the row
/// of a copy annealed for [`DIGEST_ANNEALING_MCS`] and, with morphogenesis or the
/// biology blocks, their rows.
pub fn measurement_digest(sim: &Simulation) -> u64 {
    let mut hash = Fnv1a::new();
    let mut line = |text: &str| {
        hash.write(text.as_bytes());
        hash.write(b"\n");
    };
    line(&Measurements::csv_header());
    line(&sim.measurements().csv_row());
    let annealed = sim.annealed(DIGEST_ANNEALING_MCS);
    line(&annealed.measurements().csv_row());
    if let Some(m) = sim.morphogenesis() {
        line(&MorphogenesisMeasurements::csv_header());
        line(&m.csv_row());
    }
    if let Some(b) = sim.biology() {
        line(&b.csv_header());
        line(&b.csv_row());
    }
    hash.finish()
}

fn hex(value: u64) -> String {
    format!("{value:016x}")
}
