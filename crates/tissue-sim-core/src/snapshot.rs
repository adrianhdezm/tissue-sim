//! Serializable lattice snapshots.

use serde::{Deserialize, Serialize};

use crate::simulation::Simulation;

/// Complete lattice state at one instant, independent of the engine's internal layout.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SimulationSnapshot {
    /// TissueSim version that produced the snapshot.
    pub version: String,
    /// Lattice columns.
    pub width: u32,
    /// Lattice rows.
    pub height: u32,
    /// Lattice layers (1 in 2D, omitted from the JSON).
    #[serde(default = "one", skip_serializing_if = "is_one")]
    pub depth: u32,
    /// Run seed.
    pub seed: u64,
    /// Monte Carlo time of the primary simulation.
    pub mcs: f64,
    /// Copy attempts since t = 0.
    pub attempts: u64,
    /// Zero-temperature annealing MCS applied before capture (0 = raw).
    pub annealing_mcs: u32,
    /// Row-major cell ids (0 = medium).
    pub lattice: Vec<u32>,
    /// Cell type code per id: 0 = medium, then the declared types in order (1 = dark,
    /// 2 = light by default).
    pub cell_types: Vec<u8>,
    /// Names of the biological types, code 1 first (omitted for the default
    /// `[dark, light]`).
    #[serde(
        default = "crate::cell::default_type_names",
        skip_serializing_if = "crate::cell::is_default_type_names"
    )]
    pub type_names: Vec<String>,
}

impl SimulationSnapshot {
    pub(crate) fn capture(sim: &Simulation) -> Self {
        let mut lattice = vec![0u32; sim.lattice().len()];
        sim.copy_lattice_into(&mut lattice);
        Self {
            version: crate::VERSION.to_owned(),
            width: sim.lattice().width(),
            height: sim.lattice().height(),
            depth: sim.lattice().depth(),
            seed: sim.config().seed,
            mcs: sim.mcs(),
            attempts: sim.attempts(),
            annealing_mcs: sim.annealing_mcs(),
            lattice,
            cell_types: sim.cell_type_codes(),
            type_names: sim.config().types().names().to_vec(),
        }
    }

    /// The layer `z` of a 3D snapshot as a 2D snapshot (a 2D snapshot is its own layer 0).
    pub fn layer(&self, z: u32) -> SimulationSnapshot {
        let plane = self.width as usize * self.height as usize;
        let start = z.min(self.depth - 1) as usize * plane;
        SimulationSnapshot {
            depth: 1,
            lattice: self.lattice[start..start + plane].to_vec(),
            ..self.clone()
        }
    }

    /// The middle layer (`depth / 2`); the snapshot itself in 2D.
    pub fn mid_layer(&self) -> SimulationSnapshot {
        if self.depth <= 1 {
            self.clone()
        } else {
            self.layer(self.depth / 2)
        }
    }

    /// Type code of the cell at row-major site `index`.
    pub fn type_at(&self, index: usize) -> u8 {
        self.cell_types[self.lattice[index] as usize]
    }
}

fn one() -> u32 {
    1
}

fn is_one(v: &u32) -> bool {
    *v == 1
}

#[cfg(test)]
#[allow(clippy::field_reassign_with_default)]
mod tests {
    use crate::config::SimulationConfig;
    use crate::simulation::Simulation;

    #[test]
    fn snapshot_roundtrips_through_json() {
        let mut c = SimulationConfig::default();
        c.width = 30;
        c.height = 30;
        c.initialization.cell_count = 9;
        c.initialization.equilibration_mcs = 1;
        let sim = Simulation::new(c).unwrap();
        let snap = sim.snapshot();
        assert_eq!(snap.lattice.len(), 900);
        assert_eq!(snap.cell_types.len(), 10);
        assert_eq!(snap.cell_types[0], 0);
        let back: super::SimulationSnapshot =
            serde_json::from_str(&serde_json::to_string(&snap).unwrap()).unwrap();
        assert_eq!(back, snap);
        for (i, &id) in snap.lattice.iter().enumerate() {
            assert_eq!(id, sim.lattice().get(i).get());
        }
    }
}
