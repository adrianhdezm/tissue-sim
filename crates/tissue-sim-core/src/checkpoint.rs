//! Full-state checkpoints: everything a running simulation needs to continue exactly as
//! if it had never stopped (lattice, cells, random stream, counters, per-cell targets,
//! fields and links), in a small binary format.
//!
//! A snapshot (`.tsnap`) holds the lattice and the cell types, which is enough to look at
//! a state but not to continue it. A checkpoint continues it bit for bit: a run resumed
//! from a checkpoint ends in the same state, with the same digests, as the run that
//! never stopped. Long runs write one every few hours so that a stopped process costs
//! only the time since the last one.
//!
//! The format (little-endian) is the magic `TSCKPT01`, the configuration as YAML, then
//! the state. It is not stable across engine versions.

use rand_chacha::rand_core::SeedableRng;

use crate::cell::{CellId, CellType, Cells};
use crate::config::SimulationConfig;
use crate::error::{Result, SimulationError};
use crate::lattice::Lattice;
use crate::monte_carlo::{SimRng, State};
use crate::neighborhood::Neighbors;
use crate::simulation::Simulation;

const MAGIC: &[u8; 8] = b"TSCKPT01";

/// Appends little-endian values to a buffer.
#[derive(Default)]
pub(crate) struct Writer {
    pub bytes: Vec<u8>,
}

impl Writer {
    pub fn u8(&mut self, v: u8) {
        self.bytes.push(v);
    }
    pub fn u32(&mut self, v: u32) {
        self.bytes.extend_from_slice(&v.to_le_bytes());
    }
    pub fn u64(&mut self, v: u64) {
        self.bytes.extend_from_slice(&v.to_le_bytes());
    }
    pub fn f64(&mut self, v: f64) {
        self.bytes.extend_from_slice(&v.to_le_bytes());
    }
    pub fn f64s(&mut self, v: &[f64]) {
        self.u64(v.len() as u64);
        for &x in v {
            self.f64(x);
        }
    }
    pub fn bytes(&mut self, v: &[u8]) {
        self.u64(v.len() as u64);
        self.bytes.extend_from_slice(v);
    }
}

/// Reads what a [`Writer`] wrote, failing on a truncated buffer.
pub(crate) struct Reader<'a> {
    bytes: &'a [u8],
}

fn truncated() -> SimulationError {
    SimulationError::invalid("checkpoint", "is truncated or corrupt")
}

impl<'a> Reader<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        if self.bytes.len() < n {
            return Err(truncated());
        }
        let (head, tail) = self.bytes.split_at(n);
        self.bytes = tail;
        Ok(head)
    }
    pub fn u8(&mut self) -> Result<u8> {
        Ok(self.take(1)?[0])
    }
    pub fn u32(&mut self) -> Result<u32> {
        Ok(u32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    pub fn u64(&mut self) -> Result<u64> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
    pub fn f64(&mut self) -> Result<f64> {
        Ok(f64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
    /// A length of at most `limit` items, each taking at least one of the remaining
    /// bytes (so a corrupt length cannot request a huge allocation).
    pub fn len(&mut self, limit: usize) -> Result<usize> {
        let n = self.u64()?;
        if n > limit as u64 || n > self.bytes.len() as u64 {
            return Err(truncated());
        }
        Ok(n as usize)
    }
    pub fn f64s(&mut self, limit: usize) -> Result<Vec<f64>> {
        let n = self.len(limit)?;
        if n.saturating_mul(8) > self.bytes.len() {
            return Err(truncated());
        }
        (0..n).map(|_| self.f64()).collect()
    }
    pub fn bytes(&mut self) -> Result<&'a [u8]> {
        let n = self.len(self.bytes.len())?;
        self.take(n)
    }
}

impl Simulation {
    /// The complete state of the simulation, from which [`Simulation::resume`] continues
    /// it exactly. Projects with `morphogenesis` cannot be checkpointed.
    pub fn checkpoint(&self) -> Result<Vec<u8>> {
        if self.config().morphogenesis.is_some() {
            return Err(SimulationError::invalid(
                "checkpoint",
                "projects with morphogenesis cannot be checkpointed",
            ));
        }
        let mut w = Writer::default();
        w.bytes.extend_from_slice(MAGIC);
        let yaml = serde_yaml_ng::to_string(self.config())
            .map_err(|e| SimulationError::invalid("checkpoint", e.to_string()))?;
        w.bytes(yaml.as_bytes());
        for id in self.lattice().sites() {
            w.u32(id.get());
        }
        let cells = self.cells();
        w.u64(cells.len() as u64);
        for id in (0..cells.len() as u32).map(CellId::new) {
            w.u8(cells.cell_type(id).code());
            w.u32(cells.target_area(id));
        }
        let (rng, counters, model) = self.checkpoint_parts();
        w.bytes.extend_from_slice(&rng.get_seed());
        w.u64(rng.get_stream());
        w.bytes.extend_from_slice(&rng.get_word_pos().to_le_bytes());
        for c in counters {
            w.u64(c);
        }
        match model {
            Some((model, trackers)) => {
                w.u8(1);
                model.write_checkpoint(trackers, &mut w);
            }
            None => w.u8(0),
        }
        if let Some(sweep) = self.sweep() {
            w.u64(sweep.next as u64);
            for &s in &sweep.order {
                w.u32(s);
            }
        }
        Ok(w.bytes)
    }

    /// Continues a simulation from [`Simulation::checkpoint`].
    pub fn resume(bytes: &[u8]) -> Result<Simulation> {
        let mut r = Reader { bytes };
        if r.take(8)? != MAGIC {
            return Err(SimulationError::invalid(
                "checkpoint",
                "is not a TissueSim checkpoint of this version",
            ));
        }
        let yaml = std::str::from_utf8(r.bytes()?).map_err(|_| truncated())?;
        let config: SimulationConfig = serde_yaml_ng::from_str(yaml)
            .map_err(|e| SimulationError::invalid("checkpoint", e.to_string()))?;
        config.validate()?;
        let geometry = config.geometry();
        let mut lattice = Lattice::new3(config.width, config.height, config.depth);
        let mut sites = Vec::with_capacity(geometry.len());
        for _ in 0..geometry.len() {
            sites.push(r.u32()?);
        }
        let n = r.len(u32::MAX as usize)?;
        if n == 0 {
            return Err(truncated());
        }
        let mut cells = Cells::new(n as u32 - 1, CellType::Medium, 0);
        for id in (0..n as u32).map(CellId::new) {
            let code = r.u8()?;
            if code as usize >= CellType::MAX {
                return Err(truncated());
            }
            let t = CellType::new(code);
            let target = r.u32()?;
            if id.index() > 0 {
                cells.set_type(id, t);
                cells.set_target_area(id, target);
            }
        }
        for (s, &id) in sites.iter().enumerate() {
            if id as usize >= n {
                return Err(truncated());
            }
            lattice.set(s, CellId::new(id));
            cells.add_site(CellId::new(id));
        }
        let seed: [u8; 32] = r.take(32)?.try_into().unwrap();
        let mut rng = SimRng::from_seed(seed);
        rng.set_stream(r.u64()?);
        rng.set_word_pos(u128::from_le_bytes(r.take(16)?.try_into().unwrap()));
        let mut counters = [0u64; 5];
        for c in &mut counters {
            *c = r.u64()?;
        }
        let neighbors = Neighbors::new(
            &geometry,
            config.bond_order(),
            config.proposal_order(),
            config.neighbor_lookup,
        );
        let state = State {
            lattice,
            cells,
            neighbors,
            trackers: Default::default(),
            occupancy: None,
            sweep: None,
        };
        let mut sim = Simulation::from_parts(config, state, rng);
        let has_model = r.u8()? == 1;
        sim.restore_parts(counters, |model| {
            if has_model {
                model.read_checkpoint(&mut r)
            } else {
                Ok(())
            }
        })?;
        if let Some(sweep) = sim.sweep_mut() {
            let n = sweep.order.len();
            let next = r.u64()? as usize;
            if next > n {
                return Err(truncated());
            }
            sweep.next = next;
            let mut seen = vec![false; n];
            for slot in sweep.order.iter_mut() {
                let s = r.u32()? as usize;
                if s >= n || seen[s] {
                    return Err(truncated());
                }
                seen[s] = true;
                *slot = s as u32;
            }
        }
        sim.verify_invariants()
            .map_err(|e| SimulationError::invalid("checkpoint", e))?;
        Ok(sim)
    }
}
