//! Serializable lattice snapshots.

use serde::{Deserialize, Serialize};

use crate::simulation::Simulation;

/// First line of the binary snapshot encoding.
pub const BINARY_MAGIC: &[u8] = b"TISSUESIM-SNAPSHOT 1\n";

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
    /// Whether the lattice is hexagonal: the sites of an even row sit half a site to the
    /// right of those of an odd one, and every site has six nearest neighbours (omitted
    /// from the JSON of a square lattice).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub hex: bool,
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

/// Face-connected components of the sites of some cell types
/// ([`SimulationSnapshot::type_components`]).
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct TypeComponents {
    /// Sites of those types.
    pub sites: usize,
    /// Component sizes in sites, largest first.
    pub sizes: Vec<usize>,
}

impl TypeComponents {
    /// Number of components.
    pub fn count(&self) -> usize {
        self.sizes.len()
    }

    /// Components of at least `fraction` of the sites (ignores stray cells and specks).
    pub fn count_at_least(&self, fraction: f64) -> usize {
        self.sizes
            .iter()
            .filter(|&&n| n as f64 >= fraction * self.sites as f64)
            .count()
    }

    /// Fraction of the sites in the largest component (1 when connected, 0 when empty).
    pub fn largest_fraction(&self) -> f64 {
        match self.sizes.first() {
            Some(&n) => n as f64 / self.sites as f64,
            None => 0.0,
        }
    }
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
            hex: sim.config().geometry().is_hex(),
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

    /// The binary encoding used for 3D snapshots: the line [`BINARY_MAGIC`], the snapshot
    /// as JSON with an empty `lattice` on one line, then the lattice as little-endian
    /// `u32` ids in index order (4·W·H·D bytes).
    pub fn to_binary(&self) -> Vec<u8> {
        let header = serde_json::to_string(&SimulationSnapshot {
            lattice: Vec::new(),
            ..self.clone()
        })
        .expect("a snapshot serialises");
        let mut out =
            Vec::with_capacity(BINARY_MAGIC.len() + header.len() + 1 + 4 * self.lattice.len());
        out.extend_from_slice(BINARY_MAGIC);
        out.extend_from_slice(header.as_bytes());
        out.push(b'\n');
        for id in &self.lattice {
            out.extend_from_slice(&id.to_le_bytes());
        }
        out
    }

    /// Reads [`to_binary`](Self::to_binary)'s encoding.
    pub fn from_binary(bytes: &[u8]) -> std::result::Result<Self, String> {
        let rest = bytes
            .strip_prefix(BINARY_MAGIC)
            .ok_or("not a TissueSim binary snapshot")?;
        let end = rest
            .iter()
            .position(|&b| b == b'\n')
            .ok_or("truncated snapshot header")?;
        let mut snapshot: SimulationSnapshot =
            serde_json::from_slice(&rest[..end]).map_err(|e| e.to_string())?;
        let data = &rest[end + 1..];
        let n = snapshot.width as usize * snapshot.height as usize * snapshot.depth as usize;
        if data.len() != 4 * n {
            return Err(format!(
                "expected {} bytes of lattice data, found {}",
                4 * n,
                data.len()
            ));
        }
        snapshot.lattice = data
            .chunks_exact(4)
            .map(|c| u32::from_le_bytes([c[0], c[1], c[2], c[3]]))
            .collect();
        if snapshot
            .lattice
            .iter()
            .any(|&id| id as usize >= snapshot.cell_types.len())
        {
            return Err("a cell id has no type".into());
        }
        Ok(snapshot)
    }

    /// A slice through the middle of the lattice perpendicular to `axis` (0 = x, 1 = y,
    /// 2 = z) at index `at`, as a 2D snapshot. Its rows run along the remaining axes in
    /// order: (y, x) for z, (z, x) for y and (z, y) for x; i.e. its width is the first
    /// remaining axis and its height the second.
    pub fn slice(&self, axis: usize, at: u32) -> SimulationSnapshot {
        let (w, h, d) = (self.width, self.height, self.depth.max(1));
        let index = |x: u32, y: u32, z: u32| ((z * h + y) * w + x) as usize;
        let (sw, sh, lattice): (u32, u32, Vec<u32>) = match axis {
            2 => return self.layer(at),
            1 => {
                let y = at.min(h - 1);
                let mut v = Vec::with_capacity((w * d) as usize);
                for z in 0..d {
                    for x in 0..w {
                        v.push(self.lattice[index(x, y, z)]);
                    }
                }
                (w, d, v)
            }
            _ => {
                let x = at.min(w - 1);
                let mut v = Vec::with_capacity((h * d) as usize);
                for z in 0..d {
                    for y in 0..h {
                        v.push(self.lattice[index(x, y, z)]);
                    }
                }
                (h, d, v)
            }
        };
        SimulationSnapshot {
            width: sw,
            height: sh,
            depth: 1,
            lattice,
            ..self.clone()
        }
    }

    /// Connectivity of the region of sites whose type code is in `types` (code 0 is the
    /// medium): its sites grouped into face-connected components (4 neighbours in 2D, 6 in
    /// 3D; the lattice edges do not wrap). Used for the claim of Cickovski et al. (2005,
    /// Fig. 7) that the non-condensing zone of a 2D limb splits apart while a 3D one stays
    /// connected.
    pub fn type_components(&self, types: &[u8]) -> TypeComponents {
        let (w, h, d) = (
            self.width as usize,
            self.height as usize,
            self.depth.max(1) as usize,
        );
        let inside: Vec<bool> = (0..self.lattice.len())
            .map(|s| types.contains(&self.type_at(s)))
            .collect();
        let mut seen = vec![false; inside.len()];
        let mut sizes = Vec::new();
        let mut stack = Vec::new();
        for start in 0..inside.len() {
            if !inside[start] || seen[start] {
                continue;
            }
            seen[start] = true;
            stack.push(start);
            let mut size = 0usize;
            while let Some(s) = stack.pop() {
                size += 1;
                let (x, y, z) = (s % w, (s / w) % h, s / (w * h));
                let mut neighbours = [usize::MAX; 6];
                if x > 0 {
                    neighbours[0] = s - 1;
                }
                if x + 1 < w {
                    neighbours[1] = s + 1;
                }
                if y > 0 {
                    neighbours[2] = s - w;
                }
                if y + 1 < h {
                    neighbours[3] = s + w;
                }
                if z > 0 {
                    neighbours[4] = s - w * h;
                }
                if z + 1 < d {
                    neighbours[5] = s + w * h;
                }
                for n in neighbours {
                    if n != usize::MAX && inside[n] && !seen[n] {
                        seen[n] = true;
                        stack.push(n);
                    }
                }
            }
            sizes.push(size);
        }
        sizes.sort_unstable_by(|a, b| b.cmp(a));
        TypeComponents {
            sites: sizes.iter().sum(),
            sizes,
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

    fn grid(
        width: u32,
        height: u32,
        depth: u32,
        lattice: Vec<u32>,
        cell_types: Vec<u8>,
    ) -> super::SimulationSnapshot {
        super::SimulationSnapshot {
            version: String::new(),
            width,
            height,
            depth,
            seed: 0,
            mcs: 0.0,
            attempts: 0,
            annealing_mcs: 0,
            hex: false,
            lattice,
            cell_types,
            type_names: crate::cell::default_type_names(),
        }
    }

    #[test]
    fn type_components_use_face_connectivity_without_wrapping() {
        // 4 x 3 lattice: cell 1 (type 1) has two separate sites in the left column, cell 3
        // (type 1) is a bar of four on the right, cell 2 (type 2) is one site between.
        let snapshot = grid(
            4,
            3,
            1,
            vec![1, 0, 3, 3, 0, 2, 0, 3, 1, 0, 0, 3],
            vec![0, 1, 2, 1],
        );
        let c = snapshot.type_components(&[1]);
        assert_eq!(c.sizes, [4, 1, 1]);
        assert_eq!((c.sites, c.count(), c.count_at_least(0.2)), (6, 3, 1));
        assert!((c.largest_fraction() - 4.0 / 6.0).abs() < 1e-12);
        // Cell 2 touches the others only diagonally, which does not connect.
        assert_eq!(snapshot.type_components(&[1, 2]).sizes, [4, 1, 1, 1]);
        // The medium counts when asked for: (2, 1), (2, 2) and (1, 2) join; (1, 0) and
        // (0, 1) stay alone.
        assert_eq!(snapshot.type_components(&[0]).sizes, [3, 1, 1]);
        // In 3D, layers connect through faces; the edges do not wrap.
        let stacked = grid(1, 1, 3, vec![1, 0, 1], vec![0, 1]);
        assert_eq!(stacked.type_components(&[1]).sizes, [1, 1]);
        let joined = grid(1, 1, 3, vec![1, 1, 0], vec![0, 1]);
        assert_eq!(joined.type_components(&[1]).sizes, [2]);
    }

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

    #[test]
    fn binary_encoding_round_trips_and_slices_are_consistent() {
        let mut c = SimulationConfig::default();
        (c.width, c.height, c.depth) = (12, 10, 8);
        c.target_cell_area = 27;
        c.initialization.cell_count = 8;
        c.initialization.equilibration_mcs = 1;
        let snap = Simulation::new(c).unwrap().snapshot();
        let bytes = snap.to_binary();
        assert!(bytes.starts_with(super::BINARY_MAGIC));
        assert_eq!(
            super::SimulationSnapshot::from_binary(&bytes).unwrap(),
            snap
        );
        assert!(super::SimulationSnapshot::from_binary(&bytes[..bytes.len() - 1]).is_err());
        // Slices: z = layer, y = (x, z) plane, x = (y, z) plane.
        let at = |x: u32, y: u32, z: u32| snap.lattice[((z * 10 + y) * 12 + x) as usize];
        let xz = snap.slice(1, 4);
        assert_eq!((xz.width, xz.height), (12, 8));
        assert_eq!(xz.lattice[(3 * 12 + 5) as usize], at(5, 4, 3));
        let yz = snap.slice(0, 6);
        assert_eq!((yz.width, yz.height), (10, 8));
        assert_eq!(yz.lattice[(2 * 10 + 7) as usize], at(6, 7, 2));
        assert_eq!(snap.slice(2, 4), snap.mid_layer());
    }
}
