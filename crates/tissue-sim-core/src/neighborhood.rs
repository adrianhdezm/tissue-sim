//! Interaction neighbourhoods, boundary conditions and neighbour lookup, in 2D and 3D.
//!
//! The neighbourhood serves two purposes in the dynamics:
//!
//! 1. the bonds summed in the adhesion Hamiltonian (order `neighbor_order`), and
//! 2. the candidate *source* sites of a copy attempt (order `proposal_neighbor_order`,
//!    at most the bond order; by default the same).
//!
//! Every bond has weight 1 regardless of its length. Graner & Glazier (1992) use a
//! "next-nearest-neighbor square lattice", i.e. the 8-site Moore neighbourhood, and do
//! not mention distance weights, so unit weights are an implementation assumption.
//!
//! # Orders
//!
//! The neighbours of order n are every offset whose squared length is at most the n-th
//! distinct squared distance (CompuCell3D's `NeighborOrder`): 4, 8, 12, 20 sites in 2D
//! (orders 1–4) and 6, 18, 26, 32, 56 in 3D (orders 1–5). Offsets are listed in
//! lexicographic order of (dz, dy, dx). In 2D, orders 1 and 2 are exactly the von Neumann
//! and Moore lists of earlier versions, so direction draws and the summation order of ΔH
//! are unchanged (a test pins this).
//!
//! # Lookup strategies
//!
//! Both give the same neighbour list for every site, so the choice never changes a
//! trajectory (a test compares them for every order and boundary combination):
//!
//! * [`NeighborTable`] (A): every site's list, precomputed. 4·k bytes per site; fastest.
//! * [`OffsetTable`] (B): interior sites add fixed linear offsets to their index; only
//!   the shell of sites within reach of a face keeps a precomputed list. About 4 bytes
//!   per site plus the shell.
//!
//! [`NeighborLookup::Auto`] picks B in 3D, where it is both faster and 4–12× smaller
//! (the benchmark in `docs/performance.md`), and A in 2D whenever its table fits a memory
//! budget (256 MB natively, 64 MB in WebAssembly), else B.

use std::fmt;
use std::sync::Arc;

use serde::de::{self, MapAccess, Visitor};
use serde::ser::SerializeMap;
use serde::{Deserialize, Deserializer, Serialize, Serializer};

use crate::lattice::{Geometry, LatticeKind};

/// Named neighbourhoods of earlier versions (aliases for orders 1 and 2).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Neighborhood {
    /// First + second nearest neighbours (8 sites in 2D, 18 in 3D): order 2. Used by
    /// Graner & Glazier (1992).
    #[default]
    Moore,
    /// First nearest neighbours only (4 sites in 2D, 6 in 3D): order 1.
    VonNeumann,
}

impl Neighborhood {
    /// The neighbour order this name stands for.
    pub const fn order(self) -> u32 {
        match self {
            Neighborhood::Moore => 2,
            Neighborhood::VonNeumann => 1,
        }
    }
}

/// Offsets `(dx, dy)` of the 2D Moore neighbourhood (order 2), in table order.
pub const MOORE_OFFSETS: [(i32, i32); 8] = [
    (-1, -1),
    (0, -1),
    (1, -1),
    (-1, 0),
    (1, 0),
    (-1, 1),
    (0, 1),
    (1, 1),
];

/// Offsets `(dx, dy)` of the 2D von Neumann neighbourhood (order 1).
pub const VON_NEUMANN_OFFSETS: [(i32, i32); 4] = [(0, -1), (-1, 0), (1, 0), (0, 1)];

/// Highest neighbour order in 2D.
pub const MAX_ORDER_2D: u32 = 4;
/// Highest neighbour order in 3D.
pub const MAX_ORDER_3D: u32 = 5;
/// Largest neighbour count of any supported order (3D order 5).
pub const MAX_NEIGHBORS: usize = 56;

/// Offsets `[dx, dy, dz]` of neighbour order `order` in `dim` dimensions (2 or 3), in
/// lexicographic order of (dz, dy, dx). The set is symmetric under d → −d, which the
/// bond counting in `hamiltonian.rs` relies on.
pub fn offsets(dim: u32, order: u32) -> Vec<[i32; 3]> {
    debug_assert!(dim == 2 || dim == 3);
    let reach = 3;
    let zs = if dim == 3 { -reach..=reach } else { 0..=0 };
    let mut all = Vec::new();
    for dz in zs {
        for dy in -reach..=reach {
            for dx in -reach..=reach {
                if (dx, dy, dz) != (0, 0, 0) {
                    all.push([dx, dy, dz]);
                }
            }
        }
    }
    let norm = |o: &[i32; 3]| o[0] * o[0] + o[1] * o[1] + o[2] * o[2];
    let mut distances: Vec<i32> = all.iter().map(norm).collect();
    distances.sort_unstable();
    distances.dedup();
    let limit = distances[order as usize - 1];
    all.retain(|o| norm(o) <= limit);
    all
}

/// Offsets of a neighbourhood: one list for every site of a square lattice, one per row
/// parity (`y & 1`) for a hexagonal one. Both parities list the same directions in the
/// same order, so an index into one list means the same direction in the other.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum OffsetSet {
    /// The same offsets at every site.
    Uniform(Vec<[i32; 3]>),
    /// One list per row parity: `[even rows, odd rows]`.
    ByParity([Vec<[i32; 3]>; 2]),
}

impl OffsetSet {
    /// Neighbours per site.
    pub fn len(&self) -> usize {
        self.first().len()
    }

    /// Whether the neighbourhood is empty (never for a validated order).
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The offsets of an even row, which name the same directions as any other row.
    pub fn first(&self) -> &[[i32; 3]] {
        match self {
            OffsetSet::Uniform(o) => o,
            OffsetSet::ByParity([even, _]) => even,
        }
    }

    /// The offsets of row `y`.
    pub fn row(&self, y: i64) -> &[[i32; 3]] {
        match self {
            OffsetSet::Uniform(o) => o,
            OffsetSet::ByParity(by) => &by[y.rem_euclid(2) as usize],
        }
    }
}

/// Offsets of neighbour order `order` on a 2D hexagonal lattice, one list per row parity.
///
/// Site `(x, y)` sits at `(x + ½·[y even], y·√3/2)`, so the six nearest neighbours are
/// all at distance 1 and the shells are at `1, √3, 2, √7, 3, …`: 6, 6, 6, 12, 6 sites for
/// orders 1 to 5. Which `dx` reaches a neighbour one row away depends on the parity of
/// `y`, so the two lists differ; within a shell both are ordered by the direction's
/// angle, so entry `k` of one is the same direction as entry `k` of the other.
pub fn hex_offsets(order: u32) -> [Vec<[i32; 3]>; 2] {
    let reach = 2 * order as i32 + 1;
    // Real displacement of (dx, dy) from a row of parity `parity` (0 = even).
    let displacement = |parity: i32, dx: i32, dy: i32| -> (f64, f64) {
        let shift = if dy.rem_euclid(2) == 1 {
            if parity == 0 { -0.5 } else { 0.5 }
        } else {
            0.0
        };
        (dx as f64 + shift, dy as f64 * (3.0f64).sqrt() / 2.0)
    };
    let mut lists: [Vec<[i32; 3]>; 2] = [Vec::new(), Vec::new()];
    // The shells are the same for both parities, so they are found once.
    let mut shells: Vec<f64> = Vec::new();
    for dy in -reach..=reach {
        for dx in -reach..=reach {
            if (dx, dy) == (0, 0) {
                continue;
            }
            let (ex, ey) = displacement(0, dx, dy);
            let d = (ex * ex + ey * ey).sqrt();
            if !shells.iter().any(|s| (s - d).abs() < 1e-9) {
                shells.push(d);
            }
        }
    }
    shells.sort_by(|a, b| a.partial_cmp(b).expect("finite"));
    let limit = shells[order as usize - 1] + 1e-9;
    for (parity, list) in lists.iter_mut().enumerate() {
        let mut found: Vec<(f64, f64, [i32; 3])> = Vec::new();
        for dy in -reach..=reach {
            for dx in -reach..=reach {
                if (dx, dy) == (0, 0) {
                    continue;
                }
                let (ex, ey) = displacement(parity as i32, dx, dy);
                let d = (ex * ex + ey * ey).sqrt();
                if d <= limit {
                    found.push((d, ey.atan2(ex), [dx, dy, 0]));
                }
            }
        }
        // By shell, then by angle, so that the two parities agree direction for direction.
        found.sort_by(|a, b| {
            let shell = |d: f64| {
                shells
                    .iter()
                    .position(|s| (s - d).abs() < 1e-9)
                    .expect("shell")
            };
            shell(a.0)
                .cmp(&shell(b.0))
                .then(a.1.partial_cmp(&b.1).expect("finite"))
        });
        *list = found.into_iter().map(|(_, _, o)| o).collect();
    }
    debug_assert_eq!(lists[0].len(), lists[1].len());
    lists
}

/// The neighbourhood of order `order` on `geometry`.
pub fn offset_set(geometry: &Geometry, order: u32) -> OffsetSet {
    match geometry.lattice {
        LatticeKind::Square => OffsetSet::Uniform(offsets(geometry.dim(), order)),
        LatticeKind::Hexagonal => OffsetSet::ByParity(hex_offsets(order)),
    }
}

/// Where the face (order 1) neighbours sit in the neighbour list of order `order`, as
/// indices into it; empty when `order` is 1 and the lists are the same.
pub fn face_indices(geometry: &Geometry, order: u32) -> Vec<u8> {
    if order == 1 {
        return Vec::new();
    }
    let bonds = offset_set(geometry, order);
    let faces = offset_set(geometry, 1);
    select(bonds.first(), faces.first())
}

/// The positions of `wanted` in `whole`, which must contain each of them.
pub fn select(whole: &[[i32; 3]], wanted: &[[i32; 3]]) -> Vec<u8> {
    wanted
        .iter()
        .map(|o| whole.iter().position(|b| b == o).expect("subset") as u8)
        .collect()
}

/// Treatment of the lattice edges along one axis.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BoundaryCondition {
    /// The axis wraps around. With enough medium around the aggregate it never interacts
    /// with its periodic images.
    #[default]
    Periodic,
    /// Sites beyond the edge do not exist: edge sites simply have fewer bonds, and a
    /// proposal that points outside the lattice is a rejected (null) move.
    NonPeriodic,
}

/// Boundary conditions per axis. Written as one value when every axis has the same
/// condition (`periodic`), else as a map (`{x: periodic, y: periodic, z: non_periodic}`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct Boundaries {
    /// Along x (columns).
    pub x: BoundaryCondition,
    /// Along y (rows).
    pub y: BoundaryCondition,
    /// Along z (layers; irrelevant in 2D).
    pub z: BoundaryCondition,
}

impl Boundaries {
    /// The same condition on every axis.
    pub const fn uniform(condition: BoundaryCondition) -> Self {
        Self {
            x: condition,
            y: condition,
            z: condition,
        }
    }

    /// The condition along axis `axis` (0 = x, 1 = y, 2 = z).
    pub const fn axis(&self, axis: usize) -> BoundaryCondition {
        match axis {
            0 => self.x,
            1 => self.y,
            _ => self.z,
        }
    }

    /// The common condition, if every axis has the same one.
    pub fn single(&self) -> Option<BoundaryCondition> {
        (self.x == self.y && self.y == self.z).then_some(self.x)
    }
}

impl From<BoundaryCondition> for Boundaries {
    fn from(condition: BoundaryCondition) -> Self {
        Self::uniform(condition)
    }
}

impl PartialEq<BoundaryCondition> for Boundaries {
    fn eq(&self, other: &BoundaryCondition) -> bool {
        self.single() == Some(*other)
    }
}

impl Serialize for Boundaries {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        match self.single() {
            Some(c) => c.serialize(serializer),
            None => {
                let mut map = serializer.serialize_map(Some(3))?;
                map.serialize_entry("x", &self.x)?;
                map.serialize_entry("y", &self.y)?;
                map.serialize_entry("z", &self.z)?;
                map.end()
            }
        }
    }
}

impl<'de> Deserialize<'de> for Boundaries {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        struct BoundariesVisitor;
        impl<'de> Visitor<'de> for BoundariesVisitor {
            type Value = Boundaries;
            fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result {
                f.write_str("`periodic`, `non_periodic` or a map {x, y, z} of them")
            }
            fn visit_str<E: de::Error>(self, v: &str) -> Result<Boundaries, E> {
                let c = BoundaryCondition::deserialize(de::value::StrDeserializer::<E>::new(v))?;
                Ok(Boundaries::uniform(c))
            }
            fn visit_map<A: MapAccess<'de>>(self, mut access: A) -> Result<Boundaries, A::Error> {
                let mut b = Boundaries::default();
                let mut seen = [false; 3];
                while let Some(key) = access.next_key::<String>()? {
                    let i = match key.as_str() {
                        "x" => 0,
                        "y" => 1,
                        "z" => 2,
                        other => return Err(de::Error::unknown_field(other, &["x", "y", "z"])),
                    };
                    if seen[i] {
                        return Err(de::Error::duplicate_field("axis"));
                    }
                    seen[i] = true;
                    let c: BoundaryCondition = access.next_value()?;
                    match i {
                        0 => b.x = c,
                        1 => b.y = c,
                        _ => b.z = c,
                    }
                }
                Ok(b)
            }
        }
        deserializer.deserialize_any(BoundariesVisitor)
    }
}

/// How neighbour lists are looked up (never changes a trajectory).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NeighborLookup {
    /// Offsets in 3D; in 2D the full table if it fits the memory budget, else offsets.
    #[default]
    Auto,
    /// Strategy A: a precomputed list per site.
    Table,
    /// Strategy B: linear offsets for interior sites, a table for the boundary shell.
    Offsets,
}

/// Memory budget of the full neighbour table (bytes).
pub const TABLE_BUDGET: u64 = if cfg!(target_arch = "wasm32") {
    64 << 20
} else {
    256 << 20
};

/// Marker for "no neighbour in this direction" (non-periodic edges).
pub const NO_NEIGHBOR: u32 = u32::MAX;

/// Neighbour index of `(x, y, z) + o`, or [`NO_NEIGHBOR`] beyond a non-periodic edge.
fn neighbor_of(geometry: &Geometry, c: [i64; 3], o: &[i32; 3]) -> u32 {
    let dims = geometry.dims();
    let mut n = [0i64; 3];
    for a in 0..3 {
        let v = c[a] + o[a] as i64;
        let size = dims[a] as i64;
        n[a] = if (0..size).contains(&v) {
            v
        } else {
            match geometry.boundaries.axis(a) {
                BoundaryCondition::Periodic => v.rem_euclid(size),
                BoundaryCondition::NonPeriodic => return NO_NEIGHBOR,
            }
        };
    }
    ((n[2] * dims[1] as i64 + n[1]) * dims[0] as i64 + n[0]) as u32
}

/// Neighbour lookup of one strategy. `around` fills `buf` if it needs to and returns the
/// list of `site`; the hot loop is monomorphised over this trait.
pub(crate) trait Lookup {
    /// Neighbour list of `site` ([`NO_NEIGHBOR`] marks a missing neighbour).
    fn around<'a>(&'a self, site: usize, buf: &'a mut [u32; MAX_NEIGHBORS]) -> &'a [u32];
    /// Entry `k` of the neighbour list of `site`, without building the list.
    fn one(&self, site: usize, k: usize) -> u32;
}

/// Strategy A: precomputed neighbour indices, `size` entries per site, laid out
/// contiguously. Immutable and shared (`Arc`), so cloning a simulation does not copy it.
#[derive(Clone, Debug, PartialEq)]
pub struct NeighborTable {
    size: usize,
    indices: Arc<[u32]>,
}

impl NeighborTable {
    /// Builds the 2D table of a named neighbourhood with one boundary condition.
    pub fn new(
        width: u32,
        height: u32,
        neighborhood: Neighborhood,
        boundary: BoundaryCondition,
    ) -> Self {
        let geometry = Geometry::new(width, height, 1, boundary.into());
        Self::build(&geometry, &offsets(2, neighborhood.order()))
    }

    /// Builds the table of `offsets` on `geometry`.
    pub fn build(geometry: &Geometry, offsets: &[[i32; 3]]) -> Self {
        Self::build_set(geometry, &OffsetSet::Uniform(offsets.to_vec()))
    }

    /// Builds the table of a neighbourhood on `geometry`.
    pub fn build_set(geometry: &Geometry, offsets: &OffsetSet) -> Self {
        let [w, h, d] = geometry.dims();
        let mut indices = Vec::with_capacity(geometry.len() * offsets.len());
        for z in 0..d as i64 {
            for y in 0..h as i64 {
                for x in 0..w as i64 {
                    for o in offsets.row(y) {
                        indices.push(neighbor_of(geometry, [x, y, z], o));
                    }
                }
            }
        }
        Self {
            size: offsets.len(),
            indices: indices.into(),
        }
    }

    /// Neighbours per site.
    #[inline]
    pub fn size(&self) -> usize {
        self.size
    }

    /// Neighbour indices of `site` ([`NO_NEIGHBOR`] marks a missing neighbour).
    #[inline]
    pub fn of(&self, site: usize) -> &[u32] {
        let start = site * self.size;
        &self.indices[start..start + self.size]
    }

    /// Neighbour of `site` in direction `direction` (`0..size`).
    #[inline]
    pub fn get(&self, site: usize, direction: usize) -> u32 {
        self.indices[site * self.size + direction]
    }

    /// Bytes held.
    pub fn memory(&self) -> usize {
        self.indices.len() * 4
    }
}

impl Lookup for NeighborTable {
    #[inline(always)]
    fn around<'a>(&'a self, site: usize, _buf: &'a mut [u32; MAX_NEIGHBORS]) -> &'a [u32] {
        self.of(site)
    }

    #[inline(always)]
    fn one(&self, site: usize, k: usize) -> u32 {
        self.get(site, k)
    }
}

/// Slot of an interior site in [`OffsetTable`].
const INTERIOR: u32 = u32::MAX;

/// Strategy B: interior neighbours are `site + offset`; sites within reach of a face
/// (the shell) keep a precomputed list.
#[derive(Clone, Debug, PartialEq)]
pub struct OffsetTable {
    size: usize,
    linear: Arc<[i64]>,
    /// Per site: [`INTERIOR`], or the index of its list in `shell`.
    slot: Arc<[u32]>,
    shell: Arc<[u32]>,
    /// One bit per site, set for interior sites: a lookup of an interior site then
    /// touches no per-site array (the bitmap is 32 times smaller than `slot`).
    interior: Arc<[u64]>,
}

impl OffsetTable {
    /// Builds the lookup of `offsets` on `geometry`.
    pub fn build(geometry: &Geometry, offsets: &[[i32; 3]]) -> Self {
        let [w, h, d] = geometry.dims();
        let linear: Vec<i64> = offsets
            .iter()
            .map(|o| o[0] as i64 + o[1] as i64 * w as i64 + o[2] as i64 * w as i64 * h as i64)
            .collect();
        let mut reach = [0i64; 3];
        for o in offsets {
            for a in 0..3 {
                reach[a] = reach[a].max(o[a].unsigned_abs() as i64);
            }
        }
        let inside = |c: i64, a: usize, n: u32| c >= reach[a] && c < n as i64 - reach[a];
        let mut slot = Vec::with_capacity(geometry.len());
        let mut shell = Vec::new();
        let mut next = 0u32;
        for z in 0..d as i64 {
            for y in 0..h as i64 {
                for x in 0..w as i64 {
                    if inside(x, 0, w) && inside(y, 1, h) && inside(z, 2, d) {
                        slot.push(INTERIOR);
                    } else {
                        slot.push(next);
                        next += 1;
                        for o in offsets {
                            shell.push(neighbor_of(geometry, [x, y, z], o));
                        }
                    }
                }
            }
        }
        let mut interior = vec![0u64; slot.len().div_ceil(64)];
        for (s, &v) in slot.iter().enumerate() {
            if v == INTERIOR {
                interior[s / 64] |= 1 << (s % 64);
            }
        }
        Self {
            size: offsets.len(),
            linear: linear.into(),
            slot: slot.into(),
            shell: shell.into(),
            interior: interior.into(),
        }
    }

    /// Bytes held.
    pub fn memory(&self) -> usize {
        self.linear.len() * 8 + self.slot.len() * 4 + self.shell.len() * 4 + self.interior.len() * 8
    }

    #[inline(always)]
    fn is_interior(&self, site: usize) -> bool {
        self.interior[site / 64] >> (site % 64) & 1 == 1
    }
}

impl Lookup for OffsetTable {
    #[inline(always)]
    fn around<'a>(&'a self, site: usize, buf: &'a mut [u32; MAX_NEIGHBORS]) -> &'a [u32] {
        if self.is_interior(site) {
            let base = site as i64;
            for (b, &o) in buf.iter_mut().zip(self.linear.iter()) {
                *b = (base + o) as u32;
            }
            &buf[..self.size]
        } else {
            let start = self.slot[site] as usize * self.size;
            &self.shell[start..start + self.size]
        }
    }

    #[inline(always)]
    fn one(&self, site: usize, k: usize) -> u32 {
        if self.is_interior(site) {
            (site as i64 + self.linear[k]) as u32
        } else {
            self.shell[self.slot[site] as usize * self.size + k]
        }
    }
}

/// The bond lookup of a simulation, in one of the two strategies.
#[derive(Clone, Debug, PartialEq)]
pub enum Bonds {
    /// Strategy A.
    Table(NeighborTable),
    /// Strategy B.
    Offsets(OffsetTable),
}

/// Bond neighbours and copy proposals of a simulation.
#[derive(Clone, Debug, PartialEq)]
pub struct Neighbors {
    bonds: Bonds,
    /// For each proposal direction, its index in the bond list; empty when proposals
    /// use the bond list itself.
    proposals: Arc<[u8]>,
    proposal_count: usize,
}

impl Neighbors {
    /// Bond neighbours of order `order` and proposals of order `proposal_order` (≤
    /// `order`), looked up with `lookup`.
    pub fn new(
        geometry: &Geometry,
        order: u32,
        proposal_order: u32,
        lookup: NeighborLookup,
    ) -> Self {
        let dim = geometry.dim();
        let bond_offsets = offset_set(geometry, order);
        let table_bytes = geometry.len() as u64 * bond_offsets.len() as u64 * 4;
        let use_table = match lookup {
            NeighborLookup::Table => true,
            // A hexagonal lattice has no fixed linear offset: its neighbours depend on
            // the row's parity, so only the full table can hold them.
            NeighborLookup::Offsets => geometry.is_hex(),
            // Offsets are faster in 3D at every order measured (`docs/performance.md`).
            NeighborLookup::Auto => geometry.is_hex() || (dim == 2 && table_bytes <= TABLE_BUDGET),
        };
        let bonds = if use_table {
            Bonds::Table(NeighborTable::build_set(geometry, &bond_offsets))
        } else {
            Bonds::Offsets(OffsetTable::build(geometry, bond_offsets.first()))
        };
        let (proposals, proposal_count) = if proposal_order == order {
            (Vec::new(), bond_offsets.len())
        } else {
            let p = offset_set(geometry, proposal_order);
            let map = select(bond_offsets.first(), p.first());
            (map, p.len())
        };
        Self {
            bonds,
            proposals: proposals.into(),
            proposal_count,
        }
    }

    /// The 2D neighbours of a named neighbourhood with one boundary condition (bonds and
    /// proposals of the same order, full table).
    pub fn plane(
        width: u32,
        height: u32,
        neighborhood: Neighborhood,
        boundary: BoundaryCondition,
    ) -> Self {
        let geometry = Geometry::new(width, height, 1, boundary.into());
        let order = neighborhood.order();
        Self::new(&geometry, order, order, NeighborLookup::Table)
    }

    /// The bond lookup.
    #[inline]
    pub fn bonds(&self) -> &Bonds {
        &self.bonds
    }

    /// Proposal directions as indices into the bond list (empty: the bond list itself).
    #[inline]
    pub fn proposal_map(&self) -> &Arc<[u8]> {
        &self.proposals
    }

    /// Number of proposal directions.
    #[inline]
    pub fn proposal_count(&self) -> usize {
        self.proposal_count
    }

    /// Bond neighbours per site.
    #[inline]
    pub fn size(&self) -> usize {
        match &self.bonds {
            Bonds::Table(t) => t.size(),
            Bonds::Offsets(t) => t.size,
        }
    }

    /// Bond neighbours of `site` (written into `buf` if needed).
    #[inline]
    pub fn of<'a>(&'a self, site: usize, buf: &'a mut [u32; MAX_NEIGHBORS]) -> &'a [u32] {
        match &self.bonds {
            Bonds::Table(t) => t.of(site),
            Bonds::Offsets(t) => t.around(site, buf),
        }
    }

    /// Bond neighbour of `site` in direction `direction`.
    pub fn get(&self, site: usize, direction: usize) -> u32 {
        let mut buf = [0; MAX_NEIGHBORS];
        self.of(site, &mut buf)[direction]
    }

    /// Source site of proposal direction `direction` from `site`.
    pub fn proposal(&self, site: usize, direction: usize) -> u32 {
        let d = if self.proposals.is_empty() {
            direction
        } else {
            self.proposals[direction] as usize
        };
        self.get(site, d)
    }

    /// Bytes held by the lookup.
    pub fn memory(&self) -> usize {
        match &self.bonds {
            Bonds::Table(t) => t.memory(),
            Bonds::Offsets(t) => t.memory(),
        }
    }

    /// Whether the full table is used.
    pub fn is_table(&self) -> bool {
        matches!(self.bonds, Bonds::Table(_))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn neighbour_counts_by_order() {
        let counts2: Vec<usize> = (1..=MAX_ORDER_2D).map(|o| offsets(2, o).len()).collect();
        assert_eq!(counts2, [4, 8, 12, 20]);
        let counts3: Vec<usize> = (1..=MAX_ORDER_3D).map(|o| offsets(3, o).len()).collect();
        assert_eq!(counts3, [6, 18, 26, 32, 56]);
        assert_eq!(offsets(3, MAX_ORDER_3D).len(), MAX_NEIGHBORS);
    }

    #[test]
    fn two_d_orders_one_and_two_are_the_legacy_lists() {
        let as2 =
            |o: u32| -> Vec<(i32, i32)> { offsets(2, o).iter().map(|v| (v[0], v[1])).collect() };
        assert_eq!(as2(1), VON_NEUMANN_OFFSETS);
        assert_eq!(as2(2), MOORE_OFFSETS);
    }

    #[test]
    fn offsets_are_symmetric_lexicographic_and_exclude_origin() {
        for (dim, max) in [(2, MAX_ORDER_2D), (3, MAX_ORDER_3D)] {
            for order in 1..=max {
                let o = offsets(dim, order);
                for v in &o {
                    assert_ne!(*v, [0, 0, 0]);
                    assert!(o.contains(&[-v[0], -v[1], -v[2]]));
                }
                let keys: Vec<_> = o.iter().map(|v| (v[2], v[1], v[0])).collect();
                assert!(keys.windows(2).all(|w| w[0] < w[1]));
                // Each order contains the lower ones.
                if order > 1 {
                    assert!(offsets(dim, order - 1).iter().all(|v| o.contains(v)));
                }
            }
        }
    }

    #[test]
    fn periodic_wraps_corners() {
        let t = NeighborTable::new(4, 3, Neighborhood::Moore, BoundaryCondition::Periodic);
        // site (0,0): (-1,-1) wraps to (3,2) = 2*4+3 = 11
        assert_eq!(t.get(0, 0), 11);
        // (1,1) offset from (0,0) is (1,1) = 5
        assert_eq!(t.get(0, 7), 5);
        // site (3,2) = 11, offset (1,1) wraps to (0,0)
        assert_eq!(t.get(11, 7), 0);
        assert!(t.of(5).iter().all(|&n| n != NO_NEIGHBOR));
    }

    #[test]
    fn non_periodic_marks_missing_neighbours() {
        let t = NeighborTable::new(4, 3, Neighborhood::Moore, BoundaryCondition::NonPeriodic);
        let corner = t.of(0);
        assert_eq!(corner.iter().filter(|&&n| n != NO_NEIGHBOR).count(), 3);
        let interior = t.of(5); // (1,1)
        assert_eq!(interior.iter().filter(|&&n| n != NO_NEIGHBOR).count(), 8);
        let edge = t.of(1); // (1,0)
        assert_eq!(edge.iter().filter(|&&n| n != NO_NEIGHBOR).count(), 5);
    }

    fn every_boundary() -> Vec<Boundaries> {
        use BoundaryCondition::{NonPeriodic as N, Periodic as P};
        let mut out = Vec::new();
        for x in [P, N] {
            for y in [P, N] {
                for z in [P, N] {
                    out.push(Boundaries { x, y, z });
                }
            }
        }
        out
    }

    #[test]
    fn neighbour_relation_is_symmetric_in_2d_and_3d() {
        for b in every_boundary() {
            for (dim, max) in [(2, MAX_ORDER_2D), (3, MAX_ORDER_3D)] {
                let d = if dim == 3 { 6 } else { 1 };
                let g = Geometry::new(7, 6, d, b);
                for order in 1..=max {
                    let t = NeighborTable::build(&g, &offsets(dim, order));
                    for s in 0..g.len() {
                        for &m in t.of(s) {
                            if m != NO_NEIGHBOR {
                                assert!(t.of(m as usize).contains(&(s as u32)));
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn offset_lookup_equals_the_table() {
        let mut buf = [0; MAX_NEIGHBORS];
        for b in every_boundary() {
            for (dim, max, dims) in [
                (2, MAX_ORDER_2D, [9, 7, 1]),
                (3, MAX_ORDER_3D, [8, 7, 6]),
                (3, 3, [3, 4, 5]),
            ] {
                let g = Geometry::new(dims[0], dims[1], dims[2], b);
                for order in 1..=max {
                    let o = offsets(dim, order);
                    let (a, c) = (NeighborTable::build(&g, &o), OffsetTable::build(&g, &o));
                    for s in 0..g.len() {
                        assert_eq!(
                            a.of(s),
                            c.around(s, &mut buf),
                            "{b:?} order {order} site {s}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn proposals_map_into_the_bond_list() {
        let g = Geometry::new(6, 6, 6, Boundaries::default());
        let n = Neighbors::new(&g, 3, 1, NeighborLookup::Table);
        assert_eq!(n.size(), 26);
        assert_eq!(n.proposal_count(), 6);
        let site = g.index(3, 3, 3);
        let mut faces: Vec<u32> = (0..6).map(|d| n.proposal(site, d)).collect();
        faces.sort_unstable();
        let mut expected = [
            g.index(3, 3, 2),
            g.index(3, 2, 3),
            g.index(2, 3, 3),
            g.index(4, 3, 3),
            g.index(3, 4, 3),
            g.index(3, 3, 4),
        ];
        expected.sort_unstable();
        assert_eq!(
            faces,
            expected.iter().map(|&i| i as u32).collect::<Vec<_>>()
        );
    }

    #[test]
    fn offsets_use_far_less_memory_in_3d() {
        let g = Geometry::new(64, 64, 64, Boundaries::default());
        let o = offsets(3, 3);
        let (a, b) = (NeighborTable::build(&g, &o), OffsetTable::build(&g, &o));
        assert!(
            b.memory() * 3 < a.memory(),
            "{} vs {}",
            b.memory(),
            a.memory()
        );
    }

    #[test]
    fn boundaries_serialise_as_one_value_or_a_map() {
        let single: Boundaries = serde_json::from_str(r#""non_periodic""#).unwrap();
        assert_eq!(single, BoundaryCondition::NonPeriodic);
        assert_eq!(serde_json::to_string(&single).unwrap(), r#""non_periodic""#);
        let mixed: Boundaries = serde_json::from_str(r#"{"z": "non_periodic"}"#).unwrap();
        assert_eq!(mixed.x, BoundaryCondition::Periodic);
        assert_eq!(mixed.z, BoundaryCondition::NonPeriodic);
        assert_eq!(
            serde_json::to_string(&mixed).unwrap(),
            r#"{"x":"periodic","y":"periodic","z":"non_periodic"}"#
        );
        assert!(serde_json::from_str::<Boundaries>(r#"{"w": "periodic"}"#).is_err());
        let yaml: Boundaries = serde_yaml_ng::from_str("x: non_periodic\ny: periodic\n").unwrap();
        assert_eq!(yaml.x, BoundaryCondition::NonPeriodic);
    }
}
