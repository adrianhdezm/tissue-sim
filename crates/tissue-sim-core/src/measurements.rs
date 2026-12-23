//! Scientific observables.
//!
//! # Boundary-length estimator
//!
//! Graner & Glazier (1992) do not state how boundary lengths were measured. TissueSim
//! uses the discrete **Cauchy–Crofton** estimator on the 8-neighbour pair graph:
//!
//! ```text
//! L = w_a · (# axially adjacent site pairs in different cells)
//!   + w_d · (# diagonally adjacent site pairs in different cells)
//! w_a = π/8 ≈ 0.3927,   w_d = π/(8√2) ≈ 0.2777
//! ```
//!
//! A straight boundary of length ℓ at angle θ is crossed by ℓ(|cos θ| + |sin θ|) axial and
//! ℓ(|cos θ − sin θ| + |cos θ + sin θ|) diagonal pairs. With these weights the estimate is
//! unbiased on average over orientations, gives the *same* response at 0° and 45° (the
//! directions the lattice favours; 0.948 ℓ) and deviates by at most ±5.2% at any angle.
//! Pair counting cannot see two boundaries crossed by one diagonal pair, so junctions are
//! slightly under-counted (a few per cent for cells of ~40 sites).
//!
//! This is a *measurement* convention, independent of the interaction neighbourhood: it is
//! the same whether the Hamiltonian uses Moore or von Neumann bonds and every pair has its
//! own weight here, whereas every bond has weight 1 in H. A plain count of axial pairs
//! (pixel edges) was rejected because it measures L1 length — it reports a *longer*
//! perimeter for a disc than for the square it rounds from.
//!
//! Pairs are categorised by the types of the two cells (dark–dark, light–light,
//! dark–light, dark–medium, light–medium); pairs inside one cell are not boundary.
//! Periodic pairs follow the configured boundary condition.
//!
//! Cell contacts for the neighbour-number statistics use axial pairs only (cells sharing an
//! edge), so cells touching at a single corner are not neighbours. The `*_moore` columns
//! repeat the statistics with every pair of the estimator as a contact (8 neighbours in
//! 2D, 26 in 3D), so cells touching at a corner count too: the convention of the
//! Glazier & Graner (1993) comparisons.
//!
//! # Bond counts
//!
//! The `bonds_<a>_<b>` columns count the *mismatched bonds* of each category: unordered
//! site pairs of the estimator's neighbourhood (8 neighbours in 2D, 26 in 3D) whose sites
//! belong to different cells, each pair once, without weights. This is the total
//! boundary length in the units of Glazier & Graner (1993, Figs. 5a, 8a, 13a). The
//! Crofton `boundary_*` columns are weighted sums of the same pairs.
//!
//! # 3D lattices
//!
//! On a 3D lattice the `boundary_*` columns are interface *areas* (and
//! `aggregate_perimeter` the aggregate's surface area), from the Crofton estimator on the
//! 26-neighbour pair graph:
//!
//! ```text
//! S = w_f · #face pairs + w_e · #edge pairs + w_c · #corner pairs   (in different cells)
//! w_f ≈ 0.14524, w_e ≈ 0.12182, w_c ≈ 0.07658
//! ```
//!
//! A plane with unit normal n is crossed, per unit area, by Σ_e |n·e| pairs of each
//! class (e over half of the class's offsets). The weights make the estimate unbiased on
//! average over orientations (the mean of |n·e| is |e|/2) and give the same response,
//! 0.939, to planes normal to the axes, the face diagonals and the body diagonals. The
//! response lies within −6.1% / +2.7% of the true area at every orientation (unit
//! tests). Contacts and fragmentation use face adjacency (6-connectivity); areas are
//! volumes.
//!
//! # Required vs optional observables
//!
//! Fields documented as *extension* (neighbour-number statistics and fragmented cells) are
//! extensions beyond the observables of the original model.

use serde::ser::SerializeMap;
use serde::{Serialize, Serializer};

use crate::cell::{CellId, CellType, CellTypes};
use crate::lattice::Geometry;
use crate::neighborhood::BoundaryCondition;
use crate::simulation::Simulation;

/// Snapshot of every observable at one instant.
///
/// Per-type observables have one column per declared cell type, named after it. For the
/// default types (`dark`, `light`) the columns are, in order:
///
/// ```text
/// dark_cells, light_cells, …, mean_area_dark, mean_area_light,
/// boundary_dark_dark, boundary_light_light, boundary_dark_light,
/// boundary_dark_medium, boundary_light_medium, boundary_total,
/// fraction_dark_dark, …, fraction_light_medium
/// ```
///
/// With more types, boundary categories list homotypic pairs in declaration order, then
/// heterotypic pairs `a < b` in declaration order, then type–medium pairs.
#[derive(Clone, Debug, PartialEq)]
pub struct Measurements {
    /// Monte Carlo time (MCS) since the start of sorting.
    pub mcs: f64,
    /// Copy attempts since t = 0.
    pub attempts: u64,
    /// Accepted copies since t = 0.
    pub accepted: u64,
    /// Cumulative acceptance rate `accepted / attempts` (0 before any attempt).
    pub acceptance_rate: f64,
    /// Zero-temperature annealing MCS applied before measuring (0 = raw state).
    pub annealing_mcs: u32,
    /// Temperature of the measured state's dynamics.
    pub temperature: f64,
    /// Area-constraint strength λ.
    pub lambda_area: f64,

    /// Total Hamiltonian.
    pub energy_total: f64,
    /// Adhesion term.
    pub energy_adhesion: f64,
    /// Area-constraint term.
    pub energy_area: f64,

    /// Cells occupying at least one site.
    pub active_cells: u32,
    /// Active cells per type, in declaration order (`<type>_cells`).
    pub cells_by_type: Vec<u32>,
    /// Cells whose area reached zero.
    pub disappeared_cells: u32,
    /// Mean area of active cells.
    pub mean_area: f64,
    /// Population variance of active-cell areas.
    pub area_variance: f64,
    /// Mean area of the active cells of each type, 0 if none (`mean_area_<type>`).
    pub mean_area_by_type: Vec<f64>,

    /// Boundary length per category, in [`boundary_categories`] order
    /// (`boundary_<a>_<b>`).
    pub boundaries: Vec<f64>,
    /// Sum of every category.
    pub boundary_total: f64,
    /// Each boundary over the total, 0 if the total is 0 (`fraction_<a>_<b>`).
    pub fractions: Vec<f64>,

    /// Sites not occupied by the medium.
    pub aggregate_area: u64,
    /// Aggregate–medium boundary length (the sum of the type–medium categories).
    pub aggregate_perimeter: f64,

    /// *Extension.* Active cells with no medium contact.
    pub interior_cells: u32,
    /// *Extension.* Mean number of distinct neighbouring cells of interior cells (⟨n⟩;
    /// 6 for an ideal simply connected pattern with threefold vertices).
    pub mean_neighbors: f64,
    /// *Extension.* Second moment μ₂ = ⟨(n − ⟨n⟩)²⟩ over interior cells.
    pub neighbor_mu2: f64,
    /// *Extension.* Cells whose sites form more than one 4-connected component.
    pub fragmented_cells: u32,

    /// Mismatched bonds per category, in [`boundary_categories`] order
    /// (`bonds_<a>_<b>`; see the module documentation).
    pub bonds: Vec<u64>,
    /// Sum of every bond category.
    pub bonds_total: u64,
    /// *Extension.* Third central moment μ₃ = ⟨(n − ⟨n⟩)³⟩ over interior cells.
    pub neighbor_mu3: f64,
    /// *Extension.* Fourth central moment μ₄ = ⟨(n − ⟨n⟩)⁴⟩ over interior cells.
    pub neighbor_mu4: f64,
    /// *Extension.* Neighbour-number statistics with corner contacts
    /// (`interior_cells_moore`, `mean_neighbors_moore`, `neighbor_mu2_moore`, …).
    pub moore: NeighborStatistics,

    /// Names of the biological cell types, in declaration order.
    types: Vec<String>,
}

/// Distribution of the number of distinct neighbouring cells over interior cells (cells
/// with no medium contact).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct NeighborStatistics {
    /// Interior cells.
    pub cells: u32,
    /// Mean neighbour number ⟨n⟩.
    pub mean: f64,
    /// Central moments μ₂, μ₃, μ₄ of n.
    pub mu: [f64; 3],
}

impl NeighborStatistics {
    /// Statistics of the neighbour numbers `counts`.
    fn of(counts: &[f64]) -> Self {
        let len = counts.len() as f64;
        let mean = ratio(counts.iter().sum(), len);
        let moment = |k: i32| ratio(counts.iter().map(|n| (n - mean).powi(k)).sum(), len);
        Self {
            cells: counts.len() as u32,
            mean,
            // μ₂ as a product, as computed before the higher moments were added.
            mu: [
                ratio(counts.iter().map(|n| (n - mean) * (n - mean)).sum(), len),
                moment(3),
                moment(4),
            ],
        }
    }
}

/// Neighbour numbers of the active interior cells, given each cell's list of contacts
/// (sorted and deduplicated in place).
fn interior_neighbor_counts(sim: &Simulation, contacts: &mut [Vec<u32>]) -> Vec<f64> {
    let cells = sim.cells();
    let mut counts = Vec::new();
    for id in cells.ids() {
        if !cells.is_active(id) {
            continue;
        }
        let list = &mut contacts[id.index()];
        list.sort_unstable();
        list.dedup();
        if list.first() != Some(&CellId::MEDIUM.get()) {
            counts.push(list.len() as f64);
        }
    }
    counts
}

/// The boundary categories of `types`: homotypic pairs in declaration order, heterotypic
/// pairs `a < b`, then type–medium pairs (`(t, medium)`).
pub fn boundary_categories(types: &CellTypes) -> Vec<(CellType, CellType)> {
    let bio: Vec<CellType> = types.biological().collect();
    let mut out: Vec<(CellType, CellType)> = bio.iter().map(|&t| (t, t)).collect();
    for (i, &a) in bio.iter().enumerate() {
        for &b in &bio[i + 1..] {
            out.push((a, b));
        }
    }
    out.extend(bio.iter().map(|&t| (t, CellType::Medium)));
    out
}

/// A column value: integer counters are written as JSON integers.
#[derive(Clone, Copy)]
enum Value {
    Real(f64),
    Count(u64),
}

impl Value {
    fn as_f64(self) -> f64 {
        match self {
            Value::Real(v) => v,
            Value::Count(v) => v as f64,
        }
    }
}

impl Measurements {
    /// Computes every observable of `sim`.
    pub fn compute(sim: &Simulation) -> Self {
        let lattice = sim.lattice();
        let cells = sim.cells();
        let energy = sim.energy();
        let geometry = sim.config().geometry();
        let [
            (axial_half, axial_weight),
            (diagonal_half, diagonal_weight),
            (corner_half, corner_weight),
        ] = estimator(&geometry);
        let types = sim.types();
        let n = types.len();

        // Cell populations and areas.
        let (mut active, mut gone) = (0u32, 0u32);
        let (mut sum, mut sum_sq) = (0.0, 0.0);
        let mut count = vec![0u32; n];
        let mut type_sum = vec![0.0; n];
        for id in cells.ids() {
            let a = cells.area(id) as f64;
            if a == 0.0 {
                gone += 1;
                continue;
            }
            active += 1;
            sum += a;
            sum_sq += a * a;
            let t = cells.cell_type(id);
            debug_assert!(t != CellType::Medium, "only id 0 is medium");
            count[t.index() - 1] += 1;
            type_sum[t.index() - 1] += a;
        }
        let mean = ratio(sum, active as f64);
        let variance = if active > 0 {
            (sum_sq / active as f64 - mean * mean).max(0.0)
        } else {
            0.0
        };

        // Boundary lengths (weighted 8-neighbour pairs) and contact graph (axial pairs).
        let mut axial = [[0u64; CellType::MAX]; CellType::MAX];
        let mut diagonal = [[0u64; CellType::MAX]; CellType::MAX];
        let mut corner = [[0u64; CellType::MAX]; CellType::MAX];
        let mut contacts: Vec<Vec<u32>> = vec![Vec::new(); cells.len()];
        // Contacts through any pair of the estimator, corners included.
        let mut moore: Vec<Vec<u32>> = vec![Vec::new(); cells.len()];
        let mut touch = |ia: CellId, ib: CellId| {
            moore[ia.index()].push(ib.get());
            moore[ib.index()].push(ia.get());
        };
        let tally = |a: usize, b: usize, counts: &mut [[u64; CellType::MAX]; CellType::MAX]| {
            let (ia, ib) = (lattice.get(a), lattice.get(b));
            if ia == ib {
                return None;
            }
            let (ta, tb) = (cells.cell_type(ia).index(), cells.cell_type(ib).index());
            counts[ta.min(tb)][ta.max(tb)] += 1;
            Some((ia, ib))
        };
        for_each_pair(&geometry, axial_half, |a, b| {
            if let Some((ia, ib)) = tally(a, b, &mut axial) {
                contacts[ia.index()].push(ib.get());
                contacts[ib.index()].push(ia.get());
                touch(ia, ib);
            }
        });
        for_each_pair(&geometry, diagonal_half, |a, b| {
            if let Some((ia, ib)) = tally(a, b, &mut diagonal) {
                touch(ia, ib);
            }
        });
        for_each_pair(&geometry, corner_half, |a, b| {
            if let Some((ia, ib)) = tally(a, b, &mut corner) {
                touch(ia, ib);
            }
        });
        let length = |a: CellType, b: CellType| {
            let (i, j) = (a.index().min(b.index()), a.index().max(b.index()));
            let planar =
                axial_weight * axial[i][j] as f64 + diagonal_weight * diagonal[i][j] as f64;
            if corner_half.0.is_empty() {
                planar
            } else {
                planar + corner_weight * corner[i][j] as f64
            }
        };
        let categories = boundary_categories(&types);
        let boundaries: Vec<f64> = categories.iter().map(|&(a, b)| length(a, b)).collect();
        // Summed left to right, as the legacy `dd + ll + dl + dm + lm`.
        let total = boundaries.iter().fold(0.0, |acc, b| acc + b);
        let fractions = boundaries.iter().map(|&b| ratio(b, total)).collect();
        let perimeter = boundaries[boundaries.len() - n..]
            .iter()
            .fold(0.0, |acc, b| acc + b);
        let bonds: Vec<u64> = categories
            .iter()
            .map(|&(a, b)| {
                let (i, j) = (a.index().min(b.index()), a.index().max(b.index()));
                axial[i][j] + diagonal[i][j] + corner[i][j]
            })
            .collect();

        // Neighbour-number statistics of interior cells.
        let stats = NeighborStatistics::of(&interior_neighbor_counts(sim, &mut contacts));
        let moore = NeighborStatistics::of(&interior_neighbor_counts(sim, &mut moore));

        Self {
            mcs: sim.mcs(),
            attempts: sim.attempts(),
            accepted: sim.accepted(),
            acceptance_rate: ratio(sim.accepted() as f64, sim.attempts() as f64),
            annealing_mcs: sim.annealing_mcs(),
            temperature: sim.temperature(),
            lambda_area: sim.lambda_area(),
            energy_total: energy.total(),
            energy_adhesion: energy.adhesion,
            energy_area: energy.area,
            active_cells: active,
            mean_area_by_type: (0..n)
                .map(|i| ratio(type_sum[i], count[i] as f64))
                .collect(),
            cells_by_type: count,
            disappeared_cells: gone,
            mean_area: mean,
            area_variance: variance,
            boundaries,
            boundary_total: total,
            fractions,
            aggregate_area: lattice.len() as u64 - cells.area(CellId::MEDIUM) as u64,
            aggregate_perimeter: perimeter,
            interior_cells: stats.cells,
            mean_neighbors: stats.mean,
            neighbor_mu2: stats.mu[0],
            fragmented_cells: fragmented_cells(sim),
            bonds_total: bonds.iter().sum(),
            bonds,
            neighbor_mu3: stats.mu[1],
            neighbor_mu4: stats.mu[2],
            moore,
            types: types.names().to_vec(),
        }
    }

    /// Names of the biological cell types the per-type columns refer to.
    pub fn type_names(&self) -> &[String] {
        &self.types
    }

    /// Column names for the cell types `types`, in the order of [`Measurements::values`].
    pub fn columns_for(types: &CellTypes) -> Vec<String> {
        let names: Vec<String> = types
            .biological()
            .map(|t| types.name(t).to_owned())
            .collect();
        let pairs: Vec<String> = boundary_categories(types)
            .iter()
            .map(|&(a, b)| format!("{}_{}", types.name(a), types.name(b)))
            .collect();
        let mut cols: Vec<String> = Vec::new();
        let mut push = |s: &str| cols.push(s.to_owned());
        for c in [
            "mcs",
            "attempts",
            "accepted",
            "acceptance_rate",
            "annealing_mcs",
            "temperature",
            "lambda_area",
            "energy_total",
            "energy_adhesion",
            "energy_area",
            "active_cells",
        ] {
            push(c);
        }
        for t in &names {
            push(&format!("{t}_cells"));
        }
        for c in ["disappeared_cells", "mean_area", "area_variance"] {
            push(c);
        }
        for t in &names {
            push(&format!("mean_area_{t}"));
        }
        for p in &pairs {
            push(&format!("boundary_{p}"));
        }
        push("boundary_total");
        for p in &pairs {
            push(&format!("fraction_{p}"));
        }
        for c in [
            "aggregate_area",
            "aggregate_perimeter",
            "interior_cells",
            "mean_neighbors",
            "neighbor_mu2",
            "fragmented_cells",
        ] {
            push(c);
        }
        for p in &pairs {
            push(&format!("bonds_{p}"));
        }
        for c in [
            "bonds_total",
            "neighbor_mu3",
            "neighbor_mu4",
            "interior_cells_moore",
            "mean_neighbors_moore",
            "neighbor_mu2_moore",
            "neighbor_mu3_moore",
            "neighbor_mu4_moore",
        ] {
            push(c);
        }
        cols
    }

    /// Column names of the default cell types (`dark`, `light`).
    pub fn default_columns() -> Vec<String> {
        Self::columns_for(&CellTypes::default())
    }

    /// Column names of this snapshot, in the order of [`Measurements::values`].
    pub fn columns(&self) -> Vec<String> {
        Self::columns_for(&CellTypes::new(self.types.clone()))
    }

    fn raw_values(&self) -> Vec<Value> {
        use Value::{Count, Real};
        let mut v = vec![
            Real(self.mcs),
            Count(self.attempts),
            Count(self.accepted),
            Real(self.acceptance_rate),
            Count(self.annealing_mcs as u64),
            Real(self.temperature),
            Real(self.lambda_area),
            Real(self.energy_total),
            Real(self.energy_adhesion),
            Real(self.energy_area),
            Count(self.active_cells as u64),
        ];
        v.extend(self.cells_by_type.iter().map(|&c| Count(c as u64)));
        v.extend([
            Count(self.disappeared_cells as u64),
            Real(self.mean_area),
            Real(self.area_variance),
        ]);
        v.extend(self.mean_area_by_type.iter().map(|&a| Real(a)));
        v.extend(self.boundaries.iter().map(|&b| Real(b)));
        v.push(Real(self.boundary_total));
        v.extend(self.fractions.iter().map(|&f| Real(f)));
        v.extend([
            Count(self.aggregate_area),
            Real(self.aggregate_perimeter),
            Count(self.interior_cells as u64),
            Real(self.mean_neighbors),
            Real(self.neighbor_mu2),
            Count(self.fragmented_cells as u64),
        ]);
        v.extend(self.bonds.iter().map(|&b| Count(b)));
        v.extend([
            Count(self.bonds_total),
            Real(self.neighbor_mu3),
            Real(self.neighbor_mu4),
            Count(self.moore.cells as u64),
            Real(self.moore.mean),
            Real(self.moore.mu[0]),
            Real(self.moore.mu[1]),
            Real(self.moore.mu[2]),
        ]);
        v
    }

    /// Values as `f64`, in the order of [`Measurements::columns`]. Integer counters are
    /// exact up to 2^53.
    pub fn values(&self) -> Vec<f64> {
        self.raw_values().into_iter().map(Value::as_f64).collect()
    }

    /// The value of one column, if it exists.
    pub fn get(&self, column: &str) -> Option<f64> {
        let i = self.columns().iter().position(|c| c == column)?;
        Some(self.values()[i])
    }

    /// CSV header line of the default cell types (no trailing newline).
    pub fn csv_header() -> String {
        Self::default_columns().join(",")
    }

    /// CSV header line for the cell types `types` (no trailing newline).
    pub fn csv_header_for(types: &CellTypes) -> String {
        Self::columns_for(types).join(",")
    }

    /// CSV data line (no trailing newline).
    pub fn csv_row(&self) -> String {
        self.values()
            .iter()
            .map(|v| v.to_string())
            .collect::<Vec<_>>()
            .join(",")
    }

    /// Sum of the normalised boundary fractions (1 whenever the total is non-zero).
    pub fn fraction_sum(&self) -> f64 {
        self.fractions.iter().fold(0.0, |acc, f| acc + f)
    }
}

impl Serialize for Measurements {
    /// A flat object whose keys are [`Measurements::columns`], in order.
    fn serialize<S: Serializer>(&self, serializer: S) -> std::result::Result<S::Ok, S::Error> {
        let cols = self.columns();
        let vals = self.raw_values();
        let mut map = serializer.serialize_map(Some(cols.len()))?;
        for (k, v) in cols.iter().zip(vals) {
            match v {
                Value::Real(x) => map.serialize_entry(k, &x)?,
                Value::Count(x) => map.serialize_entry(k, &x)?,
            }
        }
        map.end()
    }
}

fn ratio(numerator: f64, denominator: f64) -> f64 {
    if denominator > 0.0 {
        numerator / denominator
    } else {
        0.0
    }
}

/// Weight of an axially adjacent pair in the boundary-length estimator (π/8).
pub const AXIAL_WEIGHT: f64 = std::f64::consts::PI / 8.0;
/// Weight of a diagonally adjacent pair in the boundary-length estimator (π/(8√2)).
pub const DIAGONAL_WEIGHT: f64 = std::f64::consts::PI / 8.0 * std::f64::consts::FRAC_1_SQRT_2;

/// Half of the axial offsets `(dx, dy, dz)`: visiting each site with these covers every
/// pair once.
const AXIAL_HALF: [(i64, i64, i64); 2] = [(1, 0, 0), (0, 1, 0)];
/// Half of the diagonal offsets.
const DIAGONAL_HALF: [(i64, i64, i64); 2] = [(1, 1, 0), (1, -1, 0)];
/// Half of the face offsets of a 3D lattice.
const FACE_HALF_3D: [(i64, i64, i64); 3] = [(1, 0, 0), (0, 1, 0), (0, 0, 1)];
/// Half of the edge offsets of a 3D lattice.
const EDGE_HALF_3D: [(i64, i64, i64); 6] = [
    (1, 1, 0),
    (1, -1, 0),
    (1, 0, 1),
    (1, 0, -1),
    (0, 1, 1),
    (0, 1, -1),
];
/// Half of the corner offsets of a 3D lattice.
const CORNER_HALF_3D: [(i64, i64, i64); 4] = [(1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1)];

/// Half of the six nearest-neighbour offsets of a hexagonal lattice, from an even row.
const HEX_HALF_EVEN: [(i64, i64, i64); 3] = [(1, 0, 0), (0, 1, 0), (1, 1, 0)];
/// Half of the six nearest-neighbour offsets of a hexagonal lattice, from an odd row.
const HEX_HALF_ODD: [(i64, i64, i64); 3] = [(1, 0, 0), (-1, 1, 0), (0, 1, 0)];

/// Weight of an adjacent pair in the boundary-length estimator on a hexagonal lattice
/// (π√3/12). The three bond families have `2/√3` bonds per unit area each and lie 60°
/// apart, so a boundary of length `L` is crossed by `L·(2/√3)·3·⟨|cos|⟩ = 2.205 L` of
/// them on average over its orientation; the weight is the reciprocal.
pub const HEX_WEIGHT: f64 = std::f64::consts::PI * 1.732_050_807_568_877_2 / 12.0;

/// Weights of the 3D Crofton estimator of interface area for face, edge and corner pairs
/// of the 26-neighbour graph (see the module documentation). They solve: unbiased on
/// average over orientations, and the same response for planes normal to (1,0,0),
/// (1,1,0) and (1,1,1).
pub const CROFTON_WEIGHTS_3D: [f64; 3] =
    [0.14524206575400167, 0.1218231303194644, 0.076581221198632];

/// Half of the offsets of one pair class: one list for an even row, one for an odd row.
/// They differ only on a hexagonal lattice, where a site's neighbours depend on the
/// parity of its row.
type PairOffsets = (&'static [(i64, i64, i64)], &'static [(i64, i64, i64)]);

/// One class of pairs of the boundary estimator: half of its offsets and its weight.
type PairClass = (PairOffsets, f64);

/// The same offsets whatever the row's parity.
const fn both(o: &'static [(i64, i64, i64)]) -> PairOffsets {
    (o, o)
}

/// Pair classes of the boundary estimator. The first class is the face (nearest
/// neighbour) pairs, which also give the contact graph.
fn estimator(geometry: &Geometry) -> [PairClass; 3] {
    if geometry.is_hex() {
        [
            ((&HEX_HALF_EVEN, &HEX_HALF_ODD), HEX_WEIGHT),
            (both(&[]), 0.0),
            (both(&[]), 0.0),
        ]
    } else if geometry.dim() == 3 {
        [
            (both(&FACE_HALF_3D), CROFTON_WEIGHTS_3D[0]),
            (both(&EDGE_HALF_3D), CROFTON_WEIGHTS_3D[1]),
            (both(&CORNER_HALF_3D), CROFTON_WEIGHTS_3D[2]),
        ]
    } else {
        [
            (both(&AXIAL_HALF), AXIAL_WEIGHT),
            (both(&DIAGONAL_HALF), DIAGONAL_WEIGHT),
            (both(&[]), 0.0),
        ]
    }
}

/// Calls `f(a, b)` once for every unordered pair `{s, s + d}` with `d` in `offsets`,
/// sites visited in index order.
fn for_each_pair(
    geometry: &Geometry,
    offsets: PairOffsets,
    mut f: impl FnMut(usize, usize),
) {
    let [w, h, d] = geometry.dims().map(|v| v as i64);
    let periodic = |axis: usize| geometry.boundaries.axis(axis) == BoundaryCondition::Periodic;
    let wrap = |v: i64, n: i64, axis: usize| -> Option<i64> {
        if (0..n).contains(&v) {
            Some(v)
        } else if periodic(axis) {
            Some(v.rem_euclid(n))
        } else {
            None
        }
    };
    let periodic_x = periodic(0);
    // Start index of the neighbouring row of each offset, wrapped once per row.
    let mut rows = [None::<i64>; 8];
    for z in 0..d {
        for y in 0..h {
            let offsets = if y % 2 == 0 { offsets.0 } else { offsets.1 };
            let rows = &mut rows[..offsets.len()];
            for (row, &(_, dy, dz)) in rows.iter_mut().zip(offsets) {
                *row = match (wrap(y + dy, h, 1), wrap(z + dz, d, 2)) {
                    (Some(ny), Some(nz)) => Some((nz * h + ny) * w),
                    _ => None,
                };
            }
            let here = (z * h + y) * w;
            for x in 0..w {
                for (row, &(dx, _, _)) in rows.iter().zip(offsets) {
                    let Some(row) = *row else { continue };
                    let mut nx = x + dx;
                    if !(0..w).contains(&nx) {
                        if !periodic_x {
                            continue;
                        }
                        nx = nx.rem_euclid(w);
                    }
                    f((here + x) as usize, (row + nx) as usize);
                }
            }
        }
    }
}

/// Number of cells split into more than one face-connected component (4-connected in
/// 2D, 6-connected in 3D; union–find).
fn fragmented_cells(sim: &Simulation) -> u32 {
    let lattice = sim.lattice();
    let n = lattice.len();
    let mut parent: Vec<u32> = (0..n as u32).collect();
    fn find(parent: &mut [u32], mut x: u32) -> u32 {
        while parent[x as usize] != x {
            parent[x as usize] = parent[parent[x as usize] as usize];
            x = parent[x as usize];
        }
        x
    }
    let faces = estimator(&sim.config().geometry())[0].0;
    for_each_pair(&sim.config().geometry(), faces, |a, b| {
        if lattice.get(a) == lattice.get(b) {
            let (ra, rb) = (find(&mut parent, a as u32), find(&mut parent, b as u32));
            if ra != rb {
                parent[ra.max(rb) as usize] = ra.min(rb);
            }
        }
    });
    let mut components = vec![0u32; sim.cells().len()];
    for s in 0..n {
        if find(&mut parent, s as u32) == s as u32 {
            components[lattice.get(s).index()] += 1;
        }
    }
    components.iter().skip(1).filter(|&&c| c > 1).count() as u32
}

#[cfg(test)]
#[allow(clippy::field_reassign_with_default)]
mod tests {
    use super::*;
    use crate::config::SimulationConfig;

    fn tiny() -> Simulation {
        let mut c = SimulationConfig::default();
        c.width = 40;
        c.height = 40;
        c.initialization.cell_count = 16;
        c.initialization.equilibration_mcs = 0;
        c.initialization.size_jitter = 0.0;
        c.seed = 3;
        Simulation::new(c).unwrap()
    }

    /// Estimated length per unit true length of a straight boundary at angle `theta`.
    fn response(theta: f64) -> f64 {
        let (c, s) = (theta.cos().abs(), theta.sin().abs());
        AXIAL_WEIGHT * (c + s)
            + DIAGONAL_WEIGHT
                * ((theta.cos() - theta.sin()).abs() + (theta.cos() + theta.sin()).abs())
    }

    #[test]
    fn crofton_estimator_properties() {
        let pi = std::f64::consts::PI;
        // Same response at 0° and 45°.
        assert!((response(0.0) - response(pi / 4.0)).abs() < 1e-12);
        // Unbiased on average over orientations.
        let n = 100_000;
        let mean = (0..n)
            .map(|k| response(pi * k as f64 / n as f64))
            .sum::<f64>()
            / n as f64;
        assert!((mean - 1.0).abs() < 1e-6, "{mean}");
        // Bounded error.
        for k in 0..=90 {
            let r = response(k as f64 * pi / 180.0);
            assert!((r - 1.0).abs() < 0.053, "{k}°: {r}");
        }
    }

    #[test]
    fn unannealed_tiling_has_expected_geometry() {
        // 16 cells, side round(√640) = 25, a regular 4×4 grid of rectangles.
        let sim = tiny();
        let m = sim.measurements();
        assert_eq!(m.active_cells, 16);
        assert_eq!(m.cells_by_type.iter().sum::<u32>(), 16);
        assert_eq!(
            m.get("dark_cells").unwrap() + m.get("light_cells").unwrap(),
            16.0
        );
        assert_eq!(m.aggregate_area, 625);
        // Square of side 25: 100 axial crossings, 4·50 − 4 diagonal crossings.
        let perimeter = 100.0 * AXIAL_WEIGHT + 196.0 * DIAGONAL_WEIGHT;
        assert!((m.aggregate_perimeter - perimeter).abs() < 1e-9);
        assert!((m.aggregate_perimeter / 100.0 - response(0.0)).abs() < 0.02);
        // Internal boundaries: three full lines in each direction, 150 in total, up to
        // junction corrections.
        let internal = m.boundaries[0] + m.boundaries[1] + m.boundaries[2];
        let straight = 150.0 * response(0.0);
        assert!(
            internal < straight && internal > 0.9 * straight,
            "{internal}"
        );
        assert!((m.fraction_sum() - 1.0).abs() < 1e-12);
        assert_eq!(m.fragmented_cells, 0);
        assert!((m.mean_area - 625.0 / 16.0).abs() < 1e-12);
        // The 4 central cells of a 4×4 grid are interior with 4 edge-neighbours each.
        assert_eq!(m.interior_cells, 4);
        assert_eq!(m.mean_neighbors, 4.0);
        assert_eq!(m.neighbor_mu2, 0.0);
        assert_eq!(m.energy_total, sim.energy().total());
    }

    #[test]
    fn tiling_bonds_and_moore_neighbours() {
        let m = tiny().measurements();
        // Square aggregate of side 25: 100 axial and 196 diagonal bonds with the medium.
        let edge = m.get("bonds_dark_medium").unwrap() + m.get("bonds_light_medium").unwrap();
        assert_eq!(edge, 296.0);
        assert_eq!(m.bonds_total, m.bonds.iter().sum::<u64>());
        // The 4 central cells of the 4×4 grid touch 8 cells each through edges and corners.
        assert_eq!(m.moore.cells, 4);
        assert_eq!(m.moore.mean, 8.0);
        assert_eq!(m.moore.mu, [0.0; 3]);
        assert_eq!((m.neighbor_mu3, m.neighbor_mu4), (0.0, 0.0));
    }

    /// Bond counts and neighbour moments by brute force over the 8 neighbours of every
    /// site of a periodic 2D lattice, as `analyze_snapshots.py` of the Glazier & Graner
    /// (1993) case study computes them.
    #[test]
    fn bonds_and_moments_match_brute_force() {
        let mut sim = tiny();
        sim.run(20);
        let m = sim.measurements();
        let lattice = sim.lattice();
        let cells = sim.cells();
        let (w, h) = (lattice.width() as i64, lattice.height() as i64);
        let at = |x: i64, y: i64| lattice.at(x.rem_euclid(w) as u32, y.rem_euclid(h) as u32);
        let mut bonds = std::collections::BTreeMap::<(usize, usize), u64>::new();
        let mut edge: Vec<std::collections::BTreeSet<u32>> = vec![Default::default(); cells.len()];
        let mut moore = edge.clone();
        for y in 0..h {
            for x in 0..w {
                for (dx, dy) in [(1, 0), (0, 1), (1, 1), (1, -1)] {
                    let (a, b) = (at(x, y), at(x + dx, y + dy));
                    if a == b {
                        continue;
                    }
                    let (ta, tb) = (cells.cell_type(a).index(), cells.cell_type(b).index());
                    *bonds.entry((ta.min(tb), ta.max(tb))).or_default() += 1;
                    moore[a.index()].insert(b.get());
                    moore[b.index()].insert(a.get());
                    if dx == 0 || dy == 0 {
                        edge[a.index()].insert(b.get());
                        edge[b.index()].insert(a.get());
                    }
                }
            }
        }
        for (k, &(a, b)) in boundary_categories(&sim.types()).iter().enumerate() {
            let key = (a.index().min(b.index()), a.index().max(b.index()));
            assert_eq!(
                m.bonds[k],
                bonds.get(&key).copied().unwrap_or(0),
                "{a:?}–{b:?}"
            );
        }
        let moments = |sets: &[std::collections::BTreeSet<u32>]| {
            let n: Vec<f64> = cells
                .ids()
                .filter(|&id| cells.is_active(id) && !sets[id.index()].contains(&0))
                .map(|id| sets[id.index()].len() as f64)
                .collect();
            let mean = n.iter().sum::<f64>() / n.len() as f64;
            let mu = |k| n.iter().map(|v| (v - mean).powi(k)).sum::<f64>() / n.len() as f64;
            (n.len() as u32, mean, [mu(2), mu(3), mu(4)])
        };
        let close = |a: f64, b: f64| (a - b).abs() < 1e-9;
        let (count, mean, mu) = moments(&edge);
        assert_eq!(count, m.interior_cells);
        assert!(close(mean, m.mean_neighbors));
        assert!(close(mu[0], m.neighbor_mu2));
        assert!(close(mu[1], m.neighbor_mu3) && close(mu[2], m.neighbor_mu4));
        let (count, mean, mu) = moments(&moore);
        assert_eq!(count, m.moore.cells);
        assert!(close(mean, m.moore.mean));
        assert!(
            (0..3).all(|k| close(mu[k], m.moore.mu[k])),
            "{mu:?} {:?}",
            m.moore.mu
        );
        // Something to compare: the moments are not all zero after 20 MCS.
        assert!(m.moore.mu[0] > 0.0 && m.neighbor_mu4 > 0.0);
    }

    #[test]
    fn disc_perimeter_is_close_to_euclidean() {
        let mut c = SimulationConfig::default();
        c.width = 120;
        c.height = 120;
        c.initialization.cell_count = 1;
        c.initialization.equilibration_mcs = 0;
        let mut sim = Simulation::new(c).unwrap();
        // Paint a disc of radius 40 into cell 1 through the dynamics' own write path.
        let r = 40.0f64;
        let state = sim.state_mut();
        for s in 0..state.lattice.len() {
            let (x, y) = state.lattice.coords(s);
            let inside = (x as f64 - 60.0).powi(2) + (y as f64 - 60.0).powi(2) <= r * r;
            let target = if inside {
                CellId::new(1)
            } else {
                CellId::MEDIUM
            };
            if state.lattice.get(s) != target {
                state.apply_copy(s, target);
            }
        }
        let m = sim.measurements();
        let exact = 2.0 * std::f64::consts::PI * r;
        assert!(
            (m.aggregate_perimeter / exact - 1.0).abs() < 0.03,
            "{}",
            m.aggregate_perimeter
        );
    }

    #[test]
    fn fractions_sum_to_one_during_dynamics() {
        let mut sim = tiny();
        for _ in 0..5 {
            sim.run(1);
            let m = sim.measurements();
            assert!((m.fraction_sum() - 1.0).abs() < 1e-12);
            for v in m.values() {
                assert!(v.is_finite());
            }
            assert_eq!(
                m.aggregate_perimeter,
                m.get("boundary_dark_medium").unwrap() + m.get("boundary_light_medium").unwrap()
            );
        }
    }

    #[test]
    fn csv_columns_match_values() {
        let m = tiny().measurements();
        assert_eq!(m.columns(), Measurements::default_columns());
        assert_eq!(m.columns().len(), m.values().len());
        assert_eq!(
            Measurements::csv_header().split(',').count(),
            m.values().len()
        );
        // JSON keys are in the same order as the CSV columns; counters are integers.
        let json = serde_json::to_string(&m).unwrap();
        let mut at = 0;
        for c in m.columns() {
            let key = format!("\"{c}\":");
            at += json[at..]
                .find(&key)
                .unwrap_or_else(|| panic!("{c} missing or out of order"));
        }
        assert!(json.contains("\"active_cells\":16,"));
        // The default columns are those of the two-type model (Graner & Glazier 1992).
        assert_eq!(
            Measurements::csv_header(),
            "mcs,attempts,accepted,acceptance_rate,annealing_mcs,temperature,lambda_area,\
             energy_total,energy_adhesion,energy_area,active_cells,dark_cells,light_cells,\
             disappeared_cells,mean_area,area_variance,mean_area_dark,mean_area_light,\
             boundary_dark_dark,boundary_light_light,boundary_dark_light,boundary_dark_medium,\
             boundary_light_medium,boundary_total,fraction_dark_dark,fraction_light_light,\
             fraction_dark_light,fraction_dark_medium,fraction_light_medium,aggregate_area,\
             aggregate_perimeter,interior_cells,mean_neighbors,neighbor_mu2,fragmented_cells,\
             bonds_dark_dark,bonds_light_light,bonds_dark_light,bonds_dark_medium,\
             bonds_light_medium,bonds_total,neighbor_mu3,neighbor_mu4,interior_cells_moore,\
             mean_neighbors_moore,neighbor_mu2_moore,neighbor_mu3_moore,neighbor_mu4_moore"
        );
    }

    #[test]
    fn three_types_have_a_column_per_category() {
        let types = CellTypes::new(vec!["a".into(), "b".into(), "c".into()]);
        let cols = Measurements::columns_for(&types);
        let boundary: Vec<&str> = cols
            .iter()
            .filter(|c| c.starts_with("boundary_") && *c != "boundary_total")
            .map(String::as_str)
            .collect();
        assert_eq!(
            boundary,
            [
                "boundary_a_a",
                "boundary_b_b",
                "boundary_c_c",
                "boundary_a_b",
                "boundary_a_c",
                "boundary_b_c",
                "boundary_a_medium",
                "boundary_b_medium",
                "boundary_c_medium"
            ]
        );
    }

    /// Response of the 3D estimator per unit area of a plane with normal `n`.
    fn response_3d(n: [f64; 3]) -> f64 {
        let norm = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        let n = n.map(|v| v / norm);
        let geometry = Geometry::new(8, 8, 8, BoundaryCondition::Periodic.into());
        estimator(&geometry)
            .iter()
            .map(|(offsets, w)| {
                w * offsets
                    .0
                    .iter()
                    .map(|&(x, y, z)| (n[0] * x as f64 + n[1] * y as f64 + n[2] * z as f64).abs())
                    .sum::<f64>()
            })
            .sum()
    }

    #[test]
    fn crofton_estimator_3d_properties() {
        let symmetric = [[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, 1.0, 1.0]].map(response_3d);
        for r in symmetric {
            assert!((r - 0.9388594718263873).abs() < 1e-12, "{r}");
        }
        // Mean over a fine grid of orientations (uniform in cos θ and φ) and the extremes.
        let (mut sum, mut count, mut lo, mut hi) = (0.0, 0, f64::MAX, f64::MIN);
        for i in 0..400 {
            let cos_t = -1.0 + (i as f64 + 0.5) / 200.0;
            let sin_t = (1.0 - cos_t * cos_t).sqrt();
            for j in 0..400 {
                let phi = 2.0 * std::f64::consts::PI * (j as f64 + 0.5) / 400.0;
                let r = response_3d([sin_t * phi.cos(), sin_t * phi.sin(), cos_t]);
                sum += r;
                count += 1;
                lo = lo.min(r);
                hi = hi.max(r);
            }
        }
        assert!(
            (sum / count as f64 - 1.0).abs() < 1e-3,
            "mean {}",
            sum / count as f64
        );
        assert!(lo > 0.938 && hi < 1.0266, "{lo} {hi}");
    }

    #[test]
    fn ball_surface_is_close_to_euclidean() {
        let mut c = SimulationConfig::default();
        (c.width, c.height, c.depth) = (40, 40, 40);
        c.initialization.cell_count = 1;
        c.initialization.equilibration_mcs = 0;
        c.target_cell_area = 8;
        let mut sim = Simulation::new(c).unwrap();
        let r: f64 = 14.0;
        let state = sim.state_mut();
        for s in 0..state.lattice.len() {
            let (x, y, z) = state.lattice.coords3(s);
            let d = |v: u32| v as f64 + 0.5 - 20.0;
            let inside = d(x) * d(x) + d(y) * d(y) + d(z) * d(z) <= r * r;
            let target = if inside {
                CellId::new(1)
            } else {
                CellId::MEDIUM
            };
            if state.lattice.get(s) != target {
                state.apply_copy(s, target);
            }
        }
        let m = sim.measurements();
        let area = 4.0 * std::f64::consts::PI * r * r;
        assert!(
            (m.aggregate_perimeter / area - 1.0).abs() < 0.03,
            "{} vs {area}",
            m.aggregate_perimeter
        );
    }
}
