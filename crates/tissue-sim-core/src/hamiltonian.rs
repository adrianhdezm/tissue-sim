//! The extended Potts Hamiltonian of Graner & Glazier (1992), eq. (2):
//!
//! ```text
//! H = Σ_{⟨i,j⟩} J(τ(σ_i), τ(σ_j)) · (1 − δ(σ_i, σ_j))  +  λ Σ_{σ ≠ medium} (a(σ) − A(σ))²
//! ```
//!
//! # Bond-counting convention
//!
//! `⟨i,j⟩` runs over **unordered** pairs of sites that are neighbours under the configured
//! neighbourhood; each pair contributes once. Because every neighbourhood offset set is
//! symmetric, this equals ½ Σ_i Σ_{d ∈ offsets} f(i, i+d). The full evaluation counts a
//! pair from its lower-indexed site only (`neighbour > site`).
//!
//! Changing the spin of one site `s` alters exactly the bonds `(s, s+d)`, each of which is
//! counted once in H, so the local adhesion difference is
//!
//! ```text
//! ΔH_adh = Σ_{d} [ J(τ′, τ(σ_{s+d}))(1 − δ(σ′, σ_{s+d})) − J(τ, τ(σ_{s+d}))(1 − δ(σ, σ_{s+d})) ]
//! ```
//!
//! with no factor ½. Bonds between sites of the same cell contribute zero even when the
//! diagonal entry J(τ, τ) is non-zero.
//!
//! # Area term
//!
//! A copy from target cell `A` (losing a site) to source cell `B` (gaining it) changes only
//! two terms: λ[(a_A − 1 − A_A)² − (a_A − A_A)²] = λ[1 − 2(a_A − A_A)] and
//! λ[(a_B + 1 − A_B)² − (a_B − A_B)²] = λ[1 + 2(a_B − A_B)], each omitted if the cell is
//! the medium. Cells whose area reached zero still contribute λ·A² to the full H; this is
//! what makes the local difference for removing a cell's last site consistent.

use serde::{Deserialize, Serialize};

use crate::cell::{CellId, CellType, Cells};
use crate::error::{Result, SimulationError};
use crate::lattice::Lattice;
use crate::neighborhood::{MAX_NEIGHBORS, NO_NEIGHBOR, Neighbors};

/// Symmetric contact-energy matrix J(τ, τ′), indexed by [`CellType::index`] (the medium,
/// then the declared types in order). Serialised as nested arrays.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(transparent)]
pub struct AdhesionMatrix(Vec<Vec<f64>>);

impl Default for AdhesionMatrix {
    /// A differential-adhesion hierarchy in which dark cells are the most cohesive and
    /// both types prefer each other to the medium: J(d,d) = 2, J(d,l) = 11, J(l,l) = 14,
    /// J(d,M) = J(l,M) = 16. The medium–medium entry never enters H (the medium is one cell)
    /// and is 0 by convention.
    fn default() -> Self {
        Self::new([[0.0, 16.0, 16.0], [16.0, 2.0, 11.0], [16.0, 11.0, 14.0]])
    }
}

impl AdhesionMatrix {
    /// Builds a matrix from rows; call [`AdhesionMatrix::validate`] before use.
    pub fn new<const N: usize>(rows: [[f64; N]; N]) -> Self {
        Self(rows.iter().map(|r| r.to_vec()).collect())
    }

    /// Builds a matrix from rows of any size; call [`AdhesionMatrix::validate`] before use.
    pub fn from_rows(rows: Vec<Vec<f64>>) -> Self {
        Self(rows)
    }

    /// Number of rows (types, the medium included).
    pub fn size(&self) -> usize {
        self.0.len()
    }

    /// J(a, b).
    #[inline]
    pub fn get(&self, a: CellType, b: CellType) -> f64 {
        self.0[a.index()][b.index()]
    }

    /// Rows of the matrix.
    pub fn rows(&self) -> &[Vec<f64>] {
        &self.0
    }

    /// Checks that the matrix is square with `size` rows, every entry is finite and the
    /// matrix is exactly symmetric.
    pub fn validate_size(&self, size: usize) -> Result<()> {
        if self.0.len() != size || self.0.iter().any(|r| r.len() != size) {
            return Err(SimulationError::invalid(
                "adhesion_matrix",
                format!(
                    "must be {size} × {size} (the medium plus {} cell types)",
                    size - 1
                ),
            ));
        }
        self.validate()
    }

    /// Checks that the matrix is square, every entry is finite and the matrix is exactly
    /// symmetric.
    pub fn validate(&self) -> Result<()> {
        let n = self.0.len();
        if !(2..=CellType::MAX).contains(&n) || self.0.iter().any(|r| r.len() != n) {
            return Err(SimulationError::invalid(
                "adhesion_matrix",
                format!("must be a square matrix with 2 to {} rows", CellType::MAX),
            ));
        }
        for row in 0..n {
            for col in 0..n {
                let (forward, backward) = (self.0[row][col], self.0[col][row]);
                if !forward.is_finite() {
                    return Err(SimulationError::invalid(
                        "adhesion_matrix",
                        format!("entry [{row}][{col}] is not finite"),
                    ));
                }
                if forward != backward {
                    return Err(SimulationError::AsymmetricAdhesionMatrix {
                        row,
                        col,
                        forward,
                        backward,
                    });
                }
            }
        }
        Ok(())
    }

    /// The matrix as the fixed-size lookup table the dynamics reads.
    pub fn table(&self) -> ContactTable {
        let mut table = [0.0; CellType::MAX * CellType::MAX];
        for (a, row) in self.0.iter().enumerate().take(CellType::MAX) {
            for (b, &j) in row.iter().enumerate().take(CellType::MAX) {
                table[a * CellType::MAX + b] = j;
            }
        }
        ContactTable(table)
    }
}

/// J(τ, τ′) in a fixed 16 × 16 table, so a lookup needs no bounds check and no
/// indirection. Entries beyond the declared types are 0 and never read.
#[derive(Clone, Debug, PartialEq)]
pub struct ContactTable([f64; CellType::MAX * CellType::MAX]);

impl ContactTable {
    /// J(a, b).
    #[inline(always)]
    pub fn get(&self, a: CellType, b: CellType) -> f64 {
        self.0[((a.code() & 15) as usize) << 4 | (b.code() & 15) as usize]
    }
}

/// Energy split into its two terms.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct EnergyBreakdown {
    /// Contact (adhesion) energy.
    pub adhesion: f64,
    /// Elastic area-constraint energy.
    pub area: f64,
    /// Haptotaxis potential energy −Σ_sites μ(τ)·C (morphogenesis extension; 0 otherwise).
    #[serde(default)]
    pub haptotaxis: f64,
    /// Surface-constraint energy λ_s Σ (s − S)² (0 without a surface constraint).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub surface: f64,
    /// Elastic link energy Σ λ(l − l_t)² (0 without links).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub links: f64,
}

fn is_zero(value: &f64) -> bool {
    *value == 0.0
}

impl EnergyBreakdown {
    /// Total Hamiltonian.
    #[inline]
    pub fn total(&self) -> f64 {
        // Terms that are absent are not added, so the total of a plain model is exactly
        // adhesion + area.
        let mut total = self.adhesion + self.area;
        if self.haptotaxis != 0.0 {
            total += self.haptotaxis;
        }
        if self.surface != 0.0 {
            total += self.surface;
        }
        if self.links != 0.0 {
            total += self.links;
        }
        total
    }
}

/// Full Hamiltonian evaluated from scratch over the whole lattice (O(sites · neighbours)).
pub fn total_energy(
    lattice: &Lattice,
    cells: &Cells,
    neighbors: &Neighbors,
    adhesion: &ContactTable,
    lambda_area: f64,
) -> EnergyBreakdown {
    EnergyBreakdown {
        adhesion: adhesion_energy(lattice, cells, neighbors, adhesion),
        area: area_energy(cells, lambda_area),
        haptotaxis: 0.0,
        surface: 0.0,
        links: 0.0,
    }
}

/// Adhesion term of H, counting each unordered neighbour pair once.
pub fn adhesion_energy(
    lattice: &Lattice,
    cells: &Cells,
    neighbors: &Neighbors,
    adhesion: &ContactTable,
) -> f64 {
    let sites = lattice.sites();
    let mut energy = 0.0;
    let mut buf = [0; MAX_NEIGHBORS];
    for (s, &id) in sites.iter().enumerate() {
        let t = cells.cell_type(id);
        for &n in neighbors.of(s, &mut buf) {
            if n == NO_NEIGHBOR || (n as usize) <= s {
                continue;
            }
            let other = sites[n as usize];
            if other != id {
                energy += adhesion.get(t, cells.cell_type(other));
            }
        }
    }
    energy
}

/// Area term of H. The medium is excluded; disappeared cells contribute λ·A².
pub fn area_energy(cells: &Cells, lambda_area: f64) -> f64 {
    let mut energy = 0.0;
    for id in cells.ids() {
        if cells.cell_type(id).has_area_constraint() {
            let d = cells.area(id) as f64 - cells.target_area(id) as f64;
            energy += d * d;
        }
    }
    lambda_area * energy
}

/// Local adhesion difference for replacing `old` by `new` at `site`.
#[inline]
pub fn adhesion_delta(
    lattice: &Lattice,
    cells: &Cells,
    neighbors: &Neighbors,
    adhesion: &ContactTable,
    site: usize,
    old: CellId,
    new: CellId,
) -> f64 {
    let mut buf = [0; MAX_NEIGHBORS];
    adhesion_delta_over(
        lattice,
        cells,
        neighbors.of(site, &mut buf),
        adhesion,
        old,
        new,
    )
}

/// [`adhesion_delta`] over an already computed neighbour list of the site.
#[inline]
pub(crate) fn adhesion_delta_over(
    lattice: &Lattice,
    cells: &Cells,
    neighbor_sites: &[u32],
    adhesion: &ContactTable,
    old: CellId,
    new: CellId,
) -> f64 {
    let sites = lattice.sites();
    let (t_old, t_new) = (cells.cell_type(old), cells.cell_type(new));
    let mut delta = 0.0;
    for &n in neighbor_sites {
        if n == NO_NEIGHBOR {
            continue;
        }
        let id = sites[n as usize];
        let t = cells.cell_type(id);
        if id != new {
            delta += adhesion.get(t_new, t);
        }
        if id != old {
            delta -= adhesion.get(t_old, t);
        }
    }
    delta
}

/// Local area-constraint difference for moving one site from `old` to `new`.
#[inline]
pub fn area_delta(cells: &Cells, lambda_area: f64, old: CellId, new: CellId) -> f64 {
    let mut delta = 0.0;
    if cells.cell_type(old).has_area_constraint() {
        let excess = cells.area(old) as f64 - cells.target_area(old) as f64;
        delta += 1.0 - 2.0 * excess;
    }
    if cells.cell_type(new).has_area_constraint() {
        let excess = cells.area(new) as f64 - cells.target_area(new) as f64;
        delta += 1.0 + 2.0 * excess;
    }
    lambda_area * delta
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::neighborhood::{BoundaryCondition, Neighborhood};

    fn setup(width: u32, height: u32, ids: &[u32], types: &[CellType]) -> (Lattice, Cells) {
        let mut lattice = Lattice::new(width, height);
        let mut cells = Cells::new(types.len() as u32, CellType::Dark, 4);
        for (i, &t) in types.iter().enumerate() {
            cells.set_type(CellId::new(i as u32 + 1), t);
        }
        for (s, &id) in ids.iter().enumerate() {
            lattice.set(s, CellId::new(id));
            cells.add_site(CellId::new(id));
        }
        (lattice, cells)
    }

    #[test]
    fn matrix_validation() {
        AdhesionMatrix::default().validate().unwrap();
        let mut rows = AdhesionMatrix::default().rows().to_vec();
        rows[1][2] = 10.0;
        assert!(matches!(
            AdhesionMatrix::from_rows(rows.clone()).validate(),
            Err(SimulationError::AsymmetricAdhesionMatrix { row: 1, col: 2, .. })
        ));
        rows[1][2] = f64::NAN;
        rows[2][1] = f64::NAN;
        assert!(AdhesionMatrix::from_rows(rows).validate().is_err());
        // Square, 2..=16 rows.
        assert!(
            AdhesionMatrix::from_rows(vec![vec![0.0; 3]; 2])
                .validate()
                .is_err()
        );
        assert!(
            AdhesionMatrix::from_rows(vec![vec![0.0; 17]; 17])
                .validate()
                .is_err()
        );
        AdhesionMatrix::from_rows(vec![vec![0.0; 16]; 16])
            .validate()
            .unwrap();
    }

    #[test]
    fn two_cells_hand_computed_adhesion() {
        // Non-periodic 4×1 strip: [1 1 2 2] with von Neumann bonds: three bonds, one between
        // distinct cells. Dark–light contact = 11.
        let (lattice, cells) = setup(
            4,
            3,
            &[1, 1, 2, 2, 0, 0, 0, 0, 0, 0, 0, 0],
            &[CellType::Dark, CellType::Light],
        );
        let t = Neighbors::plane(
            4,
            3,
            Neighborhood::VonNeumann,
            BoundaryCondition::NonPeriodic,
        );
        let j = AdhesionMatrix::default().table();
        // Row 0 bonds: (1,1)=0, (1,2)=11, (2,2)=0. Vertical bonds to row 1 (medium):
        // two dark–medium (16 each) and two light–medium (16 each) = 64.
        // Rows 1–2 are medium–medium: 0.
        assert_eq!(adhesion_energy(&lattice, &cells, &t, &j), 11.0 + 64.0);
    }

    #[test]
    fn same_cell_contacts_are_free_but_distinct_same_type_cells_pay() {
        // Two dark cells side by side in a periodic 3×3 lattice filled with them.
        let (lattice, cells) = setup(
            3,
            3,
            &[1, 1, 1, 1, 1, 1, 1, 1, 1],
            &[CellType::Dark, CellType::Dark],
        );
        let t = Neighbors::plane(3, 3, Neighborhood::Moore, BoundaryCondition::Periodic);
        let j = AdhesionMatrix::default().table();
        assert_eq!(adhesion_energy(&lattice, &cells, &t, &j), 0.0);
        let (lattice, cells) = setup(
            3,
            3,
            &[1, 1, 1, 2, 2, 2, 2, 2, 2],
            &[CellType::Dark, CellType::Dark],
        );
        // Periodic 3×3 Moore: each site has 8 distinct neighbours, 36 bonds total.
        // Cell 1 = row 0 (3 sites), every row-0 site touches 6 sites of rows 1–2 → 18
        // heterocellular bonds × J(d,d)=2.
        assert_eq!(adhesion_energy(&lattice, &cells, &t, &j), 36.0);
    }

    #[test]
    fn area_energy_excludes_medium() {
        let (_, cells) = setup(3, 3, &[0, 0, 0, 0, 1, 1, 0, 0, 0], &[CellType::Dark]);
        // Target 4, area 2 → λ · 4. Medium area 7 is ignored.
        assert_eq!(area_energy(&cells, 2.0), 8.0);
    }

    #[test]
    fn area_delta_matches_definition() {
        let (_, cells) = setup(
            3,
            3,
            &[1, 1, 1, 2, 2, 0, 0, 0, 0],
            &[CellType::Dark, CellType::Light],
        );
        // Cell 1: 3 → 2 (target 4): (2−4)² − (3−4)² = 3. Cell 2: 2 → 3: (3−4)² − (2−4)² = −3.
        assert_eq!(area_delta(&cells, 1.0, CellId::new(1), CellId::new(2)), 0.0);
        // Medium → cell 1: only cell 1 term: (4−4)² − (3−4)² = −1.
        assert_eq!(
            area_delta(&cells, 1.0, CellId::MEDIUM, CellId::new(1)),
            -1.0
        );
        // Cell 2 → medium: (1−4)² − (2−4)² = 5.
        assert_eq!(area_delta(&cells, 1.5, CellId::new(2), CellId::MEDIUM), 7.5);
    }
}
