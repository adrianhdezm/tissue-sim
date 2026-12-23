//! CompuCell3D's Potts Initial File (PIF): initial conditions shared with CompuCell3D.
//!
//! Each line gives a box of sites, inclusive on both ends, that belongs to one cell:
//!
//! ```text
//! cell_id  type  x1 x2  y1 y2  z1 z2
//! ```
//!
//! A cell may span several lines. Coordinates are lattice indices, with `y` the row
//! (row 0 is the top row in TissueSim's images) and `z` 0 on a 2D lattice.
//!
//! * **Reading** ([`parse`]): types are matched to the declared cell types by name,
//!   ignoring case and underscores (`Condensing` matches `condensing`,
//!   `InactiveNeovascular` matches `inactive_neovascular`); lines of type `Medium` are
//!   accepted and change nothing. Cells are numbered 1, 2, … in the order their ids first
//!   appear. Blank lines and lines starting with `#` are skipped. A box outside the
//!   lattice, a site claimed by two cells, or a cell id listed with two types is an error.
//! * **Writing** ([`write`]): one line per run of equal ids along x, rows in index order,
//!   type names as declared. Reading the output back gives the same lattice.
//!
//! The core never touches the file system: the caller reads the file and passes its text
//! (the CLI resolves `initialization.pif` relative to the project file).

use crate::cell::{CellId, CellType, CellTypes};
use crate::error::{Result, SimulationError};
use crate::lattice::Geometry;
use crate::snapshot::SimulationSnapshot;

/// An initial lattice read from a PIF file.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Layout {
    /// Cell id of every site (0 = medium), in lattice index order.
    pub(crate) sites: Vec<u32>,
    /// Type of cell `k + 1`.
    pub(crate) types: Vec<CellType>,
}

impl Layout {
    /// Number of cells.
    pub fn cell_count(&self) -> u32 {
        self.types.len() as u32
    }

    /// Cell id of every site (0 = medium).
    pub fn sites(&self) -> &[u32] {
        &self.sites
    }
}

fn error(line: usize, message: impl Into<String>) -> SimulationError {
    SimulationError::invalid(format!("initialization.pif (line {line})"), message.into())
}

/// Reads a PIF text for a lattice of `geometry` with the declared `types`.
pub fn parse(text: &str, geometry: &Geometry, types: &CellTypes) -> Result<Layout> {
    let dims = geometry.dims();
    let mut sites = vec![0u32; geometry.len()];
    let mut ids: Vec<(i64, CellType)> = Vec::new();
    for (i, raw) in text.lines().enumerate() {
        let line = i + 1;
        let trimmed = raw.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = trimmed.split_whitespace().collect();
        if fields.len() < 8 {
            return Err(error(line, "expected `cell_id type x1 x2 y1 y2 z1 z2`"));
        }
        let pif_id: i64 = fields[0]
            .parse()
            .map_err(|_| error(line, format!("`{}` is not a cell id", fields[0])))?;
        let name = fields[1];
        let mut bounds = [0u32; 6];
        for (k, b) in bounds.iter_mut().enumerate() {
            *b = fields[2 + k].parse().map_err(|_| {
                error(
                    line,
                    format!("`{}` is not a lattice coordinate", fields[2 + k]),
                )
            })?;
        }
        for axis in 0..3 {
            let (lo, hi) = (bounds[2 * axis], bounds[2 * axis + 1]);
            if lo > hi || hi >= dims[axis] {
                return Err(error(
                    line,
                    format!(
                        "{} range {lo}..{hi} lies outside the lattice (0..{})",
                        ["x", "y", "z"][axis],
                        dims[axis] - 1
                    ),
                ));
            }
        }
        if name.eq_ignore_ascii_case("medium") {
            continue;
        }
        let cell_type = types
            .id(&name.to_ascii_lowercase())
            .or_else(|| types.id(name))
            .or_else(|| {
                // CompuCell3D's CamelCase names match snake_case ones
                // (`InactiveNeovascular` matches `inactive_neovascular`).
                let squash = |s: &str| s.replace('_', "").to_ascii_lowercase();
                let wanted = squash(name);
                types
                    .names()
                    .iter()
                    .find(|n| squash(n) == wanted)
                    .and_then(|n| types.id(n))
            })
            .ok_or_else(|| {
                error(
                    line,
                    format!(
                        "`{name}` is not a declared cell type ({})",
                        types.names().join(", ")
                    ),
                )
            })?;
        let id = match ids.iter().position(|&(p, _)| p == pif_id) {
            Some(k) => {
                if ids[k].1 != cell_type {
                    return Err(error(
                        line,
                        format!("cell {pif_id} is listed with two types"),
                    ));
                }
                k as u32 + 1
            }
            None => {
                ids.push((pif_id, cell_type));
                ids.len() as u32
            }
        };
        for z in bounds[4]..=bounds[5] {
            for y in bounds[2]..=bounds[3] {
                for x in bounds[0]..=bounds[1] {
                    let s = geometry.index(x, y, z);
                    if sites[s] != 0 && sites[s] != id {
                        return Err(error(
                            line,
                            format!("site ({x}, {y}, {z}) belongs to two cells"),
                        ));
                    }
                    sites[s] = id;
                }
            }
        }
    }
    if ids.is_empty() {
        return Err(SimulationError::invalid(
            "initialization.pif",
            "lists no cell",
        ));
    }
    Ok(Layout {
        sites,
        types: ids.into_iter().map(|(_, t)| t).collect(),
    })
}

/// Writes a snapshot as PIF text: one line per run of equal ids along x.
pub fn write(snapshot: &SimulationSnapshot) -> String {
    let (w, h, d) = (snapshot.width, snapshot.height, snapshot.depth.max(1));
    let mut out = String::new();
    let name = |id: u32| {
        let code = snapshot.cell_types[id as usize] as usize;
        snapshot.type_names[code - 1].as_str()
    };
    for z in 0..d {
        for y in 0..h {
            let row = &snapshot.lattice[((z * h + y) * w) as usize..((z * h + y + 1) * w) as usize];
            let mut x = 0;
            while x < w {
                let id = row[x as usize];
                let mut end = x;
                while end + 1 < w && row[end as usize + 1] == id {
                    end += 1;
                }
                if id != CellId::MEDIUM.get() {
                    out.push_str(&format!("{id} {} {x} {end} {y} {y} {z} {z}\n", name(id)));
                }
                x = end + 1;
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::neighborhood::{Boundaries, BoundaryCondition};

    fn geometry(w: u32, h: u32, d: u32) -> Geometry {
        Geometry {
            width: w,
            height: h,
            depth: d,
            boundaries: Boundaries::uniform(BoundaryCondition::Periodic),
            lattice: Default::default(),
        }
    }

    #[test]
    fn reads_boxes_types_and_medium() {
        let types = CellTypes::new(vec!["condensing".into(), "non_condensing".into()]);
        let text = "# a comment\n\n7 Condensing 0 1 0 0 0 0\n3 Non_Condensing 2 3 1 1 0 0\n\
                    7 condensing 0 0 1 1 0 0\n9 Medium 3 3 0 0 0 0\n";
        let layout = parse(text, &geometry(4, 2, 1), &types).unwrap();
        assert_eq!(layout.sites, [1, 1, 0, 0, 1, 0, 2, 2]);
        assert_eq!(layout.types, [CellType::new(1), CellType::new(2)]);
        assert_eq!(layout.cell_count(), 2);
    }

    #[test]
    fn rejects_bad_input() {
        let types = CellTypes::new(vec!["a".into(), "b".into()]);
        let g = geometry(4, 4, 4);
        for (text, needle) in [
            ("1 a 0 4 0 0 0 0", "outside"),
            ("1 a 2 1 0 0 0 0", "outside"),
            ("1 c 0 0 0 0 0 0", "not a declared"),
            ("1 a 0 1 0 0 0 0\n2 b 1 1 0 0 0 0", "two cells"),
            ("1 a 0 0 0 0 0 0\n1 b 1 1 0 0 0 0", "two types"),
            ("1 a 0 0 0 0", "expected"),
            ("# only a comment", "no cell"),
        ] {
            let err = parse(text, &g, &types).unwrap_err().to_string();
            assert!(err.contains(needle), "{text}: {err}");
        }
    }
}
