//! VTK ImageData (`.vti`) for ParaView and other VTK readers.
//!
//! Every lattice site is one voxel (VTK *cell*) of unit size; the voxel of site
//! `(x, y, z)` spans `[x, x + 1] × [y, y + 1] × [z, z + 1]`. VTK orders cells with x
//! fastest, then y, then z, as TissueSim's index `(z·H + y)·W + x`, so the arrays are
//! written as stored. The `y` axis points down the images TissueSim draws (row 0 at the
//! top) and up in VTK's view.
//!
//! The arrays are appended raw (`<AppendedData encoding="raw">`) with 64-bit size
//! headers: `cell_id` (UInt32), `cell_type` (UInt8, 0 = medium, then the declared types
//! in order) and any fields passed in (Float64).

use crate::snapshot::SimulationSnapshot;

/// The `.vti` file of a snapshot, with optional per-site fields.
pub fn image_data(snapshot: &SimulationSnapshot, fields: &[(&str, &[f64])]) -> Vec<u8> {
    let (w, h, d) = (snapshot.width, snapshot.height, snapshot.depth.max(1));
    let n = snapshot.lattice.len();
    let types: Vec<u8> = snapshot
        .lattice
        .iter()
        .map(|&id| snapshot.cell_types[id as usize])
        .collect();
    let mut arrays: Vec<(String, &'static str, Vec<u8>)> = vec![
        (
            "cell_id".into(),
            "UInt32",
            snapshot
                .lattice
                .iter()
                .flat_map(|v| v.to_le_bytes())
                .collect(),
        ),
        ("cell_type".into(), "UInt8", types),
    ];
    for (name, values) in fields {
        assert_eq!(values.len(), n, "field {name} has one value per site");
        arrays.push((
            (*name).to_owned(),
            "Float64",
            values.iter().flat_map(|v| v.to_le_bytes()).collect(),
        ));
    }
    let names: Vec<String> = snapshot
        .type_names
        .iter()
        .enumerate()
        .map(|(k, t)| format!("{}={t}", k + 1))
        .collect();
    let mut xml = String::new();
    xml.push_str("<?xml version=\"1.0\"?>\n");
    xml.push_str(
        "<VTKFile type=\"ImageData\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\">\n",
    );
    xml.push_str(&format!(
        "  <!-- TissueSim {} t = {} MCS, cell_type codes: 0=medium {} -->\n",
        snapshot.version,
        snapshot.mcs,
        names.join(" ")
    ));
    let extent = format!("0 {w} 0 {h} 0 {d}");
    xml.push_str(&format!(
        "  <ImageData WholeExtent=\"{extent}\" Origin=\"0 0 0\" Spacing=\"1 1 1\">\n"
    ));
    xml.push_str(&format!("    <Piece Extent=\"{extent}\">\n"));
    xml.push_str("      <CellData Scalars=\"cell_type\">\n");
    let mut offset = 0usize;
    for (name, kind, bytes) in &arrays {
        xml.push_str(&format!(
            "        <DataArray type=\"{kind}\" Name=\"{name}\" format=\"appended\" offset=\"{offset}\"/>\n"
        ));
        offset += 8 + bytes.len();
    }
    xml.push_str("      </CellData>\n    </Piece>\n  </ImageData>\n");
    xml.push_str("  <AppendedData encoding=\"raw\">\n   _");
    let mut out = xml.into_bytes();
    for (_, _, bytes) in &arrays {
        out.extend_from_slice(&(bytes.len() as u64).to_le_bytes());
        out.extend_from_slice(bytes);
    }
    out.extend_from_slice(b"\n  </AppendedData>\n</VTKFile>\n");
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn layout_and_offsets() {
        let snapshot = SimulationSnapshot {
            version: "x".into(),
            width: 2,
            height: 2,
            depth: 2,
            seed: 1,
            mcs: 0.0,
            attempts: 0,
            annealing_mcs: 0,
            hex: false,
            lattice: vec![0, 1, 1, 2, 2, 2, 0, 1],
            cell_types: vec![0, 1, 2],
            type_names: crate::cell::default_type_names(),
        };
        let field = [0.5; 8];
        let bytes = image_data(&snapshot, &[("activator", &field)]);
        let text = String::from_utf8_lossy(&bytes);
        assert!(text.contains("WholeExtent=\"0 2 0 2 0 2\""));
        assert!(text.contains("Name=\"cell_id\" format=\"appended\" offset=\"0\""));
        assert!(text.contains("Name=\"cell_type\" format=\"appended\" offset=\"40\""));
        assert!(text.contains("Name=\"activator\" format=\"appended\" offset=\"56\""));
        // The data block: `_`, then each array with its 8-byte size.
        let start = bytes.windows(4).position(|w| w == b"   _").unwrap() + 4;
        assert_eq!(&bytes[start..start + 8], &32u64.to_le_bytes());
        assert_eq!(&bytes[start + 8 + 4..start + 8 + 8], &1u32.to_le_bytes());
        let types = start + 40 + 8;
        assert_eq!(&bytes[types..types + 8], &[0, 1, 1, 2, 2, 2, 0, 1]);
    }
}
