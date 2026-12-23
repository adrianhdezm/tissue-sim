//! File formats: JSON, CSV tables, PNG lattice renderings.

use std::fs;
use std::io;
use std::path::Path;

use serde::Serialize;
use tissue_sim_core::{CellTypes, Measurements, SimulationSnapshot};

/// Writes pretty-printed JSON.
pub fn write_json(path: &Path, value: &impl Serialize) -> io::Result<()> {
    let text = serde_json::to_string_pretty(value).map_err(io::Error::other)?;
    fs::write(path, text + "\n")
}

/// Writes a measurement series as CSV (header + one row per sample).
pub fn write_measurements_csv(
    path: &Path,
    types: &CellTypes,
    series: &[Measurements],
) -> io::Result<()> {
    let mut text = Measurements::csv_header_for(types);
    text.push('\n');
    for m in series {
        text.push_str(&m.csv_row());
        text.push('\n');
    }
    fs::write(path, text)
}

/// Writes the type–type correlation C(r), r = 1..=n, at every sample time
/// (`mcs,c_1,…,c_n`; see [`tissue_sim_core::correlation`]).
pub fn write_correlation_csv(path: &Path, n: u32, rows: &[(u64, Vec<f64>)]) -> io::Result<()> {
    let mut text = tissue_sim_core::correlation::csv_header(n);
    text.push('\n');
    for (t, values) in rows {
        text.push_str(&t.to_string());
        for v in values {
            text.push(',');
            text.push_str(&v.to_string());
        }
        text.push('\n');
    }
    fs::write(path, text)
}

/// A numeric CSV table addressed by column name.
#[derive(Debug, Clone, Default)]
pub struct Table {
    columns: Vec<String>,
    rows: Vec<Vec<f64>>,
}

impl Table {
    /// Builds a table from in-memory measurements.
    pub fn from_measurements(types: &CellTypes, series: &[Measurements]) -> Self {
        Self {
            columns: Measurements::columns_for(types),
            rows: series.iter().map(Measurements::values).collect(),
        }
    }

    /// Reads a CSV file written by [`write_measurements_csv`].
    pub fn read_csv(path: &Path) -> io::Result<Self> {
        let text = fs::read_to_string(path)?;
        let mut lines = text.lines();
        let header = lines
            .next()
            .ok_or_else(|| io::Error::other(format!("{}: empty CSV", path.display())))?;
        let columns: Vec<String> = header.split(',').map(str::to_owned).collect();
        let mut rows = Vec::new();
        for (n, line) in lines.enumerate().filter(|(_, l)| !l.trim().is_empty()) {
            let row = line
                .split(',')
                .map(|v| v.trim().parse::<f64>())
                .collect::<Result<Vec<_>, _>>()
                .map_err(|e| {
                    io::Error::other(format!("{}: line {}: {e}", path.display(), n + 2))
                })?;
            if row.len() != columns.len() {
                return Err(io::Error::other(format!(
                    "{}: line {} has {} fields, expected {}",
                    path.display(),
                    n + 2,
                    row.len(),
                    columns.len()
                )));
            }
            rows.push(row);
        }
        Ok(Self { columns, rows })
    }

    /// All values of a column.
    pub fn column(&self, name: &str) -> Option<Vec<f64>> {
        let i = self.columns.iter().position(|c| c == name)?;
        Some(self.rows.iter().map(|r| r[i]).collect())
    }

    /// Value of `name` in the row whose `mcs` equals `t` (within 1e-9).
    pub fn value_at(&self, name: &str, t: f64) -> Option<f64> {
        let mcs = self.column("mcs")?;
        let values = self.column(name)?;
        mcs.iter()
            .position(|&m| (m - t).abs() < 1e-9)
            .map(|i| values[i])
    }
}

/// RGB colours of the grayscale rendering (dark black, light grey, medium white).
pub mod palette {
    /// Dark (cohesive) cells: black.
    pub const DARK: [u8; 3] = [24, 24, 24];
    /// Light cells: light grey.
    pub const LIGHT: [u8; 3] = [208, 208, 208];
    /// Extracellular medium: white.
    pub const MEDIUM: [u8; 3] = [255, 255, 255];
    /// Cell boundaries.
    pub const OUTLINE: [u8; 3] = [112, 112, 112];
    /// Types declared after the first two, in order (cycled).
    pub const MORE: [[u8; 3]; 6] = [
        [31, 119, 180],
        [214, 39, 40],
        [44, 160, 44],
        [148, 103, 189],
        [255, 127, 14],
        [140, 86, 75],
    ];

    /// Colour of the biological type with code `code` (≥ 1): dark, light, then
    /// [`MORE`].
    pub fn of_type(code: u8) -> [u8; 3] {
        match code {
            1 => DARK,
            2 => LIGHT,
            c => MORE[(c as usize - 3) % MORE.len()],
        }
    }
}

/// Rectangle of lattice sites `[x0, x1) × [y0, y1)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Crop {
    pub x0: u32,
    pub y0: u32,
    pub x1: u32,
    pub y1: u32,
}

impl Crop {
    /// The whole lattice.
    pub fn full(s: &SimulationSnapshot) -> Self {
        Self {
            x0: 0,
            y0: 0,
            x1: s.width,
            y1: s.height,
        }
    }

    /// Smallest square containing every non-medium site of all snapshots, padded by `pad`
    /// sites and clamped to the lattice.
    pub fn union_bbox(snapshots: &[&SimulationSnapshot], pad: u32) -> Self {
        let first = snapshots[0];
        let (mut x0, mut y0, mut x1, mut y1) = (u32::MAX, u32::MAX, 0, 0);
        for s in snapshots {
            for (i, &id) in s.lattice.iter().enumerate() {
                if id != 0 {
                    let (x, y) = (i as u32 % s.width, i as u32 / s.width);
                    x0 = x0.min(x);
                    y0 = y0.min(y);
                    x1 = x1.max(x + 1);
                    y1 = y1.max(y + 1);
                }
            }
        }
        if x0 == u32::MAX {
            return Self::full(first);
        }
        let side = (x1 - x0).max(y1 - y0) + 2 * pad;
        let cx = (x0 + x1) / 2;
        let cy = (y0 + y1) / 2;
        let half = side / 2;
        let x0 = cx.saturating_sub(half);
        let y0 = cy.saturating_sub(half);
        Self {
            x0,
            y0,
            x1: (x0 + side).min(first.width),
            y1: (y0 + side).min(first.height),
        }
    }
}

/// Renders a snapshot as RGB pixels: each site becomes a `scale × scale` block coloured by
/// cell type; with `outlines`, a one-pixel line is drawn where neighbouring sites belong to
/// different cells. Returns `(width_px, height_px, rgb)`.
pub fn render_rgb(
    s: &SimulationSnapshot,
    crop: Crop,
    scale: u32,
    outlines: bool,
) -> (u32, u32, Vec<u8>) {
    let (cw, ch) = (crop.x1 - crop.x0, crop.y1 - crop.y0);
    // A hexagonal lattice is drawn as it is laid out: the rows are √3/2 apart and an
    // even row sits half a site to the right of an odd one.
    let rows = row_height(s.hex, scale);
    let (pw, ph) = (cw * scale, ch * rows);
    let mut rgb = Vec::with_capacity((pw * ph * 3) as usize);
    let id_at = |x: u32, y: u32| s.lattice[(y * s.width + x) as usize];
    for py in 0..ph {
        let y = crop.y0 + py / rows;
        let shift = row_shift(s.hex, scale, y);
        for px in 0..pw {
            let column = (px + pw - shift) % pw;
            let x = crop.x0 + column / scale;
            let id = id_at(x, y);
            let mut colour = match s.cell_types[id as usize] {
                0 => palette::MEDIUM,
                code => palette::of_type(code),
            };
            if outlines && scale >= 2 {
                let right_edge = column % scale == scale - 1 && x + 1 < s.width;
                let bottom_edge = py % rows == rows - 1 && y + 1 < s.height;
                if (right_edge && id_at(x + 1, y) != id) || (bottom_edge && id_at(x, y + 1) != id) {
                    colour = palette::OUTLINE;
                }
            }
            rgb.extend_from_slice(&colour);
        }
    }
    (pw, ph, rgb)
}

/// Pixel height of one lattice row: `scale`, or `scale·√3/2` on a hexagonal lattice,
/// where the rows are that much closer together than the sites of a row.
pub fn row_height(hex: bool, scale: u32) -> u32 {
    if hex {
        (((scale as f64) * (3.0f64).sqrt() / 2.0).round() as u32).max(1)
    } else {
        scale
    }
}

/// How far right row `y` is drawn, in pixels: half a site for the even rows of a
/// hexagonal lattice, nothing otherwise.
pub fn row_shift(hex: bool, scale: u32, y: u32) -> u32 {
    if hex && y % 2 == 0 { scale / 2 } else { 0 }
}

/// Renders a field sampled at every lattice site (row-major) as grayscale: white at
/// `lo`, black at `hi` (the convention of Izaguirre et al. 2004, Fig. 2).
#[allow(clippy::too_many_arguments)]
pub fn render_field(
    values: &[f64],
    width: u32,
    height: u32,
    crop: Crop,
    scale: u32,
    lo: f64,
    hi: f64,
    hex: bool,
) -> (u32, u32, Vec<u8>) {
    debug_assert_eq!(values.len(), (width * height) as usize);
    let (cw, ch) = (crop.x1 - crop.x0, crop.y1 - crop.y0);
    let rows = row_height(hex, scale);
    let (pw, ph) = (cw * scale, ch * rows);
    let span = if hi > lo { hi - lo } else { 1.0 };
    let mut rgb = Vec::with_capacity((pw * ph * 3) as usize);
    for py in 0..ph {
        let y = crop.y0 + py / rows;
        let shift = row_shift(hex, scale, y);
        for px in 0..pw {
            let x = crop.x0 + ((px + pw - shift) % pw) / scale;
            let v = ((values[(y * width + x) as usize] - lo) / span).clamp(0.0, 1.0);
            let g = (255.0 * (1.0 - v)).round() as u8;
            rgb.extend_from_slice(&[g, g, g]);
        }
    }
    (pw, ph, rgb)
}

/// Writes the morphogenesis observables as CSV.
pub fn write_morphogenesis_csv(
    path: &Path,
    rows: &[tissue_sim_core::MorphogenesisMeasurements],
) -> io::Result<()> {
    let mut out = tissue_sim_core::MorphogenesisMeasurements::csv_header();
    out.push('\n');
    for row in rows {
        out.push_str(&row.csv_row());
        out.push('\n');
    }
    fs::write(path, out)
}

/// Writes the biology rows (one per sample) as CSV.
pub fn write_biology_csv(
    path: &Path,
    rows: &[tissue_sim_core::BiologyMeasurements],
) -> io::Result<()> {
    let mut out = String::new();
    if let Some(first) = rows.first() {
        out.push_str(&first.csv_header());
        out.push('\n');
    }
    for row in rows {
        out.push_str(&row.csv_row());
        out.push('\n');
    }
    fs::write(path, out)
}

/// Encodes RGB pixels as PNG.
pub fn encode_png(width: u32, height: u32, rgb: &[u8]) -> io::Result<Vec<u8>> {
    let mut bytes = Vec::new();
    {
        let mut encoder = png::Encoder::new(&mut bytes, width, height);
        encoder.set_color(png::ColorType::Rgb);
        encoder.set_depth(png::BitDepth::Eight);
        let mut writer = encoder.write_header().map_err(io::Error::other)?;
        writer.write_image_data(rgb).map_err(io::Error::other)?;
    }
    Ok(bytes)
}

/// Standard base64 (RFC 4648) encoding, for embedding PNGs in SVG.
pub fn base64(data: &[u8]) -> String {
    const ALPHABET: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(data.len().div_ceil(3) * 4);
    for chunk in data.chunks(3) {
        let b = [
            chunk[0],
            *chunk.get(1).unwrap_or(&0),
            *chunk.get(2).unwrap_or(&0),
        ];
        let n = (b[0] as u32) << 16 | (b[1] as u32) << 8 | b[2] as u32;
        for i in 0..4 {
            if i <= chunk.len() {
                out.push(ALPHABET[(n >> (18 - 6 * i) & 63) as usize] as char);
            } else {
                out.push('=');
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn base64_known_vectors() {
        assert_eq!(base64(b""), "");
        assert_eq!(base64(b"f"), "Zg==");
        assert_eq!(base64(b"fo"), "Zm8=");
        assert_eq!(base64(b"foo"), "Zm9v");
        assert_eq!(base64(b"foobar"), "Zm9vYmFy");
    }

    fn snapshot() -> SimulationSnapshot {
        SimulationSnapshot {
            version: "test".into(),
            width: 4,
            height: 3,
            depth: 1,
            seed: 1,
            mcs: 0.0,
            attempts: 0,
            annealing_mcs: 0,
            hex: false,
            lattice: vec![0, 0, 0, 0, 0, 1, 2, 0, 0, 0, 0, 0],
            cell_types: vec![0, 1, 2],
            type_names: tissue_sim_core::default_type_names(),
        }
    }

    #[test]
    fn render_colours_and_outlines() {
        let s = snapshot();
        let (w, h, rgb) = render_rgb(&s, Crop::full(&s), 1, false);
        assert_eq!((w, h, rgb.len()), (4, 3, 36));
        let px = |x: usize, y: usize| &rgb[(y * 4 + x) * 3..(y * 4 + x) * 3 + 3];
        assert_eq!(px(1, 1), palette::DARK);
        assert_eq!(px(2, 1), palette::LIGHT);
        assert_eq!(px(0, 0), palette::MEDIUM);
        let (_, _, rgb) = render_rgb(&s, Crop::full(&s), 3, true);
        // Right column of the dark site's block borders the light cell.
        let i = ((4 * 3) * (3 + 1) + (3 + 2)) * 3;
        assert_eq!(&rgb[i..i + 3], palette::OUTLINE);
        assert!(
            !encode_png(4, 3, &render_rgb(&s, Crop::full(&s), 1, false).2)
                .unwrap()
                .is_empty()
        );
    }

    #[test]
    fn bbox_covers_aggregate() {
        let s = snapshot();
        let c = Crop::union_bbox(&[&s], 0);
        assert!(c.x0 <= 1 && c.x1 >= 3 && c.y0 <= 1 && c.y1 >= 2);
    }

    #[test]
    fn table_roundtrip() {
        let dir = std::env::temp_dir().join(format!("tissue-sim-table-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let path = dir.join("t.csv");
        fs::write(&path, "mcs,x\n0,1.5\n10,2\n").unwrap();
        let t = Table::read_csv(&path).unwrap();
        assert_eq!(t.column("mcs").unwrap().len(), 2);
        assert_eq!(t.column("x").unwrap(), vec![1.5, 2.0]);
        assert_eq!(t.value_at("x", 10.0), Some(2.0));
        assert!(t.column("y").is_none());
        fs::remove_dir_all(dir).unwrap();
    }
}
