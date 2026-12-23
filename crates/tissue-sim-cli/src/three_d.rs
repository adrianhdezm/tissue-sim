//! Outputs of 3D runs: binary snapshots, orthogonal slices, projections of one type,
//! cross-sections perpendicular to the growth axis, and the `export` command (VTK, PIF).
//!
//! 2D runs keep their JSON snapshots and figures unchanged.

use std::fs;
use std::path::{Path, PathBuf};

use tissue_sim_core::{Project, Side, SimulationSnapshot};

use crate::commands::{CliError, Result};
use crate::export::{self, Crop, palette};
use crate::figures::{Panel, panel_grid_svg};

/// Snapshot file of time `t` and tag (`raw`, `annealed`): JSON in 2D, the binary
/// encoding (`.tsnap`) in 3D.
pub fn snapshot_path(dir: &Path, t: u64, tag: &str, three_d: bool) -> PathBuf {
    let ext = if three_d { "tsnap" } else { "json" };
    dir.join(format!("snapshots/t{t:05}_{tag}.{ext}"))
}

/// Writes a snapshot in the format of its dimension.
pub fn write_snapshot(path: &Path, snapshot: &SimulationSnapshot) -> Result<()> {
    let io = |e: std::io::Error| CliError::Io(format!("{}: {e}", path.display()));
    if snapshot.depth > 1 {
        fs::write(path, snapshot.to_binary()).map_err(io)
    } else {
        export::write_json(path, snapshot).map_err(io)
    }
}

/// Reads a snapshot file in either format.
pub fn read_snapshot(path: &Path) -> Result<SimulationSnapshot> {
    let bytes = fs::read(path).map_err(|e| CliError::Io(format!("{}: {e}", path.display())))?;
    let parsed = if bytes.starts_with(tissue_sim_core::snapshot::BINARY_MAGIC) {
        SimulationSnapshot::from_binary(&bytes)
    } else {
        serde_json::from_slice(&bytes).map_err(|e| e.to_string())
    };
    parsed.map_err(|e| CliError::Io(format!("{}: {e}", path.display())))
}

/// Reads the snapshot of time `t` and `tag` of a run directory, in whichever format it
/// was written.
pub fn read_run_snapshot(dir: &Path, t: u64, tag: &str) -> Result<SimulationSnapshot> {
    let binary = snapshot_path(dir, t, tag, true);
    if binary.exists() {
        read_snapshot(&binary)
    } else {
        read_snapshot(&snapshot_path(dir, t, tag, false))
    }
}

fn png_of(snapshot: &SimulationSnapshot, scale: u32) -> Result<(u32, u32, Vec<u8>)> {
    let (w, h, rgb) = export::render_rgb(snapshot, Crop::full(snapshot), scale, true);
    let png = export::encode_png(w, h, &rgb).map_err(|e| CliError::Io(e.to_string()))?;
    Ok((w, h, png))
}

fn write_file(path: &Path, bytes: &[u8]) -> Result<()> {
    fs::write(path, bytes).map_err(|e| CliError::Io(format!("{}: {e}", path.display())))
}

/// Writes the xz and yz slices through the middle of a 3D snapshot
/// (`tNNNNN_<tag>_xz.png`, `_yz.png`; the xy slice is `tNNNNN_<tag>.png`).
pub fn write_slices(dir: &Path, t: u64, tag: &str, snapshot: &SimulationSnapshot) -> Result<()> {
    for (axis, name, at) in [
        (1, "xz", snapshot.height / 2),
        (0, "yz", snapshot.width / 2),
    ] {
        let (_, _, png) = png_of(&snapshot.slice(axis, at), 3)?;
        write_file(
            &dir.join(format!("snapshots/t{t:05}_{tag}_{name}.png")),
            &png,
        )?;
    }
    Ok(())
}

/// The cells of type `code` (every cell if `None`) seen from the front (z = 0) along z:
/// each pixel shows the first such site, paler the deeper it lies, with outlines between
/// cells.
pub fn projection_rgb(s: &SimulationSnapshot, code: Option<u8>, scale: u32) -> (u32, u32, Vec<u8>) {
    let (w, h, d) = (s.width, s.height, s.depth.max(1));
    let mut first = vec![(u32::MAX, 0u32); (w * h) as usize];
    for y in 0..h {
        for x in 0..w {
            for z in 0..d {
                let id = s.lattice[((z * h + y) * w + x) as usize];
                let t = s.cell_types[id as usize];
                if t != 0 && code.is_none_or(|c| c == t) {
                    first[(y * w + x) as usize] = (z, id);
                    break;
                }
            }
        }
    }
    let (pw, ph) = (w * scale, h * scale);
    let mut rgb = Vec::with_capacity((pw * ph * 3) as usize);
    for py in 0..ph {
        let y = py / scale;
        for px in 0..pw {
            let x = px / scale;
            let (z, id) = first[(y * w + x) as usize];
            let mut colour = if z == u32::MAX {
                palette::MEDIUM
            } else {
                let base = palette::of_type(s.cell_types[id as usize]);
                let k = 0.75 * z as f64 / (d - 1).max(1) as f64;
                base.map(|c| (c as f64 * (1.0 - k) + 255.0 * k).round() as u8)
            };
            if z != u32::MAX && scale >= 2 {
                let right = px % scale == scale - 1 && x + 1 < w;
                let below = py % scale == scale - 1 && y + 1 < h;
                if (right && first[(y * w + x + 1) as usize].1 != id)
                    || (below && first[((y + 1) * w + x) as usize].1 != id)
                {
                    colour = palette::OUTLINE;
                }
            }
            rgb.extend_from_slice(&colour);
        }
    }
    (pw, ph, rgb)
}

/// Axis perpendicular to the cross-sections of a limb growing from `side`, and whether
/// the distal direction runs towards lower indices.
fn growth_axis(side: Side) -> (usize, bool) {
    match side {
        Side::Left => (0, false),
        Side::Right => (0, true),
        Side::Top => (1, false),
        Side::Bottom => (1, true),
        Side::Front => (2, false),
        Side::Back => (2, true),
    }
}

/// Writes the figures of a 3D run from its last snapshot:
/// `figures/slices.svg` (the three orthogonal middle slices), `figures/projections.svg`
/// (every cell, then each type alone, seen along z: the paper's "condensing cells only"
/// view) and, with morphogenesis, `figures/cross_sections.svg` (four slices
/// perpendicular to the growth axis through the tissue).
pub fn write_figures(
    dir: &Path,
    project: &Project,
    last: &(u64, SimulationSnapshot),
) -> Result<()> {
    let (t, s) = last;
    let caption = vec![format!("t = {t} MCS, {}.", project.simulation.size_label())];
    let mut slices = Vec::new();
    for (axis, label, at) in [
        (2, "xy", s.depth / 2),
        (1, "xz", s.height / 2),
        (0, "yz", s.width / 2),
    ] {
        let (w, h, png) = png_of(&s.slice(axis, at), 3)?;
        slices.push(Panel {
            label: format!("{label} slice at the middle"),
            png,
            width: w,
            height: h,
        });
    }
    let svg = panel_grid_svg("Orthogonal slices", &slices, 3, 260.0, &caption);
    write_file(&dir.join("figures/slices.svg"), svg.as_bytes())?;

    let mut views = Vec::new();
    let mut codes: Vec<(Option<u8>, String)> = vec![(None, "every cell".into())];
    for (k, name) in s.type_names.iter().enumerate() {
        codes.push((Some(k as u8 + 1), format!("{name} only")));
    }
    for (code, label) in codes {
        let (w, h, rgb) = projection_rgb(s, code, 3);
        let png = export::encode_png(w, h, &rgb).map_err(|e| CliError::Io(e.to_string()))?;
        views.push(Panel {
            label,
            png,
            width: w,
            height: h,
        });
    }
    let mut caption_p = caption.clone();
    caption_p.push("Seen along z from z = 0; deeper sites are paler.".into());
    let svg = panel_grid_svg("Projections", &views, 3, 260.0, &caption_p);
    write_file(&dir.join("figures/projections.svg"), svg.as_bytes())?;

    if let Some(m) = &project.simulation.morphogenesis {
        let (axis, reversed) = growth_axis(m.proximal_side);
        let len = [s.width, s.height, s.depth][axis];
        // Distal extent of the tissue along the axis.
        let mut reach = 0u32;
        for (i, &id) in s.lattice.iter().enumerate() {
            if id != 0 {
                let i = i as u32;
                let coord = [
                    i % s.width,
                    (i / s.width) % s.height,
                    i / (s.width * s.height),
                ];
                let d = if reversed {
                    len - 1 - coord[axis]
                } else {
                    coord[axis]
                };
                reach = reach.max(d + 1);
            }
        }
        let mut panels = Vec::new();
        for k in 0..4u32 {
            let d = (reach * (2 * k + 1)) / 8;
            let at = if reversed { len - 1 - d } else { d };
            let (w, h, png) = png_of(&s.slice(axis, at), 4)?;
            panels.push(Panel {
                label: format!("{d} sites from the proximal edge"),
                png,
                width: w,
                height: h,
            });
        }
        let svg = panel_grid_svg(
            "Cross-sections perpendicular to the growth axis",
            &panels,
            4,
            200.0,
            &caption,
        );
        write_file(&dir.join("figures/cross_sections.svg"), svg.as_bytes())?;
    }
    Ok(())
}

/// Output format of `export`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Vtk,
    Pif,
}

impl Format {
    fn extension(self) -> &'static str {
        match self {
            Format::Vtk => "vti",
            Format::Pif => "pif",
        }
    }
}

fn is_snapshot_file(path: &Path) -> bool {
    matches!(
        path.extension().and_then(|e| e.to_str()),
        Some("json" | "tsnap")
    ) && path
        .file_name()
        .and_then(|n| n.to_str())
        .is_some_and(|n| n.starts_with('t'))
}

/// `tissue-sim export`: converts one snapshot file, or every snapshot of a run
/// directory, to VTK ImageData or PIF.
pub fn export(input: &Path, format: Format, output: Option<&Path>) -> Result<()> {
    let files: Vec<PathBuf> = if input.is_dir() {
        if output.is_some() {
            return Err(CliError::Usage(
                "--output applies to a single snapshot file; a run directory is exported next to its snapshots"
                    .into(),
            ));
        }
        let snapshots = input.join("snapshots");
        let mut files: Vec<PathBuf> = fs::read_dir(&snapshots)
            .map_err(|e| CliError::Io(format!("{}: {e}", snapshots.display())))?
            .filter_map(|e| e.ok().map(|e| e.path()))
            .filter(|p| is_snapshot_file(p))
            .collect();
        files.sort();
        files
    } else {
        vec![input.to_path_buf()]
    };
    if files.is_empty() {
        return Err(CliError::Usage(format!(
            "no snapshot in {}",
            input.display()
        )));
    }
    for file in &files {
        let snapshot = read_snapshot(file)?;
        let target = match output {
            Some(o) if files.len() == 1 => o.to_path_buf(),
            _ => file.with_extension(format.extension()),
        };
        let bytes = match format {
            Format::Vtk => tissue_sim_core::vtk::image_data(&snapshot, &[]),
            Format::Pif => tissue_sim_core::pif::write(&snapshot).into_bytes(),
        };
        write_file(&target, &bytes)?;
        eprintln!("wrote {}", target.display());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cube() -> SimulationSnapshot {
        // 2 × 2 × 3: cell 1 (dark) only at z = 2 in column (0, 0); cell 2 (light) fills
        // column (1, 1) from z = 0.
        let mut lattice = vec![0u32; 12];
        lattice[8] = 1; // (0, 0, 2)
        for z in 0..3 {
            lattice[z * 4 + 3] = 2; // (1, 1, z)
        }
        SimulationSnapshot {
            version: "test".into(),
            width: 2,
            height: 2,
            depth: 3,
            seed: 1,
            mcs: 0.0,
            attempts: 0,
            annealing_mcs: 0,
            hex: false,
            lattice,
            cell_types: vec![0, 1, 2],
            type_names: tissue_sim_core::cell::default_type_names(),
        }
    }

    #[test]
    fn projections_show_the_first_site_paler_with_depth() {
        let s = cube();
        let (w, h, rgb) = projection_rgb(&s, None, 1);
        assert_eq!((w, h), (2, 2));
        let px = |x: usize, y: usize| &rgb[(y * 2 + x) * 3..(y * 2 + x) * 3 + 3];
        // Dark at the back (z = 2 of 3): 75% towards white.
        assert_eq!(px(0, 0), [197, 197, 197]);
        assert_eq!(px(1, 1), palette::LIGHT);
        assert_eq!(px(1, 0), palette::MEDIUM);
        // Light only: the dark cell disappears.
        let (_, _, rgb) = projection_rgb(&s, Some(2), 1);
        assert_eq!(&rgb[..3], palette::MEDIUM);
    }

    #[test]
    fn snapshots_round_trip_in_both_formats() {
        let dir = std::env::temp_dir().join(format!("tissue-sim-3d-{}", std::process::id()));
        fs::create_dir_all(dir.join("snapshots")).unwrap();
        let s = cube();
        let binary = snapshot_path(&dir, 5, "raw", true);
        write_snapshot(&binary, &s).unwrap();
        assert_eq!(read_run_snapshot(&dir, 5, "raw").unwrap(), s);
        let flat = s.layer(0);
        let json = snapshot_path(&dir, 6, "raw", false);
        write_snapshot(&json, &flat).unwrap();
        assert_eq!(read_run_snapshot(&dir, 6, "raw").unwrap(), flat);
        export(&dir, Format::Pif, None).unwrap();
        let text = fs::read_to_string(dir.join("snapshots/t00005_raw.pif")).unwrap();
        assert_eq!(
            text,
            "2 light 1 1 1 1 0 0\n2 light 1 1 1 1 1 1\n1 dark 0 0 0 0 2 2\n2 light 1 1 1 1 2 2\n"
        );
        fs::remove_dir_all(&dir).unwrap();
    }
}
