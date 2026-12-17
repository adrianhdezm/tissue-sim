//! The Act-model case study of Niculescu, Textor & de Boer (2015, *PLoS Comput. Biol.*
//! 11, e1004280): runs a project of `projects/niculescu-2015/` (or a variant written by
//! `docs/case-studies/niculescu-2015/run.py`) and records what the paper measures, for
//! `docs/case-studies/niculescu-2015/analyze.py`.
//!
//! ```text
//! cargo run --release -p tissue-sim-core --example niculescu_2015 -- \
//!     PROJECT.yaml OUT_DIR UNTIL_MCS [--seed N] [--sample 20] [--track TYPE,...] \
//!     [--scan] [--images 1000,2000] [--activity 5000]
//! ```
//!
//! In OUT_DIR:
//!
//! * `tracks.csv` (`t,id,x,y,length,width,angle,area`): every `--sample` MCS (20) and for
//!   every cell of the `--track` types (default: the `act` types), the centroid unwrapped
//!   across periodic edges, the lengths of the major and minor axes (4√ of the
//!   eigenvalues of the second-moment matrix, the axes of the ellipse with those
//!   moments), the angle of the major axis (radians, in (−π/2, π/2]) and the area;
//! * `scan.csv` (`id,other,t`, with `--scan`): for every tracked cell, each other cell it
//!   touches (shares a face with) and the first MCS at which it did, checked every MCS;
//! * `tNNNNNN.ppm`: pictures at the `--images` times: tracked cells coloured by activity
//!   from green (0) to red (Max_Act), other cells grey (magenta once scanned), the medium
//!   white, cell borders black;
//! * `activity-NNNNNN.csv` (`x,y,id,activity`): the sites of tracked cells at the
//!   `--activity` times;
//! * `timing.txt`: wall time of the run (s) and MCS run.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::time::Instant;

use tissue_sim_core::{Project, Simulation};

type Error = Box<dyn std::error::Error>;

struct Options {
    project: String,
    out: PathBuf,
    until: u64,
    seed: Option<u64>,
    sample: u64,
    track: Vec<String>,
    scan: bool,
    images: Vec<u64>,
    activity: Vec<u64>,
}

fn parse() -> Result<Options, Error> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 3 {
        return Err("usage: niculescu_2015 PROJECT.yaml OUT_DIR UNTIL_MCS [options]".into());
    }
    let mut o = Options {
        project: args[0].clone(),
        out: PathBuf::from(&args[1]),
        until: args[2].parse()?,
        seed: None,
        sample: 20,
        track: Vec::new(),
        scan: false,
        images: Vec::new(),
        activity: Vec::new(),
    };
    let list = |v: &str| -> Result<Vec<u64>, Error> {
        v.split(',')
            .filter(|s| !s.is_empty())
            .map(|s| s.parse::<u64>().map_err(Into::into))
            .collect()
    };
    let mut i = 3;
    while i < args.len() {
        let flag = args[i].as_str();
        if flag == "--scan" {
            o.scan = true;
            i += 1;
            continue;
        }
        let value = args.get(i + 1).ok_or("an option needs a value")?;
        match flag {
            "--seed" => o.seed = Some(value.parse()?),
            "--sample" => o.sample = value.parse()?,
            "--track" => o.track = value.split(',').map(str::to_owned).collect(),
            "--images" => o.images = list(value)?,
            "--activity" => o.activity = list(value)?,
            other => return Err(format!("unknown option {other}").into()),
        }
        i += 2;
    }
    Ok(o)
}

fn min_image(mut d: f64, n: f64) -> f64 {
    if 2.0 * d > n {
        d -= n;
    } else if 2.0 * d <= -n {
        d += n;
    }
    d
}

/// Shape of one cell: centroid (wrapped), axis lengths, angle, area.
struct Shape {
    centre: [f64; 2],
    length: f64,
    width: f64,
    angle: f64,
    area: u32,
}

/// Per cell: reference site, Σd, (Σdx², Σdy², Σdxdy), count.
type Moments = ([f64; 2], [f64; 2], [f64; 3], u32);

/// Shapes of the cells whose type code is in `tracked`.
fn shapes(sim: &Simulation, tracked: &[bool]) -> BTreeMap<u32, Shape> {
    let l = sim.lattice();
    let (w, h) = (l.width() as usize, l.height() as usize);
    let (nw, nh) = (w as f64, h as f64);
    let codes = sim.cell_type_codes();
    let mut acc: BTreeMap<u32, Moments> = BTreeMap::new();
    for (s, &id) in l.sites().iter().enumerate() {
        if id.is_medium() || !tracked[codes[id.index()] as usize] {
            continue;
        }
        let p = [(s % w) as f64, (s / w) as f64];
        let e = acc.entry(id.get()).or_insert((p, [0.0; 2], [0.0; 3], 0));
        let dx = min_image(p[0] - e.0[0], nw);
        let dy = min_image(p[1] - e.0[1], nh);
        e.1[0] += dx;
        e.1[1] += dy;
        e.2[0] += dx * dx;
        e.2[1] += dy * dy;
        e.2[2] += dx * dy;
        e.3 += 1;
    }
    acc.into_iter()
        .map(|(id, (o, s, q, c))| {
            let n = c as f64;
            let (mx, my) = (s[0] / n, s[1] / n);
            let sxx = q[0] / n - mx * mx;
            let syy = q[1] / n - my * my;
            let sxy = q[2] / n - mx * my;
            let tr = sxx + syy;
            let det = sxx * syy - sxy * sxy;
            let disc = (tr * tr / 4.0 - det).max(0.0).sqrt();
            let (l1, l2) = (tr / 2.0 + disc, (tr / 2.0 - disc).max(0.0));
            let angle = 0.5 * (2.0 * sxy).atan2(sxx - syy);
            (
                id,
                Shape {
                    centre: [(o[0] + mx).rem_euclid(nw), (o[1] + my).rem_euclid(nh)],
                    length: 4.0 * l1.sqrt(),
                    width: 4.0 * l2.sqrt(),
                    angle,
                    area: c,
                },
            )
        })
        .collect()
}

/// Cells sharing a face with each tracked cell.
fn touching(sim: &Simulation, tracked: &[bool]) -> BTreeMap<u32, BTreeSet<u32>> {
    let l = sim.lattice();
    let (w, h) = (l.width() as usize, l.height() as usize);
    let codes = sim.cell_type_codes();
    let sites = l.sites();
    let mut out: BTreeMap<u32, BTreeSet<u32>> = BTreeMap::new();
    for (s, &id) in sites.iter().enumerate() {
        let (x, y) = (s % w, s / w);
        for n in [y * w + (x + 1) % w, ((y + 1) % h) * w + x] {
            let other = sites[n];
            if other == id {
                continue;
            }
            for (a, b) in [(id, other), (other, id)] {
                if !a.is_medium() && !b.is_medium() && tracked[codes[a.index()] as usize] {
                    out.entry(a.get()).or_default().insert(b.get());
                }
            }
        }
    }
    out
}

fn write_ppm(
    sim: &Simulation,
    tracked: &[bool],
    scanned: &BTreeSet<u32>,
    max: &[u16],
    path: &PathBuf,
) -> Result<(), Error> {
    let l = sim.lattice();
    let (w, h) = (l.width() as usize, l.height() as usize);
    let codes = sim.cell_type_codes();
    let sites = l.sites();
    let activity = sim.activity();
    let mut f = BufWriter::new(File::create(path)?);
    write!(f, "P6\n{w} {h}\n255\n")?;
    for y in 0..h {
        for x in 0..w {
            let s = y * w + x;
            let id = sites[s];
            let border = [
                y * w + (x + 1) % w,
                ((y + 1) % h) * w + x,
                y * w + (x + w - 1) % w,
                ((y + h - 1) % h) * w + x,
            ]
            .iter()
            .any(|&n| sites[n] != id);
            let rgb: [u8; 3] = if id.is_medium() {
                [255, 255, 255]
            } else if border {
                [0, 0, 0]
            } else if tracked[codes[id.index()] as usize] {
                let m = max[codes[id.index()] as usize].max(1) as f64;
                let a = activity.map_or(0.0, |a| a[s] as f64) / m;
                if a <= 0.0 {
                    [0, 200, 0]
                } else if a < 0.5 {
                    [(255.0 * 2.0 * a) as u8, 220, 0]
                } else {
                    [255, (220.0 * 2.0 * (1.0 - a)) as u8, 0]
                }
            } else if scanned.contains(&id.get()) {
                [220, 0, 220]
            } else {
                [128, 128, 128]
            };
            f.write_all(&rgb)?;
        }
    }
    Ok(())
}

fn main() -> Result<(), Error> {
    let o = parse()?;
    fs::create_dir_all(&o.out)?;
    let mut project = Project::from_yaml(&fs::read_to_string(&o.project)?)?;
    if let Some(seed) = o.seed {
        project.simulation.seed = seed;
    }
    fs::write(o.out.join("project.yaml"), project.to_yaml())?;
    let sim_config = project.simulation.clone();
    let names = sim_config.cell_types.clone();
    let mut tracked = vec![false; names.len() + 1];
    let mut max = vec![0u16; names.len() + 1];
    for rule in &sim_config.act {
        let k = names.iter().position(|n| *n == rule.cell_type).unwrap() + 1;
        max[k] = rule.max as u16;
        if o.track.is_empty() {
            tracked[k] = true;
        }
    }
    for t in &o.track {
        let k = names
            .iter()
            .position(|n| n == t)
            .ok_or(format!("unknown type {t}"))?
            + 1;
        tracked[k] = true;
    }
    let started = Instant::now();
    let mut sim = Simulation::new(sim_config)?;
    let mut tracks = BufWriter::new(File::create(o.out.join("tracks.csv"))?);
    writeln!(tracks, "t,id,x,y,length,width,angle,area")?;
    // Unwrapped centroids.
    let (nw, nh) = (sim.lattice().width() as f64, sim.lattice().height() as f64);
    let mut last: BTreeMap<u32, ([f64; 2], [f64; 2])> = BTreeMap::new();
    let mut first_touch: BTreeMap<(u32, u32), u64> = BTreeMap::new();
    let mut scanned: BTreeSet<u32> = BTreeSet::new();
    let mut record = |sim: &Simulation, t: u64, out: &mut BufWriter<File>| -> Result<(), Error> {
        for (id, s) in shapes(sim, &tracked) {
            let unwrapped = match last.get(&id) {
                Some((wrapped, un)) => [
                    un[0] + min_image(s.centre[0] - wrapped[0], nw),
                    un[1] + min_image(s.centre[1] - wrapped[1], nh),
                ],
                None => s.centre,
            };
            last.insert(id, (s.centre, unwrapped));
            writeln!(
                out,
                "{t},{id},{:.4},{:.4},{:.3},{:.3},{:.4},{}",
                unwrapped[0], unwrapped[1], s.length, s.width, s.angle, s.area
            )?;
        }
        Ok(())
    };
    let mut t = 0u64;
    record(&sim, t, &mut tracks)?;
    while t < o.until {
        sim.run(1);
        t += 1;
        if o.scan {
            for (id, others) in touching(&sim, &tracked) {
                for other in others {
                    first_touch.entry((id, other)).or_insert(t);
                    scanned.insert(other);
                }
            }
        }
        if t % o.sample == 0 {
            record(&sim, t, &mut tracks)?;
        }
        if o.images.contains(&t) {
            write_ppm(
                &sim,
                &tracked,
                &scanned,
                &max,
                &o.out.join(format!("t{t:06}.ppm")),
            )?;
        }
        if o.activity.contains(&t) {
            let mut f = BufWriter::new(File::create(o.out.join(format!("activity-{t:06}.csv")))?);
            writeln!(f, "x,y,id,activity")?;
            let l = sim.lattice();
            let w = l.width() as usize;
            let codes = sim.cell_type_codes();
            let act = sim.activity();
            for (s, &id) in l.sites().iter().enumerate() {
                if !id.is_medium() && tracked[codes[id.index()] as usize] {
                    let a = act.map_or(0, |a| a[s]);
                    writeln!(f, "{},{},{},{}", s % w, s / w, id.get(), a)?;
                }
            }
        }
    }
    tracks.flush()?;
    if o.scan {
        let mut f = BufWriter::new(File::create(o.out.join("scan.csv"))?);
        writeln!(f, "id,other,t")?;
        for ((id, other), t) in &first_touch {
            writeln!(f, "{id},{other},{t}")?;
        }
    }
    fs::write(
        o.out.join("timing.txt"),
        format!("{:.3} {}\n", started.elapsed().as_secs_f64(), o.until),
    )?;
    Ok(())
}
