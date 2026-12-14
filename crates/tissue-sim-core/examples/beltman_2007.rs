//! The T-cell–DC case study of Beltman, Marée & de Boer (2007, *Immunology and Cell
//! Biology* 85, 306): runs a project of `projects/beltman-2007/` and records what the
//! paper measures, for `docs/case-studies/beltman-2007/analyze.py`.
//!
//! ```text
//! cargo run --release -p tissue-sim-core --example beltman_2007 -- \
//!     PROJECT.yaml OUT_DIR UNTIL_MCS [--start 5000] [--track st|t] [--contacts st|t] \
//!     [--seed N] [--checkpoint-every 3600] [--snapshots 5000,8600] \
//!     [--contact-every 20] [--names nst,st,dc,agdc]
//! ```
//!
//! The same runner serves the companion paper, Beltman et al. (2007, *J. Exp. Med.* 204,
//! 771; `projects/beltman-2007-topology/`), whose cells are only `t_cell` and `dc`:
//! `--names t_cell,t_cell,dc,dc` maps both T-cell roles onto `t_cell` and both DC roles
//! onto `dc`, so every T cell is tracked and every T cell–DC contact recorded.
//!
//! From `--start` (5000 MCS, the paper's time 00:00) on, in OUT_DIR:
//!
//! * `tracks.csv` (`t,id,type,x,y,z`): the centre of mass of every tracked T cell every
//!   10 MCS, unwrapped across the periodic edges (µm, 1 site = 1 µm). `--track st` (the
//!   default) tracks the specific T cells, `--track t` every T cell;
//! * `contacts.csv` (`tcell,ttype,dc,dctype,start,end`): contact episodes sampled every
//!   20 MCS; a contact is at least one face (non-diagonal) neighbour pair. `start` is the
//!   first sample in contact, `end` the first sample out of contact (−1: still in
//!   contact at the end of the run; `--contact-every` sets the sampling interval).
//!   `--contacts st` (the default) records specific T
//!   cells with antigen-bearing DCs, `--contacts t` every T cell with every DC;
//! * `dcs.csv` (`t,id,type,volume,surface,surface26`) every 600 MCS: `surface` is the
//!   number of face neighbour pairs joining the DC to another cell or the ECM (the
//!   *Immunol. Cell Biol.* paper's measure, 1800 µm² in vivo), `surface26` the same over
//!   all 26 neighbours (the *J. Exp. Med.* paper's surface P);
//! * `biology.csv`: the engine's observables every 600 MCS;
//! * `tNNNNNN.tsnap`: snapshots at the `--snapshots` times;
//! * `checkpoint.bin` and `runner.json` every `--checkpoint-every` MCS. Run again with the
//!   same arguments and the run resumes from them, bit for bit.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File, OpenOptions};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use tissue_sim_core::{CellId, Project, Simulation};

type Error = Box<dyn std::error::Error>;

struct Options {
    project: String,
    out: PathBuf,
    until: u64,
    start: u64,
    track_all: bool,
    contacts_all: bool,
    seed: Option<u64>,
    checkpoint_every: u64,
    snapshots: Vec<u64>,
    contact_every: u64,
    names: [String; 4],
}

fn parse() -> Result<Options, Error> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 3 {
        return Err("usage: beltman_2007 PROJECT.yaml OUT_DIR UNTIL_MCS [options]".into());
    }
    let mut o = Options {
        project: args[0].clone(),
        out: PathBuf::from(&args[1]),
        until: args[2].parse()?,
        start: 5000,
        track_all: false,
        contacts_all: false,
        seed: None,
        checkpoint_every: 3600,
        snapshots: Vec::new(),
        contact_every: 20,
        names: ["nst", "st", "dc", "agdc"].map(String::from),
    };
    let mut i = 3;
    while i < args.len() {
        let value = args.get(i + 1).ok_or("an option needs a value")?;
        match args[i].as_str() {
            "--start" => o.start = value.parse()?,
            "--track" => o.track_all = value == "t",
            "--contacts" => o.contacts_all = value == "t",
            "--seed" => o.seed = Some(value.parse()?),
            "--checkpoint-every" => o.checkpoint_every = value.parse()?,
            "--snapshots" => {
                o.snapshots = value.split(',').map(str::parse).collect::<Result<_, _>>()?
            }
            "--contact-every" => o.contact_every = value.parse()?,
            "--names" => {
                let v: Vec<String> = value.split(',').map(String::from).collect();
                o.names = v.try_into().map_err(|_| "--names takes four type names")?;
            }
            other => return Err(format!("unknown option {other}").into()),
        }
        i += 2;
    }
    Ok(o)
}

/// Type indices (medium = 0) of the named types.
struct Types {
    nst: u8,
    st: u8,
    dc: u8,
    agdc: u8,
    names: Vec<String>,
}

impl Types {
    fn of(sim: &Simulation, names: &[String; 4]) -> Result<Self, Error> {
        let t = sim.types();
        let id = |n: &str| -> Result<u8, Error> {
            Ok(t.id(n).ok_or(format!("no `{n}` cell type"))?.code())
        };
        Ok(Self {
            nst: id(&names[0])?,
            st: id(&names[1])?,
            dc: id(&names[2])?,
            agdc: id(&names[3])?,
            names: std::iter::once("medium".to_string())
                .chain(t.names().iter().cloned())
                .collect(),
        })
    }
}

/// The lattice as the runner sees it: dimensions, ids and type codes.
struct View<'a> {
    dims: [usize; 3],
    sites: &'a [CellId],
    types: Vec<u8>,
}

impl<'a> View<'a> {
    fn new(sim: &'a Simulation) -> Self {
        let l = sim.lattice();
        Self {
            dims: [l.width() as usize, l.height() as usize, l.depth() as usize],
            sites: l.sites(),
            types: sim.cell_type_codes(),
        }
    }

    fn ty(&self, id: CellId) -> u8 {
        self.types[id.index()]
    }

    /// The three face neighbours of `s` in +x, +y, +z, wrapped.
    fn forward(&self, s: usize) -> [usize; 3] {
        let [w, h, d] = self.dims;
        let (x, y, z) = (s % w, (s / w) % h, s / (w * h));
        let at = |x: usize, y: usize, z: usize| (z * h + y) * w + x;
        [
            at((x + 1) % w, y, z),
            at(x, (y + 1) % h, z),
            at(x, y, (z + 1) % d),
        ]
    }

    /// All 13 forward neighbours of `s` (half of the 26-neighbourhood), wrapped.
    fn forward26(&self, s: usize) -> [usize; 13] {
        let [w, h, d] = self.dims;
        let (x, y, z) = (s % w, (s / w) % h, s / (w * h));
        let mut out = [0; 13];
        let mut k = 0;
        for dz in -1i64..=1 {
            for dy in -1i64..=1 {
                for dx in -1i64..=1 {
                    if (dz, dy, dx) <= (0, 0, 0) {
                        continue;
                    }
                    let wrap =
                        |v: usize, dv: i64, n: usize| (v as i64 + dv).rem_euclid(n as i64) as usize;
                    out[k] = (wrap(z, dz, d) * h + wrap(y, dy, h)) * w + wrap(x, dx, w);
                    k += 1;
                }
            }
        }
        out
    }

    /// Centres of the cells for which `want` holds (minimum image from each cell's first
    /// site, wrapped into the lattice).
    fn centres(&self, want: impl Fn(u8) -> bool) -> BTreeMap<u32, [f64; 3]> {
        let [w, h, d] = self.dims;
        let n = [w as f64, h as f64, d as f64];
        let mut acc: BTreeMap<u32, ([f64; 3], [f64; 3], f64)> = BTreeMap::new();
        for (s, &id) in self.sites.iter().enumerate() {
            if id.is_medium() || !want(self.ty(id)) {
                continue;
            }
            let p = [(s % w) as f64, ((s / w) % h) as f64, (s / (w * h)) as f64];
            let e = acc.entry(id.get()).or_insert((p, [0.0; 3], 0.0));
            for a in 0..3 {
                e.1[a] += min_image(p[a] - e.0[a], n[a]);
            }
            e.2 += 1.0;
        }
        acc.into_iter()
            .map(|(id, (o, s, c))| {
                (
                    id,
                    std::array::from_fn(|a| (o[a] + s[a] / c).rem_euclid(n[a])),
                )
            })
            .collect()
    }
}

fn min_image(mut d: f64, n: f64) -> f64 {
    if 2.0 * d > n {
        d -= n;
    } else if 2.0 * d <= -n {
        d += n;
    }
    d
}

/// What the runner carries across a checkpoint.
#[derive(Default, serde::Serialize, serde::Deserialize)]
struct RunnerState {
    mcs: u64,
    /// Unwrapped and wrapped position of every tracked cell at the last record.
    positions: BTreeMap<u32, ([f64; 3], [f64; 3])>,
    /// Open contact episodes: (T cell, DC) → start.
    open: Vec<(u32, u32, u64)>,
}

fn appender(path: &Path, header: &str) -> Result<BufWriter<File>, Error> {
    // A file a killed run created before its first flush is empty: it needs the header.
    let new = fs::metadata(path).map_or(true, |m| m.len() == 0);
    let mut f = BufWriter::new(OpenOptions::new().create(true).append(true).open(path)?);
    if new {
        writeln!(f, "{header}")?;
    }
    Ok(f)
}

/// Keeps the header and the rows for which `keep` holds (used when resuming). A row
/// cut short by a killed run (fewer fields than the header) is dropped.
fn truncate(path: &Path, keep: impl Fn(&[&str]) -> bool) -> Result<(), Error> {
    if !path.exists() {
        return Ok(());
    }
    let mut lines = BufReader::new(File::open(path)?).lines();
    let mut out = String::new();
    let mut fields = 0;
    if let Some(h) = lines.next() {
        let h = h?;
        fields = h.split(',').count();
        out.push_str(&h);
        out.push('\n');
    }
    for line in lines {
        let line = line?;
        let row: Vec<&str> = line.split(',').collect();
        if row.len() == fields && keep(&row) {
            out.push_str(&line);
            out.push('\n');
        }
    }
    fs::write(path, out)?;
    Ok(())
}

fn main() -> Result<(), Error> {
    let o = parse()?;
    if o.start == 0 || o.until < o.start {
        return Err("--start must be at least 1 and at most UNTIL_MCS".into());
    }
    fs::create_dir_all(&o.out)?;
    let checkpoint = o.out.join("checkpoint.bin");
    let state_path = o.out.join("runner.json");
    let (mut sim, mut state) = if checkpoint.exists() && state_path.exists() {
        let sim = Simulation::resume(&fs::read(&checkpoint)?)?;
        let state: RunnerState = serde_json::from_str(&fs::read_to_string(&state_path)?)?;
        let t = state.mcs as i64;
        truncate(&o.out.join("tracks.csv"), |r| {
            r[0].parse::<i64>().unwrap_or(0) <= t
        })?;
        truncate(&o.out.join("contacts.csv"), |r| {
            let end: i64 = r[5].parse().unwrap_or(-1);
            end != -1 && end <= t
        })?;
        for f in ["dcs.csv", "biology.csv"] {
            truncate(&o.out.join(f), |r| {
                r[0].parse::<f64>().unwrap_or(0.0) <= t as f64
            })?;
        }
        eprintln!("resumed at {} MCS", state.mcs);
        (sim, state)
    } else {
        let mut project = Project::from_yaml(&fs::read_to_string(&o.project)?)?;
        if let Some(seed) = o.seed {
            project.simulation.seed = seed;
        }
        fs::write(o.out.join("project.yaml"), project.to_yaml())?;
        let t0 = Instant::now();
        let sim = Simulation::new(project.simulation)?;
        eprintln!("initial condition in {:.1} s", t0.elapsed().as_secs_f64());
        (sim, RunnerState::default())
    };
    if o.contact_every == 0 || o.contact_every % 10 != 0 {
        return Err("--contact-every must be a positive multiple of 10".into());
    }
    let types = Types::of(&sim, &o.names)?;
    let tracked = |t: u8| t == types.st || (o.track_all && t == types.nst);
    let t_side = |t: u8| t == types.st || (o.contacts_all && t == types.nst);
    let dc_side = |t: u8| t == types.agdc || (o.contacts_all && t == types.dc);

    let mut tracks = appender(&o.out.join("tracks.csv"), "t,id,type,x,y,z")?;
    let mut contacts = appender(
        &o.out.join("contacts.csv"),
        "tcell,ttype,dc,dctype,start,end",
    )?;
    let mut dcs = appender(&o.out.join("dcs.csv"), "t,id,type,volume,surface,surface26")?;
    let mut biology: Option<BufWriter<File>> = None;
    let mut open: BTreeMap<(u32, u32), u64> =
        state.open.iter().map(|&(a, b, s)| ((a, b), s)).collect();
    let clock = Instant::now();
    let first = sim.completed_mcs();
    let mut t = first;
    let next = |t: u64| -> u64 {
        if t < o.start {
            o.start
        } else {
            (t / 10 + 1) * 10
        }
    };
    loop {
        let target = next(t).min(o.until);
        if target <= t {
            break;
        }
        sim.run_until_mcs(target);
        t = target;
        if t < o.start {
            continue;
        }
        let view = View::new(&sim);
        let rel = t - o.start;
        // Tracks every 10 MCS.
        for (id, c) in view.centres(tracked) {
            let e = state.positions.entry(id).or_insert((c, c));
            for (a, &x) in c.iter().enumerate() {
                e.0[a] += min_image(x - e.1[a], view.dims[a] as f64);
            }
            e.1 = c;
            let u = e.0;
            writeln!(
                tracks,
                "{t},{id},{},{:.4},{:.4},{:.4}",
                types.names[view.ty(CellId::new(id)) as usize],
                u[0],
                u[1],
                u[2]
            )?;
        }
        // Contacts every `contact_every` MCS.
        if rel % o.contact_every == 0 {
            let mut now: BTreeSet<(u32, u32)> = BTreeSet::new();
            for (s, &a) in view.sites.iter().enumerate() {
                if a.is_medium() {
                    continue;
                }
                let ta = view.ty(a);
                let (ta_t, ta_dc) = (t_side(ta), dc_side(ta));
                if !ta_t && !ta_dc {
                    continue;
                }
                for n in view.forward(s) {
                    let b = view.sites[n];
                    if b == a || b.is_medium() {
                        continue;
                    }
                    let tb = view.ty(b);
                    if ta_t && dc_side(tb) {
                        now.insert((a.get(), b.get()));
                    } else if ta_dc && t_side(tb) {
                        now.insert((b.get(), a.get()));
                    }
                }
            }
            let ended: Vec<(u32, u32)> =
                open.keys().filter(|k| !now.contains(k)).copied().collect();
            for k in ended {
                let start = open.remove(&k).expect("open");
                writeln!(
                    contacts,
                    "{},{},{},{},{start},{t}",
                    k.0,
                    types.names[view.ty(CellId::new(k.0)) as usize],
                    k.1,
                    types.names[view.ty(CellId::new(k.1)) as usize]
                )?;
            }
            for k in now {
                open.entry(k).or_insert(t);
            }
        }
        // DC shapes and the engine's observables every 600 MCS.
        if rel % 600 == 0 {
            let mut stats: BTreeMap<u32, (u64, u64, u64)> = BTreeMap::new();
            let is_dc = |t: u8| t == types.dc || t == types.agdc;
            for (s, &a) in view.sites.iter().enumerate() {
                let ta = view.ty(a);
                if is_dc(ta) {
                    stats.entry(a.get()).or_default().0 += 1;
                }
                for n in view.forward(s) {
                    let b = view.sites[n];
                    if b == a {
                        continue;
                    }
                    if is_dc(ta) {
                        stats.entry(a.get()).or_default().1 += 1;
                    }
                    if is_dc(view.ty(b)) {
                        stats.entry(b.get()).or_default().1 += 1;
                    }
                }
                for n in view.forward26(s) {
                    let b = view.sites[n];
                    if b == a {
                        continue;
                    }
                    if is_dc(ta) {
                        stats.entry(a.get()).or_default().2 += 1;
                    }
                    if is_dc(view.ty(b)) {
                        stats.entry(b.get()).or_default().2 += 1;
                    }
                }
            }
            for (id, (v, surface, surface26)) in stats {
                writeln!(
                    dcs,
                    "{t},{id},{},{v},{surface},{surface26}",
                    types.names[view.ty(CellId::new(id)) as usize]
                )?;
            }
            if let Some(m) = sim.biology() {
                let path = o.out.join("biology.csv");
                let f = match &mut biology {
                    Some(f) => f,
                    None => biology.insert(appender(&path, &m.csv_header())?),
                };
                writeln!(f, "{}", m.csv_row())?;
            }
        }
        if o.snapshots.contains(&t) {
            fs::write(
                o.out.join(format!("t{t:06}.tsnap")),
                sim.snapshot().to_binary(),
            )?;
        }
        let done = t >= o.until;
        if rel % o.checkpoint_every == 0 || done {
            tracks.flush()?;
            contacts.flush()?;
            dcs.flush()?;
            if let Some(f) = &mut biology {
                f.flush()?;
            }
            state.mcs = t;
            state.open = open.iter().map(|(&(a, b), &s)| (a, b, s)).collect();
            let tmp = o.out.join("checkpoint.tmp");
            fs::write(&tmp, sim.checkpoint()?)?;
            fs::write(o.out.join("runner.tmp"), serde_json::to_string(&state)?)?;
            fs::rename(&tmp, &checkpoint)?;
            fs::rename(o.out.join("runner.tmp"), &state_path)?;
            let rate = (t - first) as f64 / clock.elapsed().as_secs_f64();
            eprintln!(
                "t = {t} MCS ({:.1} h after 00:00), {rate:.1} MCS/s, ETA {:.0} min",
                rel as f64 / 3600.0,
                (o.until - t) as f64 / rate / 60.0
            );
        }
        if done {
            break;
        }
    }
    // Episodes still open at the end of the run.
    let view = View::new(&sim);
    for (&(a, b), &start) in &open {
        writeln!(
            contacts,
            "{a},{},{b},{},{start},-1",
            types.names[view.ty(CellId::new(a)) as usize],
            types.names[view.ty(CellId::new(b)) as usize]
        )?;
    }
    contacts.flush()?;
    tracks.flush()?;
    fs::write(
        o.out.join("done.json"),
        serde_json::json!({
            "start_mcs": o.start,
            "until_mcs": o.until,
            "state_hash": format!("{:016x}", sim.state_hash()),
            "attempts_per_second": sim.attempts() as f64 / clock.elapsed().as_secs_f64(),
        })
        .to_string(),
    )?;
    Ok(())
}
