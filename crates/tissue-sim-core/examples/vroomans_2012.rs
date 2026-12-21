//! The chemotaxis case study of Vroomans, Marée, de Boer & Beltman (2012, *PLoS Comput.
//! Biol.* 8, e1002763): runs a project of `projects/vroomans-2012/` and records what the
//! paper measures, for `docs/case-studies/vroomans-2012/analyze.py`.
//!
//! ```text
//! cargo run --release -p tissue-sim-core --example vroomans_2012 -- \
//!     PROJECT.yaml OUT_DIR UNTIL_MCS [--start 100] [--seed N] [--chemotaxis MU] \
//!     [--recovery MCS] [--no-desensitization] [--t-cells N] [--secretion-scale K] \
//!     [--tracks] [--contacts face|all] \
//!     [--images 100,3700] [--slice Z] [--checkpoint-every 3600]
//! ```
//!
//! The overrides change the project before the run: `--chemotaxis` sets λ of every
//! chemotaxis row (μc), `--recovery` the recovery time, `--no-desensitization` removes
//! the `desensitization` block and the `sensitive_only` flags, and `--t-cells` the
//! number of T cells, `--secretion-scale` multiplies every secretion rate. The project
//! as run is written to OUT_DIR/project.yaml.
//!
//! From `--start` (100 MCS, the paper's time 00:00) on, in OUT_DIR:
//!
//! * `contacts.csv` (`tcell,dc,dctype,start,end`): T cell–DC contact episodes, sampled
//!   every MCS; a contact is at least one face (non-diagonal) neighbour pair. `start` is
//!   the first MCS in contact, `end` the first MCS out of contact (−1: still in contact
//!   at the end of the run, or the T cell left in contact);
//! * `events.csv` (`t,id,event,x,y,z`): T cells seen for the first time (`enter`, with
//!   their centre; cells present at the start are listed with `t` = start) and T cells
//!   gone (`exit`), every 10 MCS;
//! * `tracks.csv` (`t,id,x,y,z,sensitive`, with `--tracks`): the centre of every T cell
//!   every 10 MCS, unwrapped across periodic edges, and whether it is sensitive;
//! * `dcs.csv` (`t,id,type,x,y,z,area`): DC centres every 60 MCS;
//! * `biology.csv`: the engine's observables every 60 MCS;
//! * `tNNNNNN.ppm`: pictures at the `--images` times, coloured as the paper's Fig. 1A
//!   (3D: the section at z = `--slice`, default the middle);
//! * `checkpoint.bin` and `runner.json` every `--checkpoint-every` MCS; run again with the
//!   same arguments to resume.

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
    seed: Option<u64>,
    chemotaxis: Option<f64>,
    recovery: Option<u32>,
    no_desensitization: bool,
    t_cells: Option<u32>,
    secretion_scale: Option<f64>,
    tracks: bool,
    images: Vec<u64>,
    slice: Option<usize>,
    checkpoint_every: u64,
    /// Contacts over every neighbour of the 3×3(×3) box, diagonals included.
    all_contacts: bool,
}

fn parse() -> Result<Options, Error> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 3 {
        return Err("usage: vroomans_2012 PROJECT.yaml OUT_DIR UNTIL_MCS [options]".into());
    }
    let mut o = Options {
        project: args[0].clone(),
        out: PathBuf::from(&args[1]),
        until: args[2].parse()?,
        start: 100,
        seed: None,
        chemotaxis: None,
        recovery: None,
        no_desensitization: false,
        t_cells: None,
        secretion_scale: None,
        tracks: false,
        images: Vec::new(),
        slice: None,
        checkpoint_every: 3600,
        all_contacts: false,
    };
    let mut i = 3;
    while i < args.len() {
        let flag = args[i].as_str();
        match flag {
            "--contacts" => {
                o.all_contacts = match args.get(i + 1).map(String::as_str) {
                    Some("all") => true,
                    Some("face") => false,
                    _ => return Err("--contacts takes face or all".into()),
                };
                i += 2;
                continue;
            }
            "--tracks" => {
                o.tracks = true;
                i += 1;
                continue;
            }
            "--no-desensitization" => {
                o.no_desensitization = true;
                i += 1;
                continue;
            }
            _ => {}
        }
        let value = args.get(i + 1).ok_or("an option needs a value")?;
        match flag {
            "--start" => o.start = value.parse()?,
            "--seed" => o.seed = Some(value.parse()?),
            "--chemotaxis" => o.chemotaxis = Some(value.parse()?),
            "--recovery" => o.recovery = Some(value.parse()?),
            "--t-cells" => o.t_cells = Some(value.parse()?),
            "--secretion-scale" => o.secretion_scale = Some(value.parse()?),
            "--images" => o.images = value.split(',').map(str::parse).collect::<Result<_, _>>()?,
            "--slice" => o.slice = Some(value.parse()?),
            "--checkpoint-every" => o.checkpoint_every = value.parse()?,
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

/// The lattice as the runner sees it.
struct View<'a> {
    dims: [usize; 3],
    periodic: [bool; 3],
    sites: &'a [CellId],
    types: Vec<u8>,
}

impl<'a> View<'a> {
    fn new(sim: &'a Simulation) -> Self {
        let l = sim.lattice();
        let b = sim.config().boundary_condition;
        Self {
            dims: [l.width() as usize, l.height() as usize, l.depth() as usize],
            periodic: [0, 1, 2].map(|a| b.axis(a) == tissue_sim_core::BoundaryCondition::Periodic),
            sites: l.sites(),
            types: sim.cell_type_codes(),
        }
    }

    fn ty(&self, id: CellId) -> u8 {
        self.types[id.index()]
    }

    /// The face neighbours of `s` in +x, +y, +z (fewer at non-periodic edges, and no z in
    /// 2D).
    fn forward(&self, s: usize, out: &mut Vec<usize>) {
        out.clear();
        let [w, h, d] = self.dims;
        let (x, y, z) = (s % w, (s / w) % h, s / (w * h));
        let at = |x: usize, y: usize, z: usize| (z * h + y) * w + x;
        for a in 0..if d > 1 { 3 } else { 2 } {
            let mut p = [x, y, z];
            p[a] += 1;
            if p[a] == self.dims[a] {
                if !self.periodic[a] {
                    continue;
                }
                p[a] = 0;
            }
            out.push(at(p[0], p[1], p[2]));
        }
    }

    /// The neighbours of `s` in the forward half of its 3×3(×3) box (each pair of the
    /// box neighbourhood once), wrapped along periodic axes.
    fn forward_all(&self, s: usize, out: &mut Vec<usize>) {
        out.clear();
        let [w, h, d] = self.dims;
        let p0 = [(s % w) as i64, ((s / w) % h) as i64, (s / (w * h)) as i64];
        let zr: &[i64] = if d > 1 { &[-1, 0, 1] } else { &[0] };
        for &dz in zr {
            for dy in -1i64..=1 {
                for dx in -1i64..=1 {
                    // forward half: lexicographically positive offsets (dz, dy, dx)
                    if (dz, dy, dx) <= (0, 0, 0) {
                        continue;
                    }
                    let mut q = [p0[0] + dx, p0[1] + dy, p0[2] + dz];
                    let mut ok = true;
                    for (a, qa) in q.iter_mut().enumerate() {
                        let n = self.dims[a] as i64;
                        if *qa < 0 || *qa >= n {
                            if self.periodic[a] {
                                *qa = qa.rem_euclid(n);
                            } else {
                                ok = false;
                            }
                        }
                    }
                    if ok {
                        out.push(((q[2] as usize * h) + q[1] as usize) * w + q[0] as usize);
                    }
                }
            }
        }
    }

    /// Centres and areas of the cells for which `want` holds.
    fn centres(&self, want: impl Fn(u8) -> bool) -> BTreeMap<u32, ([f64; 3], u32)> {
        let [w, h, d] = self.dims;
        let n = [w as f64, h as f64, d as f64];
        let mut acc: BTreeMap<u32, ([f64; 3], [f64; 3], u32)> = BTreeMap::new();
        for (s, &id) in self.sites.iter().enumerate() {
            if id.is_medium() || !want(self.ty(id)) {
                continue;
            }
            let p = [(s % w) as f64, ((s / w) % h) as f64, (s / (w * h)) as f64];
            let e = acc.entry(id.get()).or_insert((p, [0.0; 3], 0));
            for a in 0..3 {
                let dlt = p[a] - e.0[a];
                e.1[a] += if self.periodic[a] {
                    min_image(dlt, n[a])
                } else {
                    dlt
                };
            }
            e.2 += 1;
        }
        acc.into_iter()
            .map(|(id, (o, s, c))| {
                let p = std::array::from_fn(|a| {
                    let v = o[a] + s[a] / c as f64;
                    if self.periodic[a] {
                        v.rem_euclid(n[a])
                    } else {
                        v
                    }
                });
                (id, (p, c))
            })
            .collect()
    }
}

#[derive(Default, serde::Serialize, serde::Deserialize)]
struct RunnerState {
    mcs: u64,
    /// Unwrapped and wrapped position of every T cell at the last record.
    positions: BTreeMap<u32, ([f64; 3], [f64; 3])>,
    open: Vec<(u32, u32, u64)>,
}

fn appender(path: &Path, header: &str) -> Result<BufWriter<File>, Error> {
    let new = fs::metadata(path).map_or(true, |m| m.len() == 0);
    let mut f = BufWriter::new(OpenOptions::new().create(true).append(true).open(path)?);
    if new {
        writeln!(f, "{header}")?;
    }
    Ok(f)
}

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

/// A picture of the lattice (3D: one z section) coloured as Fig. 1A of the paper, two
/// pixels per site, cell borders black.
fn picture(view: &View<'_>, sensitive: Option<&[bool]>, names: &[String], z: usize) -> Vec<u8> {
    let [w, h, _] = view.dims;
    let k = 2;
    let colour = |id: CellId| -> [u8; 3] {
        let name = names[view.ty(id) as usize].as_str();
        match name {
            "medium" => [255, 255, 255],
            "t_cell" => {
                if sensitive.is_some_and(|s| !s[id.index()]) {
                    [240, 230, 20]
                } else {
                    [50, 60, 160]
                }
            }
            "rn" => [90, 190, 60],
            "capsule" => [90, 200, 220],
            _ => [230, 30, 40],
        }
    };
    let mut out = format!("P6 {} {} 255\n", w * k, h * k).into_bytes();
    let at = |x: usize, y: usize| view.sites[(z * h + y) * w + x];
    for py in 0..h * k {
        for px in 0..w * k {
            let (x, y) = (px / k, py / k);
            let id = at(x, y);
            let edge = (px % k == k - 1 && x + 1 < w && at(x + 1, y) != id)
                || (py % k == k - 1 && y + 1 < h && at(x, y + 1) != id);
            let c = if edge && !id.is_medium() {
                [0, 0, 0]
            } else {
                colour(id)
            };
            out.extend_from_slice(&c);
        }
    }
    out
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
        let first = |r: &[&str]| r[0].parse::<f64>().unwrap_or(0.0) <= t as f64;
        for f in ["tracks.csv", "events.csv", "dcs.csv", "biology.csv"] {
            truncate(&o.out.join(f), first)?;
        }
        truncate(&o.out.join("contacts.csv"), |r| {
            let end: i64 = r[4].parse().unwrap_or(-1);
            end != -1 && end <= t
        })?;
        eprintln!("resumed at {} MCS", state.mcs);
        (sim, state)
    } else {
        let mut project = Project::from_yaml(&fs::read_to_string(&o.project)?)?;
        let s = &mut project.simulation;
        if let Some(seed) = o.seed {
            s.seed = seed;
        }
        if let Some(mu) = o.chemotaxis {
            for row in &mut s.chemotaxis {
                row.lambda = mu;
            }
        }
        if o.no_desensitization {
            s.desensitization = None;
            for row in &mut s.chemotaxis {
                row.sensitive_only = false;
            }
        }
        if let Some(k) = o.secretion_scale {
            for f in &mut s.fields {
                let scaled: Vec<(String, f64)> = f
                    .secretion
                    .entries()
                    .iter()
                    .map(|(name, v)| (name.clone(), v * k))
                    .collect();
                for (name, v) in scaled {
                    f.secretion.set(&name, v);
                }
            }
        }
        if let (Some(r), Some(d)) = (o.recovery, &mut s.desensitization) {
            d.recovery_mcs = r;
        }
        if let (Some(n), Some(scatter)) = (o.t_cells, &mut s.initialization.scatter) {
            for g in &mut scatter.cells {
                if g.cell_type == "t_cell" {
                    g.count = n;
                }
            }
        }
        fs::write(o.out.join("project.yaml"), project.to_yaml())?;
        let t0 = Instant::now();
        let sim = Simulation::new(project.simulation)?;
        eprintln!("initial condition in {:.1} s", t0.elapsed().as_secs_f64());
        (sim, RunnerState::default())
    };
    let names: Vec<String> = std::iter::once("medium".to_string())
        .chain(sim.types().names().iter().cloned())
        .collect();
    let code = |n: &str| names.iter().position(|x| x == n).map(|p| p as u8);
    let t_code = code("t_cell").ok_or("no `t_cell` type")?;
    let dc_codes: Vec<u8> = names
        .iter()
        .enumerate()
        .filter(|(_, n)| n.starts_with("dc") || n.starts_with("agdc"))
        .map(|(k, _)| k as u8)
        .collect();
    let is_dc = |t: u8| dc_codes.contains(&t);

    let mut contacts = appender(&o.out.join("contacts.csv"), "tcell,dc,dctype,start,end")?;
    let mut events = appender(&o.out.join("events.csv"), "t,id,event,x,y,z")?;
    let mut tracks = if o.tracks {
        Some(appender(&o.out.join("tracks.csv"), "t,id,x,y,z,sensitive")?)
    } else {
        None
    };
    let mut dcs = appender(&o.out.join("dcs.csv"), "t,id,type,x,y,z,area")?;
    let mut biology: Option<BufWriter<File>> = None;
    let mut open: BTreeMap<(u32, u32), u64> =
        state.open.iter().map(|&(a, b, s)| ((a, b), s)).collect();
    let clock = Instant::now();
    let first = sim.completed_mcs();
    let mut t = first;
    let mut fwd = Vec::with_capacity(3);
    loop {
        let target = if t < o.start { o.start } else { t + 1 }.min(o.until);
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
        // Contacts every MCS.
        let mut now: BTreeSet<(u32, u32)> = BTreeSet::new();
        for (s, &a) in view.sites.iter().enumerate() {
            if a.is_medium() {
                continue;
            }
            let ta = view.ty(a);
            let (a_t, a_dc) = (ta == t_code, is_dc(ta));
            if !a_t && !a_dc {
                continue;
            }
            if o.all_contacts {
                view.forward_all(s, &mut fwd);
            } else {
                view.forward(s, &mut fwd);
            }
            for &n in &fwd {
                let b = view.sites[n];
                if b == a || b.is_medium() {
                    continue;
                }
                let tb = view.ty(b);
                if a_t && is_dc(tb) {
                    now.insert((a.get(), b.get()));
                } else if a_dc && tb == t_code {
                    now.insert((b.get(), a.get()));
                }
            }
        }
        let ended: Vec<(u32, u32)> = open.keys().filter(|k| !now.contains(k)).copied().collect();
        for k in ended {
            let start = open.remove(&k).expect("open");
            writeln!(
                contacts,
                "{},{},{},{start},{t}",
                k.0,
                k.1,
                names[view.ty(CellId::new(k.1)) as usize]
            )?;
        }
        for k in now {
            open.entry(k).or_insert(t);
        }
        // Positions, entries and exits every 10 MCS.
        if rel % 10 == 0 {
            let sensitive = sim.sensitivity();
            let centres = view.centres(|x| x == t_code);
            let gone: Vec<u32> = state
                .positions
                .keys()
                .filter(|id| !centres.contains_key(id))
                .copied()
                .collect();
            for id in gone {
                state.positions.remove(&id);
                writeln!(events, "{t},{id},exit,,,")?;
            }
            for (&id, &(c, _)) in &centres {
                let e = state.positions.entry(id).or_insert_with(|| {
                    let _ = writeln!(events, "{t},{id},enter,{:.2},{:.2},{:.2}", c[0], c[1], c[2]);
                    (c, c)
                });
                for (a, &x) in c.iter().enumerate() {
                    let d = x - e.1[a];
                    e.0[a] += if view.periodic[a] {
                        min_image(d, view.dims[a] as f64)
                    } else {
                        d
                    };
                }
                e.1 = c;
                if let Some(f) = &mut tracks {
                    let u = e.0;
                    let sens = sensitive.as_ref().is_none_or(|s| s[id as usize]);
                    writeln!(
                        f,
                        "{t},{id},{:.2},{:.2},{:.2},{}",
                        u[0], u[1], u[2], sens as u8
                    )?;
                }
            }
        }
        if rel % 60 == 0 {
            for (id, (c, area)) in view.centres(is_dc) {
                writeln!(
                    dcs,
                    "{t},{id},{},{:.2},{:.2},{:.2},{area}",
                    names[view.ty(CellId::new(id)) as usize],
                    c[0],
                    c[1],
                    c[2]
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
        if o.images.contains(&t) {
            let z = o.slice.unwrap_or(view.dims[2] / 2).min(view.dims[2] - 1);
            let sens = sim.sensitivity();
            fs::write(
                o.out.join(format!("t{t:06}.ppm")),
                picture(&view, sens.as_deref(), &names, z),
            )?;
        }
        let done = t >= o.until;
        if rel % o.checkpoint_every == 0 || done {
            contacts.flush()?;
            events.flush()?;
            dcs.flush()?;
            if let Some(f) = &mut tracks {
                f.flush()?;
            }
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
                "t = {t} MCS ({:.2} h after 00:00), {rate:.1} MCS/s, ETA {:.0} min",
                rel as f64 / 3600.0,
                (o.until - t) as f64 / rate / 60.0
            );
        }
        if done {
            break;
        }
    }
    let view = View::new(&sim);
    for (&(a, b), &start) in &open {
        writeln!(
            contacts,
            "{a},{b},{},{start},-1",
            names[view.ty(CellId::new(b)) as usize]
        )?;
    }
    contacts.flush()?;
    events.flush()?;
    fs::write(
        o.out.join("done.json"),
        serde_json::json!({
            "start_mcs": o.start,
            "until_mcs": o.until,
            "state_hash": format!("{:016x}", sim.state_hash()),
            "turnover": sim.turnover_counts(),
            "seconds": clock.elapsed().as_secs_f64(),
        })
        .to_string(),
    )?;
    Ok(())
}
