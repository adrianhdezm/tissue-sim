//! `tissue-sim`: native command-line interface of TissueSim.

mod commands;
mod export;
mod figures;
mod three_d;

use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::{Args, Parser, Subcommand, ValueEnum};
use tissue_sim_core::{BoundaryCondition, Neighborhood, Project};

use commands::CliError;

#[derive(Parser, Debug)]
#[command(
    name = "tissue-sim",
    version,
    about = "Cellular Potts Model simulations of biological tissues",
    long_about = "TissueSim: stochastic Cellular Potts (extended large-Q Potts) simulations.\n\
                  A simulation is described by a project file (YAML): the model, the run\n\
                  protocol and optional analysis. Start with `tissue-sim new my-project.yaml`\n\
                  or use one of the examples in `projects/`."
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand, Debug)]
enum Command {
    /// Write a new project file with default parameters.
    New {
        /// Path of the project file to create (e.g. my-project.yaml).
        path: PathBuf,
        /// Project name (default: the file name without extension).
        #[arg(long)]
        name: Option<String>,
        /// Overwrite an existing file.
        #[arg(long)]
        force: bool,
    },
    /// Check a project file and print a summary (or the complete project with --resolved).
    Validate {
        /// Project file (YAML or JSON).
        project: PathBuf,
        /// Print the project with every default filled in, as YAML.
        #[arg(long)]
        resolved: bool,
        #[command(flatten)]
        overrides: Overrides,
    },
    /// Run a project and write measurements, snapshots and figures.
    Run {
        /// Project file (YAML or JSON).
        project: PathBuf,
        #[command(flatten)]
        output: OutputArgs,
        #[command(flatten)]
        overrides: Overrides,
    },
    /// Run a project for several seeds in parallel and summarise run-to-run variability.
    Sweep {
        /// Project file (YAML or JSON).
        project: PathBuf,
        /// Comma-separated seeds.
        #[arg(long, value_delimiter = ',', required = true)]
        seeds: Vec<u64>,
        /// Number of runs executed concurrently (default: available cores).
        #[arg(long)]
        jobs: Option<usize>,
        #[command(flatten)]
        output: OutputArgs,
        #[command(flatten)]
        overrides: Overrides,
    },
    /// Regenerate fits and figures from the saved outputs of a run.
    Figures {
        /// Run directory written by `run`.
        run: PathBuf,
    },
    /// Rebuild the summary of a finished sweep from its per-seed outputs.
    Summarize {
        /// Sweep directory written by `sweep`.
        sweep: PathBuf,
        /// Use the `analysis` section (fits, summary times) of this project instead of
        /// the one saved with the runs.
        #[arg(long, value_name = "PROJECT")]
        analysis: Option<PathBuf>,
    },
    /// Convert snapshots to VTK ImageData (.vti, for ParaView) or CompuCell3D PIF.
    Export {
        /// A snapshot file (.json or .tsnap), or a run directory (every snapshot, written
        /// next to it).
        input: PathBuf,
        /// Output format.
        #[arg(long, value_enum, default_value = "vtk")]
        format: FormatArg,
        /// Output file (single snapshot only; default: the input with the format's
        /// extension).
        #[arg(long)]
        output: Option<PathBuf>,
    },
}

#[derive(Copy, Clone, Debug, ValueEnum)]
enum FormatArg {
    Vtk,
    Pif,
}

#[derive(Args, Debug)]
struct OutputArgs {
    /// Output directory (default: results/<project>-seed<seed> for `run`,
    /// results/<project>-sweep for `sweep`).
    #[arg(long)]
    output: Option<PathBuf>,
    /// Overwrite a non-empty output directory.
    #[arg(long)]
    force: bool,
    /// Suppress progress messages.
    #[arg(long)]
    quiet: bool,
}

#[derive(Copy, Clone, Debug, ValueEnum)]
enum NeighborhoodArg {
    Moore,
    VonNeumann,
}

#[derive(Copy, Clone, Debug, ValueEnum)]
enum BoundaryArg {
    Periodic,
    NonPeriodic,
}

/// Command-line overrides applied on top of a project.
#[derive(Args, Debug, Default)]
struct Overrides {
    /// Project name.
    #[arg(long = "name", value_name = "NAME")]
    project_name: Option<String>,
    /// Lattice width (sites).
    #[arg(long)]
    width: Option<u32>,
    /// Lattice height (sites).
    #[arg(long)]
    height: Option<u32>,
    /// Random seed.
    #[arg(long)]
    seed: Option<u64>,
    /// Temperature T (k_B = 1).
    #[arg(long)]
    temperature: Option<f64>,
    /// Area-constraint strength λ.
    #[arg(long)]
    lambda: Option<f64>,
    /// Target cell area A.
    #[arg(long)]
    target_area: Option<u32>,
    /// Number of cells in the initial aggregate.
    #[arg(long)]
    cells: Option<u32>,
    /// Fraction of dark cells.
    #[arg(long)]
    dark_fraction: Option<f64>,
    /// Homotypic equilibration length (MCS).
    #[arg(long)]
    equilibration_mcs: Option<u32>,
    /// Run length (MCS).
    #[arg(long)]
    mcs: Option<u64>,
    /// Zero-temperature annealing MCS before each measurement.
    #[arg(long)]
    annealing_mcs: Option<u32>,
    /// Logarithmic samples per decade of time.
    #[arg(long)]
    samples_per_decade: Option<u32>,
    /// Additional linear sampling interval (MCS, 0 = none).
    #[arg(long)]
    sample_interval: Option<u64>,
    /// Comma-separated snapshot times (MCS).
    #[arg(long, value_delimiter = ',')]
    snapshots: Option<Vec<u64>>,
    /// Interaction neighbourhood.
    #[arg(long, value_enum)]
    neighborhood: Option<NeighborhoodArg>,
    /// Boundary condition.
    #[arg(long, value_enum)]
    boundary: Option<BoundaryArg>,
}

impl Overrides {
    fn apply(&self, c: &mut Project) {
        if let Some(v) = &self.project_name {
            c.name = v.clone();
        }
        let s = &mut c.simulation;
        if let Some(v) = self.width {
            s.width = v;
        }
        if let Some(v) = self.height {
            s.height = v;
        }
        if let Some(v) = self.seed {
            s.seed = v;
        }
        if let Some(v) = self.temperature {
            s.temperature = v;
        }
        if let Some(v) = self.lambda {
            s.lambda_area = v;
        }
        if let Some(v) = self.target_area {
            s.target_cell_area = v;
        }
        if let Some(v) = self.cells {
            s.initialization.cell_count = v;
        }
        if let Some(v) = self.dark_fraction {
            s.initialization.dark_fraction = v;
        }
        if let Some(v) = self.equilibration_mcs {
            s.initialization.equilibration_mcs = v;
        }
        if let Some(v) = self.neighborhood {
            s.neighborhood = match v {
                NeighborhoodArg::Moore => Neighborhood::Moore,
                NeighborhoodArg::VonNeumann => Neighborhood::VonNeumann,
            };
        }
        if let Some(v) = self.boundary {
            s.boundary_condition = match v {
                BoundaryArg::Periodic => BoundaryCondition::Periodic,
                BoundaryArg::NonPeriodic => BoundaryCondition::NonPeriodic,
            }
            .into();
        }
        let p = &mut c.protocol;
        if let Some(v) = self.mcs {
            p.simulation_mcs = v;
            // Keep default snapshot times that still fit, plus the new end.
            if self.snapshots.is_none() {
                p.snapshot_mcs.retain(|&t| t <= v);
                if !p.snapshot_mcs.contains(&v) {
                    p.snapshot_mcs.push(v);
                }
            }
        }
        if let Some(v) = self.annealing_mcs {
            p.annealing_mcs = v;
        }
        if let Some(v) = self.samples_per_decade {
            p.samples_per_decade = v;
        }
        if let Some(v) = self.sample_interval {
            p.sample_interval_mcs = v;
        }
        if let Some(v) = &self.snapshots {
            p.snapshot_mcs = v.clone();
        }
    }
}

fn load_project(path: &Path) -> Result<Project, CliError> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| CliError::Io(format!("{}: {e}", path.display())))?;
    Project::from_yaml(&text).map_err(|e| CliError::Io(format!("{}: {e}", path.display())))
}

/// Loads a project and applies the command-line overrides.
fn resolve(path: &Path, overrides: &Overrides) -> Result<Project, CliError> {
    let mut project = load_project(path)?;
    overrides.apply(&mut project);
    // A PIF file is named relative to the project file.
    let init = &mut project.simulation.initialization;
    if let Some(pif) = &init.pif
        && Path::new(pif).is_relative()
        && let Some(parent) = path.parent()
    {
        init.pif = Some(parent.join(pif).to_string_lossy().into_owned());
    }
    project
        .validate()
        .map_err(|e| CliError::Io(format!("{} (after overrides): {e}", path.display())))?;
    Ok(project)
}

fn new_project(path: &Path, name: Option<String>, force: bool) -> Result<(), CliError> {
    if path.exists() && !force {
        return Err(CliError::Usage(format!(
            "{} already exists (use --force to overwrite)",
            path.display()
        )));
    }
    let name = name.unwrap_or_else(|| {
        path.file_stem()
            .and_then(|s| s.to_str())
            .filter(|s| !s.trim().is_empty())
            .unwrap_or("untitled")
            .to_owned()
    });
    let project = Project {
        name,
        ..Project::default()
    };
    project.validate()?;
    if let Some(parent) = path.parent().filter(|p| !p.as_os_str().is_empty()) {
        std::fs::create_dir_all(parent)
            .map_err(|e| CliError::Io(format!("{}: {e}", parent.display())))?;
    }
    std::fs::write(path, project.to_yaml())
        .map_err(|e| CliError::Io(format!("{}: {e}", path.display())))?;
    eprintln!("wrote {}", path.display());
    Ok(())
}

fn summary(p: &Project) -> String {
    let s = &p.simulation;
    let cells = match (&s.initialization.pif, &s.initialization.scatter) {
        (Some(pif), _) => format!("cells from {pif}"),
        (None, Some(scatter)) => {
            let n: u64 = scatter
                .counts
                .entries()
                .iter()
                .map(|(_, n)| *n as u64)
                .sum();
            let rods = scatter
                .rods
                .as_ref()
                .map_or(String::new(), |r| format!(" among {} rods", r.count));
            format!("{n} scattered cells{rods}")
        }
        (None, None) => format!("{} cells", s.initialization.cell_count),
    };
    format!(
        "{}: {cells} on a {} lattice, T = {}, seed {}, {} MCS",
        p.name,
        s.size_label(),
        s.temperature,
        s.seed,
        p.protocol.simulation_mcs
    )
}

fn main_inner() -> Result<(), CliError> {
    let cli = Cli::parse();
    match cli.command {
        Command::New { path, name, force } => new_project(&path, name, force),
        Command::Validate {
            project,
            resolved,
            overrides,
        } => {
            let p = resolve(&project, &overrides)?;
            if resolved {
                print!("{}", p.to_yaml());
            }
            eprintln!("ok — {}", summary(&p));
            Ok(())
        }
        Command::Run {
            project,
            output,
            overrides,
        } => {
            let p = resolve(&project, &overrides)?;
            let dir = output
                .output
                .clone()
                .unwrap_or_else(|| commands::default_output(&p));
            commands::prepare_output(&dir, output.force)?;
            if !output.quiet {
                eprintln!("{}", summary(&p));
            }
            commands::run_project(&p, &dir, output.quiet)?;
            Ok(())
        }
        Command::Sweep {
            project,
            seeds,
            jobs,
            output,
            overrides,
        } => {
            let p = resolve(&project, &overrides)?;
            let dir = output
                .output
                .clone()
                .unwrap_or_else(|| PathBuf::from("results").join(format!("{}-sweep", p.slug())));
            let jobs = jobs.unwrap_or_else(|| {
                std::thread::available_parallelism()
                    .map(|n| n.get())
                    .unwrap_or(1)
            });
            commands::sweep(&p, &seeds, &dir, jobs, output.force)
        }
        Command::Figures { run } => commands::regenerate_figures(&run),
        Command::Export {
            input,
            format,
            output,
        } => three_d::export(
            &input,
            match format {
                FormatArg::Vtk => three_d::Format::Vtk,
                FormatArg::Pif => three_d::Format::Pif,
            },
            output.as_deref(),
        ),
        Command::Summarize { sweep, analysis } => {
            let analysis = analysis.map(|p| load_project(&p)).transpose()?;
            commands::summarize(&sweep, analysis.as_ref().map(|p| &p.analysis))
        }
    }
}

fn main() -> ExitCode {
    match main_inner() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}
