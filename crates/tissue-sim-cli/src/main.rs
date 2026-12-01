//! `tissue-sim`: native command-line interface of TissueSim.

mod commands;
mod export;
mod figures;

use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Args, Parser, Subcommand, ValueEnum};
use tissue_sim_core::config::PRESET_NAMES;
use tissue_sim_core::{BoundaryCondition, ExperimentConfig, Neighborhood, SimulationError};

use commands::CliError;

#[derive(Parser, Debug)]
#[command(
    name = "tissue-sim",
    version,
    about = "Cellular Potts Model simulations of biological tissues",
    long_about = "TissueSim: stochastic Cellular Potts (extended large-Q Potts) simulations.\n\
                  Reference experiment: Graner & Glazier, Phys. Rev. Lett. 69, 2013 (1992)."
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand, Debug)]
enum Command {
    /// Run an experiment described by a JSON configuration file.
    Run {
        /// Experiment configuration (see `tissue-sim preset`).
        #[arg(long)]
        config: PathBuf,
        #[command(flatten)]
        output: OutputArgs,
        #[command(flatten)]
        overrides: Overrides,
    },
    /// Run a built-in experiment preset (default: the Graner–Glazier 1992 reproduction).
    Reproduce {
        /// Preset name.
        #[arg(long, default_value = "graner-glazier-1992")]
        experiment: String,
        #[command(flatten)]
        output: OutputArgs,
        #[command(flatten)]
        overrides: Overrides,
    },
    /// Run an experiment for several seeds in parallel and summarise run-to-run variability.
    Sweep {
        /// Preset name (ignored if --config is given).
        #[arg(long, default_value = "graner-glazier-1992")]
        experiment: String,
        /// Experiment configuration file instead of a preset.
        #[arg(long)]
        config: Option<PathBuf>,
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
        /// Run directory written by `run` or `reproduce`.
        #[arg(long)]
        run: PathBuf,
    },
    /// Rebuild the summary of a finished sweep from its per-seed outputs.
    Summarize {
        /// Sweep directory written by `sweep`.
        #[arg(long)]
        sweep: PathBuf,
    },
    /// Print a preset configuration as JSON, or list presets.
    Preset {
        /// Preset to print; omit to list available presets.
        name: Option<String>,
    },
}

#[derive(Args, Debug)]
struct OutputArgs {
    /// Output directory (default: results/<experiment>-seed<seed>).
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

/// Command-line overrides applied on top of a configuration.
#[derive(Args, Debug, Default)]
struct Overrides {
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
    /// Sorting-run length (MCS).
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
    fn apply(&self, c: &mut ExperimentConfig) {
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
            };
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

fn load_config(path: &PathBuf) -> Result<ExperimentConfig, CliError> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| CliError::Io(format!("{}: {e}", path.display())))?;
    Ok(ExperimentConfig::from_json(&text)?)
}

fn execute(
    mut config: ExperimentConfig,
    overrides: &Overrides,
    out: &OutputArgs,
) -> Result<(), CliError> {
    overrides.apply(&mut config);
    config.validate()?;
    let dir = out
        .output
        .clone()
        .unwrap_or_else(|| commands::default_output(&config));
    commands::prepare_output(&dir, out.force)?;
    let class = commands::classify(&config);
    if !out.quiet {
        eprintln!(
            "{} (seed {}) — mode: {}{}",
            config.name,
            config.simulation.seed,
            class.mode,
            if class.protocol_deviations.is_empty() {
                String::new()
            } else {
                format!(" (changed: {})", class.protocol_deviations.join(", "))
            }
        );
    }
    commands::run_experiment(&config, &dir, out.quiet)?;
    Ok(())
}

fn main_inner() -> Result<(), CliError> {
    let cli = Cli::parse();
    match cli.command {
        Command::Run {
            config,
            output,
            overrides,
        } => execute(load_config(&config)?, &overrides, &output),
        Command::Reproduce {
            experiment,
            output,
            overrides,
        } => execute(ExperimentConfig::preset(&experiment)?, &overrides, &output),
        Command::Sweep {
            experiment,
            config,
            seeds,
            jobs,
            output,
            overrides,
        } => {
            let mut base = match config {
                Some(path) => load_config(&path)?,
                None => ExperimentConfig::preset(&experiment)?,
            };
            overrides.apply(&mut base);
            let dir = output
                .output
                .clone()
                .unwrap_or_else(|| PathBuf::from("results").join(format!("{}-sweep", base.name)));
            let jobs = jobs.unwrap_or_else(|| {
                std::thread::available_parallelism()
                    .map(|n| n.get())
                    .unwrap_or(1)
            });
            commands::sweep(&base, &seeds, &dir, jobs, output.force)
        }
        Command::Figures { run } => commands::regenerate_figures(&run),
        Command::Summarize { sweep } => commands::summarize(&sweep),
        Command::Preset { name } => match name {
            Some(n) => {
                println!("{}", ExperimentConfig::preset(&n)?.to_json());
                Ok(())
            }
            None => {
                for n in PRESET_NAMES {
                    let p = ExperimentConfig::preset(n)?;
                    println!("{n}\n    {}", p.description);
                }
                Ok(())
            }
        },
    }
}

fn main() -> ExitCode {
    match main_inner() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            if matches!(e, CliError::Simulation(SimulationError::UnknownPreset(_))) {
                eprintln!("hint: run `tissue-sim preset` to list presets");
            }
            ExitCode::FAILURE
        }
    }
}
