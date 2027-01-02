//! The `lindhard` command: one TOML input in, `summary.json` and CSV profiles
//! out. Input schema and output layout: `docs/cli.md`.

use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use clap::{Parser, Subcommand};
use lindhard::geometry::Geometry;
use lindhard::input::electron::{ElectronInput, ResolvedElectron};
use lindhard::input::{Input, Resolved};
use lindhard_cli::publish;
use lindhard_cli::table_cache::TableCache;
use lindhard_cli::{dynamic, electron, export_srim, exposure, output, sim, stopping_table};

mod import_layout;
mod import_trim;

const LONG_VERSION: &str = concat!(
    env!("CARGO_PKG_VERSION"),
    " (",
    env!("LINDHARD_GIT_DESCRIBE"),
    ")"
);

/// Monte Carlo transport of ions and electrons in matter.
#[derive(Parser)]
#[command(name = "lindhard", version = LONG_VERSION, about)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Parse and validate an input file without running it.
    Check {
        /// Input TOML file.
        input: PathBuf,
    },
    /// Convert a TRIM.IN batch input to lindhard TOML.
    ImportTrim {
        /// TRIM.IN file.
        input: PathBuf,
        /// Output TOML file. Defaults to standard output.
        #[arg(long, short)]
        out: Option<PathBuf>,
    },
    /// Build a `[[target.solids]]` target from a layout region and a process
    /// stack, and write it with a base run description as one input file.
    /// The layout is read by klayout-tools (docs/cli.md, "Import: `lindhard
    /// import-layout`").
    ImportLayout(import_layout::ImportLayoutArgs),
    /// Run an input file and write summary.json and CSV profiles
    /// (electron_summary.json and electron_*.csv for an `[electron]` input).
    Run {
        /// Input TOML file.
        input: PathBuf,
        /// Output directory (created if missing; files in it are overwritten).
        #[arg(long, short)]
        out: PathBuf,
        /// Override `run.ions`, or `run.histories` of an electron run
        /// (echoed in the output).
        #[arg(long, visible_alias = "histories")]
        ions: Option<u64>,
        /// Override `run.seed` (echoed in the output).
        #[arg(long)]
        seed: Option<u64>,
        /// Override `run.threads`. Never changes the results.
        #[arg(long)]
        threads: Option<usize>,
        /// Electron runs only: read the cross-section tables from this
        /// directory when it holds them for exactly this physics, grid and
        /// build, and store the tables built otherwise. Never changes the
        /// results (docs/cli.md, "Cross-section table cache").
        #[arg(long, value_name = "DIR")]
        table_cache: Option<PathBuf>,
    },
    /// Dose of a multi-shot exposure from a Gaussian-sum PSF, on a grid, with
    /// optional iso-dose contours (exposure_*.csv, exposure_summary.json).
    Exposure(Box<exposure::ExposureArgs>),
    /// Electronic and nuclear stopping and the CSDA range of ions in targets
    /// over an energy grid (stopping_table.csv, stopping_table.json).
    StoppingTable(stopping_table::StoppingTableArgs),
    /// Write the SRIM-style text files (RANGE.TXT, LATERAL.txt, BACKSCAT.txt, TRANSMIT.txt)
    /// that a completed ion run holds, back from its output directory; a
    /// quantity the run does not hold is left out with a note (docs/cli.md,
    /// "SRIM-style export").
    ExportSrim {
        /// Output directory of a completed `lindhard run` of an ion input
        /// without `[dynamic]`.
        run_dir: PathBuf,
    },
}

fn read(path: &Path) -> Result<String> {
    std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))
}

fn load(path: &Path, text: &str) -> Result<Input> {
    Input::from_toml_str(text).with_context(|| format!("{}: invalid input", path.display()))
}

/// The input file's directory: relative data paths resolve against it.
fn base_dir(path: &Path) -> &Path {
    path.parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."))
}

fn load_electron(path: &Path, text: &str) -> Result<ElectronInput> {
    ElectronInput::from_toml_str(text).with_context(|| format!("{}: invalid input", path.display()))
}

fn resolve_electron(path: &Path, input: &ElectronInput) -> Result<ResolvedElectron> {
    let r = input
        .resolve_in(base_dir(path))
        .with_context(|| format!("{}: invalid input", path.display()))?;
    for w in &r.warnings {
        eprintln!("warning: {w}");
    }
    Ok(r)
}

/// One line for a voxel grid, then the voxel count of each material: a grid
/// may hold thousands of regions.
fn print_voxels(g: &lindhard::geometry::VoxelGrid, layers: &[lindhard::input::ResolvedLayer]) {
    let [nx, ny, nz] = g.dims();
    let [hx, hy, hz] = g.spacing_m().map(|h| h * 1e9);
    let boundary = |a| match g.boundary(a) {
        lindhard::geometry::Boundary::Vacuum => "vacuum",
        lindhard::geometry::Boundary::Periodic => "periodic",
    };
    println!(
        "  voxels: {nx} x {ny} x {nz} of {hx} x {hy} x {hz} nm, y {}, z {}",
        boundary(1),
        boundary(2)
    );
    let mut count: std::collections::BTreeMap<&str, usize> = Default::default();
    for l in layers {
        *count.entry(&l.source).or_default() += 1;
    }
    for (source, n) in count {
        println!("    {source}: {n} voxel(s)");
    }
}

fn check_electron(path: &Path, text: &str) -> Result<()> {
    let input = load_electron(path, text)?;
    let r = resolve_electron(path, &input)?;
    let b = &r.input.electron.beam;
    println!("{}: OK (electron run)", path.display());
    println!(
        "  beam: electrons at {} eV, tilt {} deg, azimuth {} deg; {} histories, seed {}",
        b.energy_ev, b.tilt_deg, b.azimuth_deg, r.input.run.histories, r.input.run.seed
    );
    match &r.target {
        lindhard::input::Target::Stack(stack) => {
            for (i, (g, &m)) in stack.layers().iter().zip(&r.layer_material).enumerate() {
                let extent = if g.back_m().is_finite() {
                    format!("{} nm", g.thickness_m() * 1e9)
                } else {
                    "semi-infinite".to_string()
                };
                println!("  layer {i}: {}, {extent}", r.materials[m].name);
            }
        }
        lindhard::input::Target::Voxels(g) => print_voxels(g, &r.layers),
        lindhard::input::Target::Mesh(g) => {
            for (i, &m) in r.layer_material.iter().enumerate() {
                let (lo, hi) = g.mesh(i).bounds();
                println!(
                    "  mesh {i}: {} ({}), depth {} to {} nm",
                    r.materials[m].name,
                    r.mesh_files[i].path,
                    lo[0] * 1e9,
                    hi[0] * 1e9
                );
            }
        }
        lindhard::input::Target::Csg(g) => {
            for (i, &m) in r.layer_material.iter().enumerate() {
                let (lo, hi) = g.solid(i).bounds();
                println!(
                    "  solid {i}: {}, x {} to {} nm, y {} to {} nm, z {} to {} nm",
                    r.materials[m].name,
                    lo[0] * 1e9,
                    hi[0] * 1e9,
                    lo[1] * 1e9,
                    hi[1] * 1e9,
                    lo[2] * 1e9,
                    hi[2] * 1e9
                );
            }
        }
    }
    for m in &r.materials {
        println!(
            "  {}: optical ELF {} ({})",
            m.name,
            m.optical_elf_file.path,
            m.optical_elf.provenance()
        );
    }
    let g = &r.table_energy_ev;
    println!(
        "  tables: {} energies, {} to {} eV",
        g.len(),
        g[0],
        g[g.len() - 1]
    );
    for m in r.models() {
        println!("  {}: {}", m.role, m.name);
    }
    Ok(())
}

fn run_electron(
    path: &Path,
    text: &str,
    out: &Path,
    histories: Option<u64>,
    seed: Option<u64>,
    threads: Option<usize>,
    table_cache: Option<&Path>,
) -> Result<()> {
    let mut input = load_electron(path, text)?;
    if let Some(n) = histories {
        input.run.histories = n;
    }
    if let Some(s) = seed {
        input.run.seed = s;
    }
    if threads.is_some() {
        input.run.threads = threads;
    }
    let r = resolve_electron(path, &input)?;
    let cache = table_cache.map(TableCache::open).transpose()?;
    let sim = electron::simulate_electron(&r, input.run.threads, cache.as_ref())?;
    if let Some(c) = &cache {
        let read = sim
            .tables
            .iter()
            .flat_map(|t| [&t.elastic_origin, &t.inelastic_origin])
            .filter(|o| o.source == lindhard_cli::table_cache::TableSource::Cache)
            .count();
        eprintln!(
            "tables: {read} read from the cache, {} built ({:.1} s), cache {}",
            2 * sim.tables.len() - read,
            sim.info.table_build_s,
            c.dir().display()
        );
    }
    std::fs::create_dir_all(out).with_context(|| format!("creating {}", out.display()))?;
    let summary = electron::summary_json(&r, &sim)?;
    publish::publish_electron(out, summary, &r, &sim)?;
    let y = &sim.report.yields;
    eprintln!(
        "{} electrons: eta {:.4}, delta {:.4}, energy balance residual {:.2e}; wrote {}",
        sim.report.histories,
        y.backscatter_eta,
        y.secondary_delta,
        sim.report.budget.relative_imbalance,
        out.display()
    );
    Ok(())
}

fn resolve(path: &Path, input: &Input) -> Result<Resolved> {
    // Relative [stopping] table paths are relative to the input file.
    let r = input
        .resolve_in(base_dir(path))
        .with_context(|| format!("{}: invalid input", path.display()))?;
    for w in &r.warnings {
        eprintln!("warning: {w}");
    }
    Ok(r)
}

fn check(path: &Path) -> Result<()> {
    let text = read(path)?;
    if ElectronInput::is_electron_toml(&text) {
        return check_electron(path, &text);
    }
    let input = load(path, &text)?;
    let r = resolve(path, &input)?;
    let b = &r.input.beam;
    println!("{}: OK", path.display());
    let energy = match &b.spectrum {
        Some(lines) => format!("a {}-line energy spectrum", lines.len()),
        None => format!("{} eV", b.energy_ev.unwrap_or(f64::NAN)),
    };
    println!(
        "  beam: {} at {}, tilt {} deg, azimuth {} deg; {} ions, seed {}",
        b.ion, energy, b.tilt_deg, b.azimuth_deg, r.input.run.ions, r.input.run.seed
    );
    match &r.target {
        lindhard::input::Target::Stack(stack) => {
            for (i, (g, l)) in stack.layers().iter().zip(&r.layers).enumerate() {
                let extent = if g.back_m().is_finite() {
                    format!("{} nm", g.thickness_m() * 1e9)
                } else {
                    "semi-infinite".to_string()
                };
                println!(
                    "  layer {i}: {} ({}), {extent}, {:.4e} atoms/cm^3",
                    l.source,
                    l.material
                        .components()
                        .iter()
                        .map(|c| format!(
                            "{} {:.4}",
                            lindhard::elements::element(c.z()).expect("valid").symbol,
                            c.atom_fraction()
                        ))
                        .collect::<Vec<_>>()
                        .join(", "),
                    g.material().atom_number_density() * 1e-6
                );
            }
        }
        lindhard::input::Target::Voxels(g) => print_voxels(g, &r.layers),
        lindhard::input::Target::Mesh(g) => {
            for (i, l) in r.layers.iter().enumerate() {
                let m = g.material(g.material_index(i));
                let (lo, hi) = g.mesh(i).bounds();
                println!(
                    "  mesh {i}: {} ({}), depth {} to {} nm, {:.4e} atoms/cm^3",
                    l.source,
                    r.mesh_files[i].path,
                    lo[0] * 1e9,
                    hi[0] * 1e9,
                    m.atom_number_density() * 1e-6
                );
            }
        }
        lindhard::input::Target::Csg(g) => {
            for (i, l) in r.layers.iter().enumerate() {
                let m = g.material(g.material_index(i));
                let (lo, hi) = g.solid(i).bounds();
                println!(
                    "  solid {i}: {} ({}), depth {} to {} nm, {:.4e} atoms/cm^3",
                    l.source,
                    l.material
                        .components()
                        .iter()
                        .map(|c| format!(
                            "{} {:.4}",
                            lindhard::elements::element(c.z()).expect("valid").symbol,
                            c.atom_fraction()
                        ))
                        .collect::<Vec<_>>()
                        .join(", "),
                    lo[0] * 1e9,
                    hi[0] * 1e9,
                    m.atom_number_density() * 1e-6
                );
            }
        }
    }
    if let Some(d) = &r.input.dynamic {
        println!(
            "  dynamic: {} ions/cm^2 in steps of {}{}",
            d.fluence_cm2,
            d.ions_per_step,
            d.max_change
                .map_or(String::new(), |c| format!(" (adaptive, max change {c})"))
        );
    }
    if let Some(d) = lindhard::ion::bca::DivergenceMetadata::new(&r.divergence) {
        println!(
            "  beam divergence: {} {} = {} deg, {}",
            d.model, d.width_kind, d.width_deg, d.incidence
        );
    }
    for (i, c) in r.input.crystal.iter().enumerate() {
        println!(
            "  crystal[{i}]: {} on layers {:?}, normal {:?}, reference {:?}, wafer rotation {} deg{}",
            c.preset.name(),
            c.layers,
            c.normal,
            c.reference,
            c.wafer_rotation_deg,
            c.thermal
                .as_ref()
                .map_or(", static lattice".to_string(), |t| format!(
                    ", thermal {} K",
                    t.temperature_k
                ))
        );
    }
    for m in r.models() {
        if m.name == "user-table" {
            // A user table is identified by its file: "path: provenance".
            println!("  {}: {} ({})", m.role, m.name, m.citation);
        } else {
            println!("  {}: {}", m.role, m.name);
        }
    }
    Ok(())
}

fn run(
    path: &Path,
    out: &Path,
    ions: Option<u64>,
    seed: Option<u64>,
    threads: Option<usize>,
    table_cache: Option<&Path>,
) -> Result<()> {
    let text = read(path)?;
    if ElectronInput::is_electron_toml(&text) {
        return run_electron(path, &text, out, ions, seed, threads, table_cache);
    }
    if table_cache.is_some() {
        bail!("--table-cache applies to electron runs only (an input with an [electron] table)");
    }
    let mut input = load(path, &text)?;
    if let Some(n) = ions {
        input.run.ions = n;
    }
    if let Some(s) = seed {
        input.run.seed = s;
    }
    if threads.is_some() {
        input.run.threads = threads;
    }
    let r = resolve(path, &input)?;

    if r.input.dynamic.is_some() {
        return run_dynamic(&r, input.run.threads, out);
    }

    let sim::Simulation {
        tally,
        table,
        report,
        crystals,
        info,
    } = sim::simulate(&r, input.run.threads)?;

    std::fs::create_dir_all(out).with_context(|| format!("creating {}", out.display()))?;
    let summary = output::summary_json(&r, &table, &tally, &report, &crystals, info)?;
    let export = output::damage_export_csv(&r, &tally);
    publish::publish_static_ion(out, summary, &tally, &report, export)?;
    let s = &tally.summary;
    eprintln!(
        "{} ions: {} stopped, {} backscattered, {} transmitted, {} lateral, {} sputtered atoms; wrote {}",
        s.histories,
        s.primaries_stopped,
        s.backscattered,
        s.transmitted,
        s.lateral,
        s.sputtered,
        out.display()
    );
    Ok(())
}

/// A run with a `[dynamic]` section: the fluence-step time series and
/// composition profiles instead of the static profiles.
fn run_dynamic(r: &Resolved, threads: Option<usize>, out: &Path) -> Result<()> {
    let d = dynamic::simulate_dynamic(r, threads)?;
    std::fs::create_dir_all(out).with_context(|| format!("creating {}", out.display()))?;
    let summary = output::dynamic_summary_json(r, &d)?;
    publish::publish_dynamic(out, summary, &d)?;
    let last = d.steps.last().expect("step 0");
    eprintln!(
        "{} ions in {} steps ({} attempts rejected): {} sputtered atoms, {} slabs left; wrote {}",
        last.ions_done,
        last.step,
        d.rejected_attempts,
        last.cumulative.sputtered_total(),
        last.slabs.len(),
        out.display()
    );
    Ok(())
}

fn main() -> Result<()> {
    match Cli::parse().command {
        Command::Check { input } => check(&input),
        Command::ImportTrim { input, out } => import_trim::run(&input, out.as_deref()),
        Command::ImportLayout(a) => import_layout::run(&a),
        Command::Exposure(a) => exposure::run(&a),
        Command::StoppingTable(a) => stopping_table::run(&a),
        Command::ExportSrim { run_dir } => export_srim::run(&run_dir),
        Command::Run {
            input,
            out,
            ions,
            seed,
            threads,
            table_cache,
        } => run(&input, &out, ions, seed, threads, table_cache.as_deref()),
    }
}
