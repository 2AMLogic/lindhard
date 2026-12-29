//! `lindhard export-srim`: the SRIM-style text files of a completed ion run.
//!
//! The command, its file list and the run column behind each output column
//! are in `docs/cli.md`, "SRIM-style export"; the line-by-line layout, with
//! the edition and page of the book it follows, is in
//! `docs/srim-export-format.md`.
//!
//! The export is a function of the run directory alone: it reads
//! `summary.json` and the CSVs that summary lists, and writes nothing it did
//! not read. A file is written only when the run holds its quantity, and
//! every quantity the run does not hold is left out and named in one note,
//! never zero-filled.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use lindhard::elements;
use serde::Deserialize;

use crate::output;
use crate::tally::Fate;

/// Å per nm: the run files are in nm, the chapter's files in Å.
const ANGSTROM_PER_NM: f64 = 10.0;

/// The ion range distribution (Tables 9-3 and 9-4, pp. 9-11 and 9-12).
pub const RANGE_FILE: &str = "RANGE.TXT";
/// The lateral spread by depth (Table 9-7, p. 9-17).
pub const LATERAL_FILE: &str = "LATERAL.txt";
/// The vacancy production by depth (Table 9-16, p. 9-30).
pub const VACANCY_FILE: &str = "VACANCY.txt";
/// The ionization by depth (Table 9-14, p. 9-26).
pub const IONIZ_FILE: &str = "IONIZ.txt";
/// The phonons by depth (Table 9-15, p. 9-27).
pub const PHONON_FILE: &str = "PHONON.txt";
/// The kinetics of the sputtered atoms (Tables 9-11 and 9-12, pp. 9-22 and 9-23).
pub const SPUTTER_FILE: &str = "SPUTTER.txt";
/// The kinetics of the backscattered ions (Table 9-9, p. 9-19).
pub const BACKSCAT_FILE: &str = "BACKSCAT.txt";
/// The kinetics of the transmitted ions (Table 9-10, p. 9-20).
pub const TRANSMIT_FILE: &str = "TRANSMIT.txt";

/// Every file the export owns.
const OWNED: [&str; 8] = [
    RANGE_FILE,
    LATERAL_FILE,
    VACANCY_FILE,
    IONIZ_FILE,
    PHONON_FILE,
    SPUTTER_FILE,
    BACKSCAT_FILE,
    TRANSMIT_FILE,
];

/// The column descriptions of the kinetics files (Table 9-9, p. 9-19), as
/// printed between the `=` of the banner.
const KINETICS_COLUMNS: [&str; 5] = [
    "This file tabulates the kinetics of ions or atoms leaving the target.",
    "Column #1: S= Sputtered Atom, B= Backscattered Ion, T= Transmitted Ion.",
    "Col.#2: Ion Number, Col.#3: Z of atom leaving, Col.#4: Atom energy (eV)",
    "Col.#5-7: Last location:  X= Depth into target, Y,Z= Transverse axes.",
    " Col.#8-10: Cosines of final trajectory.",
];

/// Writes the SRIM-style files the run in `run_dir` holds into `run_dir`, and
/// reports on stderr what was written and what was left out.
pub fn run(run_dir: &Path) -> Result<()> {
    let export = Export::read(run_dir)?;
    let written = export.write()?;
    eprintln!("{}: wrote {}", run_dir.display(), written.join(", "));
    if !export.note.is_empty() {
        eprintln!("note: left out because the run does not hold it (nothing is zero-filled):");
        for item in &export.note {
            eprintln!("  - {item}");
        }
    }
    Ok(())
}

/// A run directory read back, with every file the export will write already
/// built in memory: nothing is written before the whole directory has been
/// read and checked.
struct Export {
    dir: PathBuf,
    /// `(file name, text)` of the files this run holds.
    texts: Vec<(&'static str, String)>,
    note: Vec<String>,
}

impl Export {
    /// Reads and checks the run in `dir`.
    fn read(dir: &Path) -> Result<Self> {
        let summary = read_summary(dir)?;
        let depth_name = summary.files.depth_profile.as_deref().with_context(|| {
            format!(
                "{}: lists no depth profile, so the run holds no ion range distribution",
                dir.join(output::SUMMARY_FILE).display()
            )
        })?;
        let depth_text = read_listed(dir, depth_name)?;
        let depth = parse_depth(&depth_text, &shown(dir, depth_name), &summary.input.tally)?;
        let ions = match summary.files.ions.as_deref() {
            Some(name) => {
                let text = read_listed(dir, name)?;
                Some(parse_ions(&text, &shown(dir, name))?)
            }
            None => None,
        };
        let split = match summary.files.energy_split_profile.as_deref() {
            Some(name) => {
                let text = read_listed(dir, name)?;
                Some(parse_energy_split(&text, &shown(dir, name), &summary)?)
            }
            None => None,
        };
        check_run(dir, &summary, &depth, ions.as_deref())?;
        check_energy_split(dir, &summary, split.as_deref())?;
        let by_element = match summary.files.damage_by_element.as_deref() {
            Some(name) => {
                let text = read_listed(dir, name)?;
                let by_element = parse_damage_by_element(&text, &shown(dir, name), &summary)?;
                check_damage_by_element(dir, &summary, &by_element)?;
                Some(by_element)
            }
            None => None,
        };

        let lateral = ions
            .as_deref()
            .zip(summary.beam_axis_nm())
            .map(|(rows, axis)| LateralProfile::from_ions(rows, &depth, axis));
        let moments = range_moments(&summary, lateral.as_ref().map(|profile| &profile.all));
        let range = range_txt(&summary, &depth, &moments)?;
        let mut texts = vec![(RANGE_FILE, range)];
        if let Some(profile) = &lateral {
            texts.push((
                LATERAL_FILE,
                lateral_txt(&summary, &depth, profile, &moments),
            ));
        }
        if let Some(split) = &split {
            texts.push((IONIZ_FILE, ioniz_txt(&summary, split)));
        }
        if let Some(by_element) = &by_element {
            texts.push((VACANCY_FILE, vacancy_txt(&summary, by_element)));
        }
        if let Some(ions) = &ions {
            let beam_z = beam_z(&summary)?;
            let of = |fate| {
                ions.iter()
                    .filter(move |i| i.fate == fate)
                    .collect::<Vec<_>>()
            };
            texts.push((
                BACKSCAT_FILE,
                kinetics_txt(
                    &summary,
                    beam_z,
                    'B',
                    BACKSCAT_FILE,
                    "Backscattered Ions",
                    &of(Fate::Backscattered),
                ),
            ));
            texts.push((
                TRANSMIT_FILE,
                kinetics_txt(
                    &summary,
                    beam_z,
                    'T',
                    TRANSMIT_FILE,
                    "Transmitted Ions",
                    &of(Fate::Transmitted),
                ),
            ));
        }
        let note = note(
            &summary,
            &depth,
            ions.as_deref(),
            split.as_deref(),
            by_element.as_deref(),
        );
        Ok(Self {
            dir: dir.to_path_buf(),
            texts,
            note,
        })
    }

    /// Removes the eight owned names first, so that a failed write leaves an
    /// incomplete set, never a stale one, then writes the files this run holds.
    fn write(&self) -> Result<Vec<&'static str>> {
        for name in OWNED {
            let path = self.dir.join(name);
            match std::fs::remove_file(&path) {
                Err(e) if e.kind() != std::io::ErrorKind::NotFound => {
                    return Err(e).with_context(|| format!("removing stale {}", path.display()));
                }
                _ => {}
            }
        }
        for (name, text) in &self.texts {
            let path = self.dir.join(name);
            std::fs::write(&path, text).with_context(|| format!("writing {}", path.display()))?;
        }
        Ok(self.texts.iter().map(|(name, _)| *name).collect())
    }
}

/// The part of `summary.json` the export reads; keys it does not name are
/// ignored.
#[derive(Deserialize)]
struct Summary {
    software: SummarySoftware,
    input: SummaryInput,
    physics: SummaryPhysics,
    results: SummaryResults,
    files: SummaryFiles,
}

#[derive(Deserialize)]
struct SummarySoftware {
    name: String,
    version: String,
    git_describe: String,
}

#[derive(Deserialize)]
struct SummaryInput {
    beam: SummaryBeam,
    target: SummaryTarget,
    tally: DepthGrid,
}

#[derive(Deserialize)]
struct DepthGrid {
    depth_bins: usize,
    depth_bin_nm: f64,
}

impl DepthGrid {
    /// Refuses a grid no profile can lay out.
    fn check(&self, what: &str) -> Result<()> {
        if self.depth_bins == 0 || !self.depth_bin_nm.is_finite() || self.depth_bin_nm <= 0.0 {
            bail!("{what}: invalid depth grid in summary.json");
        }
        Ok(())
    }

    /// Whether `actual` is the edge `index` of the grid, from 0. The writer
    /// converts the configured width to metres and back to nm: allow rounding
    /// in that conversion and the JSON round trip.
    fn matches(&self, actual: f64, index: usize) -> bool {
        let expected = index as f64 * self.depth_bin_nm;
        expected.is_finite() && (actual - expected).abs() <= 4.0 * f64::EPSILON * expected
    }
}

#[derive(Deserialize)]
struct SummaryTarget {
    #[serde(default)]
    solids: Vec<serde::de::IgnoredAny>,
    #[serde(default)]
    layers: Vec<serde::de::IgnoredAny>,
    #[serde(default)]
    substrate: Option<serde::de::IgnoredAny>,
    #[serde(default)]
    voxels: Option<serde::de::IgnoredAny>,
    #[serde(default)]
    meshes: Vec<serde::de::IgnoredAny>,
}

impl SummaryTarget {
    /// Whether the run's target was a layer stack, so that `physics.target`
    /// lists layers. Solid, voxel and mesh runs list regions there instead.
    fn is_layer_stack(&self) -> bool {
        self.solids.is_empty() && self.voxels.is_none() && self.meshes.is_empty()
    }

    /// The input key of a target that is not a layer stack.
    fn region_key(&self) -> &'static str {
        if self.voxels.is_some() {
            "input.target.voxels"
        } else if !self.meshes.is_empty() {
            "input.target.meshes"
        } else {
            "input.target.solids"
        }
    }
}

#[derive(Deserialize)]
struct SummaryBeam {
    ion: String,
    #[serde(default)]
    energy_ev: Option<f64>,
}

#[derive(Deserialize)]
struct SummaryPhysics {
    target: Vec<SummaryLayer>,
}

#[derive(Deserialize)]
struct SummaryLayer {
    source: String,
    front_nm: f64,
    #[serde(default)]
    back_nm: Option<f64>,
    atom_density_per_cm3: f64,
    material: SummaryMaterial,
}

#[derive(Deserialize)]
struct SummaryMaterial {
    #[serde(default)]
    density_g_cm3: Option<f64>,
    elements: Vec<SummaryElement>,
}

#[derive(Deserialize)]
struct SummaryElement {
    #[serde(default)]
    symbol: Option<String>,
    #[serde(default)]
    z: Option<u8>,
    #[serde(default)]
    atom_fraction: Option<f64>,
}

#[derive(Deserialize)]
struct SummaryResults {
    histories: u64,
    primaries: SummaryPrimaries,
    recoils: SummaryRecoils,
    /// Mean per ion, eV: what the energy profiles must add up to.
    energy_budget_ev_per_ion: SummaryBudget,
    /// What the per-element defect profile must add up to.
    damage: SummaryDamage,
    range: SummaryRange,
    escapes: SummaryEscapes,
}

#[derive(Deserialize)]
struct SummaryDamage {
    cascade: SummaryCascade,
    nrt: SummaryPka,
}

#[derive(Deserialize)]
struct SummaryCascade {
    displacements: u64,
    vacancies: u64,
    interstitials: u64,
    replacements: u64,
}

#[derive(Deserialize)]
struct SummaryPka {
    pka_count: u64,
}

#[derive(Deserialize)]
struct SummaryBudget {
    incident: f64,
    electronic_nonlocal: f64,
    electronic_local: f64,
    lattice: f64,
    rest: f64,
}

#[derive(Deserialize)]
struct SummaryPrimaries {
    stopped: u64,
    backscattered: u64,
    transmitted: u64,
}

#[derive(Deserialize)]
struct SummaryRecoils {
    transmitted: u64,
}

#[derive(Deserialize)]
struct SummaryRange {
    stopped: u64,
    /// Absent from a run made before the lateral and radial moments were
    /// measured from the beam entry point.
    #[serde(default)]
    beam_axis_nm: Option<[f64; 2]>,
    #[serde(default)]
    depth: Option<SummaryMoments>,
    #[serde(default)]
    radial: Option<SummaryMoments>,
}

/// The moments of one length distribution, in nm.
#[derive(Deserialize)]
struct SummaryMoments {
    mean_nm: f64,
    std_dev_nm: f64,
    skewness: f64,
    kurtosis: f64,
}

#[derive(Deserialize)]
struct SummaryEscapes {
    species: Vec<SummarySpecies>,
}

#[derive(Deserialize)]
struct SummarySpecies {
    species: usize,
    z: u8,
    beam: bool,
}

#[derive(Deserialize)]
struct SummaryFiles {
    depth_profile: Option<String>,
    ions: Option<String>,
    /// Absent from a run made before the energy profile was split into the
    /// ions' and the recoils' part.
    energy_split_profile: Option<String>,
    /// Absent from a run made before the cascade defects were tallied per
    /// element and the primary knock-ons by depth.
    damage_by_element: Option<String>,
}

impl Summary {
    /// `[y0, z0]` of the beam axis, nm. A run that does not record it has
    /// radial moments measured from `y = z = 0`, which is the axis of a layer
    /// stack; for any other target the axis is unknown (`None`).
    fn beam_axis_nm(&self) -> Option<[f64; 2]> {
        let target = &self.input.target;
        let stack = !target.layers.is_empty() || target.substrate.is_some();
        self.results
            .range
            .beam_axis_nm
            .or(stack.then_some([0.0; 2]))
    }
}

fn read_summary(dir: &Path) -> Result<Summary> {
    let path = dir.join(output::SUMMARY_FILE);
    if !path.is_file() {
        for (name, kind) in [
            (crate::electron::SUMMARY_FILE, "an electron run"),
            (output::DYNAMIC_SUMMARY_FILE, "a dynamic run"),
            (crate::exposure::SUMMARY_FILE, "an exposure run"),
        ] {
            if dir.join(name).is_file() {
                bail!(
                    "{} holds {}, {}: `lindhard export-srim` needs the {} of a completed ion run \
                     without [dynamic]",
                    dir.display(),
                    name,
                    kind,
                    output::SUMMARY_FILE
                );
            }
        }
        if !dir.is_dir() {
            bail!(
                "{} is not a directory, so not a completed ion run",
                dir.display()
            );
        }
        bail!(
            "{} not found: {} is not a completed ion run",
            path.display(),
            dir.display()
        );
    }
    let text =
        std::fs::read_to_string(&path).with_context(|| format!("reading {}", path.display()))?;
    let value: serde_json::Value = serde_json::from_str(&text)
        .with_context(|| format!("{}: not a summary the export can read", path.display()))?;
    let shown = |key: &str| value["format"][key].as_str();
    let (Some(name), Some(version)) = (shown("name"), value["format"]["version"].as_u64()) else {
        bail!(
            "{}: not a summary the export can read: no `format` with a name and a version",
            path.display()
        );
    };
    if name != output::FORMAT_NAME || version != u64::from(output::FORMAT_VERSION) {
        bail!(
            "{}: format {name} version {version}, but the export reads {} version {}",
            path.display(),
            output::FORMAT_NAME,
            output::FORMAT_VERSION
        );
    }
    let summary: Summary = serde_json::from_value(value)
        .with_context(|| format!("{}: not a summary the export can read", path.display()))?;
    Ok(summary)
}

/// The path of a file the summary lists, for messages.
fn shown(dir: &Path, name: &str) -> String {
    dir.join(name).display().to_string()
}

fn read_listed(dir: &Path, name: &str) -> Result<String> {
    let path = dir.join(name);
    std::fs::read_to_string(&path).with_context(|| {
        format!(
            "{}: listed in {} but not readable, so the output set is incomplete",
            path.display(),
            output::SUMMARY_FILE
        )
    })
}

/// One row of `depth_profile.csv`. `per_nm` is `None` for the overflow row,
/// whose upper edge is `inf` and whose density is empty.
#[derive(Debug)]
struct DepthBin {
    lo_nm: f64,
    stopped: u64,
    per_nm: Option<f64>,
}

fn parse_depth(text: &str, what: &str, grid: &DepthGrid) -> Result<Vec<DepthBin>> {
    const HEADER: &str = "depth_lo_nm,depth_hi_nm,stopped_primaries,fraction_per_nm";
    let mut lines = text.lines();
    if lines.next() != Some(HEADER) {
        bail!("{what}: not a depth profile: expected the header `{HEADER}`");
    }
    grid.check(what)?;
    let mut bins = Vec::new();
    let mut overflow = false;
    for (i, line) in lines.enumerate() {
        let at = format!("{what}: line {}", i + 2);
        if overflow {
            bail!("{at}: a row follows the overflow row");
        }
        let f = fields(line, 4, &at)?;
        let lo = finite(f[0], &at)?;
        let hi = number(f[1], &at)?;
        if hi.is_nan() || hi < lo {
            bail!("{at}: the upper edge {hi} is not at or above the lower edge {lo}");
        }
        let stopped = count(f[2], &at)?;
        let per_nm = match (f[3].is_empty(), hi.is_infinite()) {
            (true, true) => {
                overflow = true;
                None
            }
            (false, false) => Some(finite(f[3], &at)?),
            (true, false) => bail!("{at}: an empty density in a row with a finite upper edge"),
            (false, true) => bail!("{at}: a density in the overflow row"),
        };
        if !grid.matches(lo, i) || (!overflow && !grid.matches(hi, i + 1)) {
            bail!("{at}: depth edges disagree with the grid in summary.json");
        }
        bins.push(DepthBin {
            lo_nm: lo,
            stopped,
            per_nm,
        });
    }
    if !overflow {
        bail!("{what}: missing terminal overflow row");
    }
    if bins.len() != grid.depth_bins {
        bail!(
            "{what}: found {} depth rows, expected {} from summary.json",
            bins.len(),
            grid.depth_bins
        );
    }
    Ok(bins)
}

/// One row of `ions.csv`: the final state of one primary.
#[derive(Debug)]
struct Ion {
    index: u64,
    fate: Fate,
    pos_nm: [f64; 3],
    energy_ev: f64,
    dir: [f64; 3],
}

fn parse_ions(text: &str, what: &str) -> Result<Vec<Ion>> {
    const HEADER: &str = "index,fate,x_nm,y_nm,z_nm,energy_ev,dir_x,dir_y,dir_z,layer";
    let mut lines = text.lines();
    if lines.next() != Some(HEADER) {
        bail!("{what}: not a per-ion table: expected the header `{HEADER}`");
    }
    let mut ions = Vec::new();
    for (i, line) in lines.enumerate() {
        let at = format!("{what}: line {}", i + 2);
        let f = fields(line, 10, &at)?;
        let fate = match f[1] {
            "stopped" => Fate::Stopped,
            "backscattered" => Fate::Backscattered,
            "transmitted" => Fate::Transmitted,
            "lateral" => Fate::Lateral,
            other => bail!("{at}: unknown fate `{other}`"),
        };
        ions.push(Ion {
            index: count(f[0], &at)?,
            fate,
            pos_nm: [finite(f[2], &at)?, finite(f[3], &at)?, finite(f[4], &at)?],
            energy_ev: finite(f[5], &at)?,
            dir: [finite(f[6], &at)?, finite(f[7], &at)?, finite(f[8], &at)?],
        });
    }
    Ok(ions)
}

/// The depth edges of a row of a profile with an underflow row, whose lower
/// edge is written `-inf`.
fn edges(lo: &str, hi: &str, at: &str) -> Result<(f64, f64)> {
    let lo_nm = if lo == "-inf" {
        f64::NEG_INFINITY
    } else {
        finite(lo, at)?
    };
    let hi_nm = number(hi, at)?;
    if hi_nm.is_nan() || hi_nm < lo_nm {
        bail!("{at}: the upper edge {hi_nm} is not at or above the lower edge {lo_nm}");
    }
    Ok((lo_nm, hi_nm))
}

/// The layout of a profile laid out like `energy_profile.csv`: a row per
/// depth bin, then the underflow row (`depth_lo_nm = -inf`) and the overflow
/// row (`depth_hi_nm = inf`), whose densities are empty. Checked row by row.
struct Layout<'a> {
    what: &'a str,
    grid: &'a DepthGrid,
    /// The rows read so far inside the grid, and those outside it: one after
    /// the underflow row, two after the overflow row.
    inside: usize,
    outside: u8,
}

impl<'a> Layout<'a> {
    fn new(what: &'a str, grid: &'a DepthGrid) -> Self {
        Self {
            what,
            grid,
            inside: 0,
            outside: 0,
        }
    }

    /// Checks the row `i`, of the depth edges `lo_nm` and `hi_nm`: its
    /// densities are empty only in the two rows outside the grid, which come
    /// after every bin, the underflow row first, and its edges are the
    /// grid's. Returns what `read` makes of the density fields `densities`
    /// in a row inside the grid, and `None` in a row outside it.
    fn row<C>(
        &mut self,
        i: usize,
        (lo_nm, hi_nm): (f64, f64),
        densities: &[&str],
        read: impl FnOnce(&[&str]) -> Result<C>,
        at: &str,
    ) -> Result<Option<C>> {
        let below = lo_nm == f64::NEG_INFINITY;
        let above = hi_nm == f64::INFINITY;
        // Only the two rows outside the grid have empty densities.
        let empty = densities.iter().all(|d| d.is_empty());
        if empty != (below || above) {
            if empty {
                bail!("{at}: an empty density in a row with finite edges");
            }
            bail!("{at}: a density in a row outside the grid, whose densities are empty");
        }
        let read = if empty { None } else { Some(read(densities)?) };
        if below || above {
            // Both come after every bin, the underflow row first, so the
            // underflow row finds no row outside the grid before it and the
            // overflow row exactly one.
            if self.outside != u8::from(!below) || self.inside != self.grid.depth_bins {
                bail!("{at}: the underflow and overflow rows follow the depth bins, in that order");
            }
            let (edge, index) = if below {
                (hi_nm, 0)
            } else {
                (lo_nm, self.grid.depth_bins)
            };
            if !self.grid.matches(edge, index) {
                bail!("{at}: depth edges disagree with the grid in summary.json");
            }
            self.outside += 1;
        } else {
            if !self.grid.matches(lo_nm, i) || !self.grid.matches(hi_nm, i + 1) {
                bail!("{at}: depth edges disagree with the grid in summary.json");
            }
            self.inside += 1;
        }
        Ok(read)
    }

    /// Refuses a profile whose rows are not every bin, then the underflow
    /// and the overflow row.
    fn finish(&self) -> Result<()> {
        let rows = self.inside + usize::from(self.outside);
        if rows != self.grid.depth_bins + 2 || self.outside != 2 {
            bail!(
                "{}: found {rows} rows, expected {} bins and an underflow and an overflow row",
                self.what,
                self.grid.depth_bins
            );
        }
        Ok(())
    }
}

/// One row of `energy_split_profile.csv`, with its upper depth edge in nm.
/// `ev` is the energy summed over all histories in eV, in the order
/// electronic by ions, electronic by recoils, lattice by ions, lattice by
/// recoils; `per_nm` the same per ion per nm, `None` in the underflow and
/// overflow rows, whose densities are empty.
#[derive(Debug)]
struct SplitBin {
    hi_nm: f64,
    ev: [f64; 4],
    per_nm: Option<[f64; 4]>,
}

fn split_header() -> &'static str {
    "depth_lo_nm,depth_hi_nm,electronic_by_ions_ev,electronic_by_recoils_ev,lattice_by_ions_ev,lattice_by_recoils_ev,electronic_by_ions_ev_per_ion_per_nm,electronic_by_recoils_ev_per_ion_per_nm,lattice_by_ions_ev_per_ion_per_nm,lattice_by_recoils_ev_per_ion_per_nm"
}

/// Reads `energy_split_profile.csv`: a body row per depth bin, then the
/// underflow row (`depth_lo_nm = -inf`) and the overflow row
/// (`depth_hi_nm = inf`), as `energy_profile.csv` is laid out.
fn parse_energy_split(text: &str, what: &str, summary: &Summary) -> Result<Vec<SplitBin>> {
    let mut lines = text.lines();
    if lines.next() != Some(split_header()) {
        bail!(
            "{what}: not a split energy profile: expected the header `{}`",
            split_header()
        );
    }
    let grid = &summary.input.tally;
    grid.check(what)?;
    let mut layout = Layout::new(what, grid);
    let histories = summary.results.histories;
    let mut bins = Vec::new();
    for (i, line) in lines.enumerate() {
        let at = format!("{what}: line {}", i + 2);
        let f = fields(line, 10, &at)?;
        let ev = [
            finite(f[2], &at)?,
            finite(f[3], &at)?,
            finite(f[4], &at)?,
            finite(f[5], &at)?,
        ];
        let (lo_nm, hi_nm) = edges(f[0], f[1], &at)?;
        let per_nm = layout.row(
            i,
            (lo_nm, hi_nm),
            &f[6..],
            |density_fields| {
                let mut read = [0.0; 4];
                for (k, d) in density_fields.iter().enumerate() {
                    let density = finite(d, &at)?;
                    let expected = output::energy_density(ev[k], histories, grid.depth_bin_nm);
                    // The writer converts the bin width from metres back to nm.
                    let tolerance = 8.0 * f64::EPSILON * expected.abs();
                    if !expected.is_finite() || (density - expected).abs() > tolerance {
                        bail!("{at}: density {density} in column {} disagrees with the expected {expected} eV/ion/nm", 7 + k);
                    }
                    read[k] = density;
                }
                Ok(read)
            },
            &at,
        )?;
        bins.push(SplitBin { hi_nm, ev, per_nm });
    }
    layout.finish()?;
    Ok(bins)
}

/// Refuses a split energy profile that is not the run's: its columns, ions
/// and recoils together, must add up to the energy budget of the summary
/// times its histories.
fn check_energy_split(dir: &Path, summary: &Summary, split: Option<&[SplitBin]>) -> Result<()> {
    let Some(split) = split else {
        return Ok(());
    };
    let r = &summary.results;
    let n = r.histories as f64;
    let b = &r.energy_budget_ev_per_ion;
    let sum = |k: usize| {
        split
            .iter()
            .map(|bin| bin.ev[k] + bin.ev[k + 1])
            .sum::<f64>()
    };
    let summary_path = dir.join(output::SUMMARY_FILE).display().to_string();
    // Rounding of the three separately accumulated sums.
    let tol = |want: f64| 1e-9 * (n * b.incident).abs().max(want.abs());
    for (what, got, want) in [
        (
            "electronic loss",
            sum(0),
            n * (b.electronic_nonlocal + b.electronic_local),
        ),
        (
            "energy left in the lattice",
            sum(2),
            n * (b.lattice + b.rest),
        ),
    ] {
        if (got - want).abs() > tol(want) {
            bail!(
                "{summary_path}: the split energy profile holds {got} eV of {what}, the summary \
                 says {want}"
            );
        }
    }
    Ok(())
}

fn fields<'a>(line: &'a str, n: usize, at: &str) -> Result<Vec<&'a str>> {
    let f: Vec<&str> = line.split(',').collect();
    if f.len() != n {
        bail!(
            "{at}: expected {n} comma-separated fields, found {}",
            f.len()
        );
    }
    Ok(f)
}

/// The defect counts of `damage_by_element_profile.csv` per target element,
/// in the order of its columns, and the column of the primary knock-ons.
const DEFECTS: [&str; 4] = [
    "displacements",
    "vacancies",
    "interstitials",
    "replacements",
];
const KNOCK_ONS: &str = "primary_knock_ons";

/// One row of `damage_by_element_profile.csv`, with its upper depth edge in
/// nm. `counts` holds the count columns of the header in order: the four
/// defect profiles of each target element, then the primary knock-ons.
/// `per_nm` is `None` in the underflow and overflow rows, whose densities
/// are empty.
#[derive(Debug)]
struct DefectBin {
    hi_nm: f64,
    counts: Vec<u64>,
    per_nm: Option<Vec<f64>>,
}

/// The target elements of a run, `(species index, Z)` in species order: the
/// elements `damage_by_element_profile.csv` has its columns for. The beam
/// has none: a beam particle is never a displaced target atom.
fn target_species(summary: &Summary) -> Vec<(usize, u8)> {
    summary
        .results
        .escapes
        .species
        .iter()
        .filter(|s| !s.beam)
        .map(|s| (s.species, s.z))
        .collect()
}

/// The count columns of `damage_by_element_profile.csv` of a run: the four
/// defect profiles of each target element, then the primary knock-ons.
fn defect_columns(summary: &Summary) -> Vec<String> {
    let mut columns = Vec::new();
    for (species, z) in target_species(summary) {
        for kind in DEFECTS {
            columns.push(format!("{kind}_{species}_{}", elements::symbol(z)));
        }
    }
    columns.push(KNOCK_ONS.to_string());
    columns
}

/// Reads `damage_by_element_profile.csv`: a body row per depth bin, then the
/// underflow row (`depth_lo_nm = -inf`) and the overflow row
/// (`depth_hi_nm = inf`). The header must name the defect columns of this
/// run's target elements, in order, so the file of another run is refused.
fn parse_damage_by_element(text: &str, what: &str, summary: &Summary) -> Result<Vec<DefectBin>> {
    let columns = defect_columns(summary);
    let densities: Vec<String> = columns
        .iter()
        .map(|c| format!("{c}_per_ion_per_nm"))
        .collect();
    let header = format!(
        "depth_lo_nm,depth_hi_nm,{},{}",
        columns.join(","),
        densities.join(",")
    );
    let mut lines = text.lines();
    if lines.next() != Some(header.as_str()) {
        bail!(
            "{what}: not the per-element defect profile of this run: expected the header \
             `{header}`"
        );
    }
    let grid = &summary.input.tally;
    grid.check(what)?;
    let mut layout = Layout::new(what, grid);
    let n = columns.len();
    let histories = summary.results.histories;
    let mut bins = Vec::new();
    for (i, line) in lines.enumerate() {
        let at = format!("{what}: line {}", i + 2);
        let f = fields(line, 2 + 2 * n, &at)?;
        let (lo_nm, hi_nm) = edges(f[0], f[1], &at)?;
        let counts: Vec<u64> = f[2..2 + n]
            .iter()
            .map(|c| count(c, &at))
            .collect::<Result<_>>()?;
        let per_nm = layout.row(
            i,
            (lo_nm, hi_nm),
            &f[2 + n..],
            |density_fields| {
                let mut read = Vec::with_capacity(n);
                for (k, d) in density_fields.iter().enumerate() {
                    let density = finite(d, &at)?;
                    let expected = output::density(counts[k], histories, grid.depth_bin_nm);
                    // The writer converts the bin width from metres back to nm.
                    let tolerance = 8.0 * f64::EPSILON * expected.abs();
                    if !expected.is_finite() || (density - expected).abs() > tolerance {
                        bail!(
                            "{at}: density {density} in column {} disagrees with the expected \
                             {expected} per ion per nm",
                            3 + n + k
                        );
                    }
                    read.push(density);
                }
                Ok(read)
            },
            &at,
        )?;
        bins.push(DefectBin {
            hi_nm,
            counts,
            per_nm,
        });
    }
    layout.finish()?;
    Ok(bins)
}

/// Refuses a per-element defect profile that is not the run's: each defect,
/// summed over the elements and over every row, must equal the cascade count
/// of the summary, and the primary knock-ons its `pka_count`.
fn check_damage_by_element(dir: &Path, summary: &Summary, by_element: &[DefectBin]) -> Result<()> {
    let elements = target_species(summary).len();
    let cascade = &summary.results.damage.cascade;
    let column = |column: usize| -> u64 { by_element.iter().map(|bin| bin.counts[column]).sum() };
    // A defect counted over the elements: the column `kind` of each.
    let over_elements = |kind: usize| -> u64 { (0..elements).map(|e| column(4 * e + kind)).sum() };
    for (what, got, want) in [
        ("displacements", over_elements(0), cascade.displacements),
        ("vacancies", over_elements(1), cascade.vacancies),
        ("interstitials", over_elements(2), cascade.interstitials),
        ("replacements", over_elements(3), cascade.replacements),
        (
            "primary knock-on atoms",
            column(4 * elements),
            summary.results.damage.nrt.pka_count,
        ),
    ] {
        if got != want {
            bail!(
                "{}: `{}` holds {got} {what}, the summary says {want}",
                dir.join(output::SUMMARY_FILE).display(),
                summary
                    .files
                    .damage_by_element
                    .as_deref()
                    .unwrap_or_default()
            );
        }
    }
    Ok(())
}

fn number(s: &str, at: &str) -> Result<f64> {
    s.parse::<f64>()
        .with_context(|| format!("{at}: `{s}` is not a number"))
}

fn finite(s: &str, at: &str) -> Result<f64> {
    let x = number(s, at)?;
    if !x.is_finite() {
        bail!("{at}: `{s}` is not a finite number");
    }
    Ok(x)
}

fn count(s: &str, at: &str) -> Result<u64> {
    s.parse::<u64>()
        .with_context(|| format!("{at}: `{s}` is not a count"))
}

/// Refuses a directory whose files do not describe one run: a summary beside
/// the CSVs of another run would export numbers that belong together only by
/// accident.
fn check_run(
    dir: &Path,
    summary: &Summary,
    depth: &[DepthBin],
    ions: Option<&[Ion]>,
) -> Result<()> {
    let summary_path = dir.join(output::SUMMARY_FILE).display().to_string();
    let stopped: u64 = depth.iter().map(|b| b.stopped).sum();
    if stopped != summary.results.range.stopped {
        bail!(
            "{summary_path}: the depth profile holds {stopped} stopped primaries, the summary \
             says {}",
            summary.results.range.stopped
        );
    }
    if let Some(ions) = ions {
        let with = |fate| ions.iter().filter(|i| i.fate == fate).count() as u64;
        let p = &summary.results.primaries;
        if ions.len() as u64 != summary.results.histories
            || with(Fate::Stopped) != p.stopped
            || with(Fate::Backscattered) != p.backscattered
            || with(Fate::Transmitted) != p.transmitted
        {
            bail!(
                "{summary_path}: the per-ion table does not match the primary counts of the summary"
            );
        }
    }
    Ok(())
}

/// `x` in the notation of the chapter's data rows: a mantissa in `[0.1, 1)`
/// with five significant digits and a signed two-digit exponent, for example
/// `.33890E+03` or `-.44030E-07`; zero as `.00000E+00`.
fn e_format(x: f64) -> String {
    if !x.is_finite() {
        return format!("{x:.4e}");
    }
    let x = if x == 0.0 { 0.0 } else { x };
    let text = format!("{:.4e}", x.abs());
    let (mantissa, exponent) = text.split_once('e').expect("Rust writes an exponent");
    let mut m: f64 = mantissa.parse().expect("Rust writes a mantissa");
    let mut exp: i32 = exponent.parse().expect("Rust writes an integer exponent");
    if m >= 10.0 {
        m /= 10.0;
        exp += 1;
    }
    let digits = (m * 1e4).round() as u64;
    if digits == 0 {
        return ".00000E+00".to_string();
    }
    let sign = if x.is_sign_negative() { "-" } else { "" };
    exp += 1;
    let esign = if exp < 0 { '-' } else { '+' };
    format!("{sign}.{digits:05}E{esign}{:02}", exp.abs())
}

/// A direction cosine as the chapter's rows print it: four decimals and no
/// leading zero, `-.7723` or `.5846`.
fn cosine(x: f64) -> String {
    let s = format!("{x:.4}");
    if s == "-0.0000" {
        ".0000".to_string()
    } else if let Some(rest) = s.strip_prefix("0.") {
        format!(".{rest}")
    } else if let Some(rest) = s.strip_prefix("-0.") {
        format!("-.{rest}")
    } else {
        s
    }
}

/// A percentage as the chapter's target block prints it: three significant
/// digits with trailing zeros dropped (`100`, `33.3`, `46.7`).
fn percent(x: f64) -> String {
    // Round once at three significant digits, then use the shortest decimal
    // spelling of that value to drop trailing zeros.
    let rounded: f64 = format!("{x:.2e}").parse().expect("formatted percentage");
    rounded.to_string()
}

/// A per-ion count as the header of `VACANCY.txt` prints its totals: rounded
/// once to five significant digits and written in plain decimal notation with
/// trailing zeros dropped (`940.12`, `137`, `0.0003`). The chapter's header
/// is not in exponent notation, so a small count keeps its digits instead of
/// rounding to a zero.
fn plain(x: f64) -> String {
    let rounded: f64 = format!("{x:.4e}").parse().expect("formatted count");
    rounded.to_string()
}

/// The beam energy in keV, or `spectrum` for a beam without a single energy.
fn kev(beam: &SummaryBeam) -> String {
    beam.energy_ev
        .map_or_else(|| "spectrum".to_string(), |e| format!("{}", e / 1000.0))
}

/// A length in nm as Å with two decimals, right-aligned in nine columns;
/// blank for a value the run does not hold.
fn angstrom(nm: Option<f64>) -> String {
    nm.map_or_else(
        || " ".repeat(9),
        |x| format!("{:>9.2}", x * ANGSTROM_PER_NM),
    )
}

/// One of the chapter's two-value header lines (Table 9-3, p. 9-11).
fn moment_line(label: &str, range: Option<f64>, straggling: Option<f64>) -> String {
    format!(
        " {label} = {} A   Straggling = {} A",
        angstrom(range),
        angstrom(straggling)
    )
}

fn pad_to(line: &mut String, column: usize) {
    while line.len() < column {
        line.push(' ');
    }
}

/// Appends `word` centred in the column of `width` characters that starts at
/// `start`, as the chapter centres its column titles.
fn centred(line: &mut String, word: &str, start: usize, width: usize) {
    pad_to(line, start + width.saturating_sub(word.len()).div_ceil(2));
    line.push_str(word);
}

/// A fixed-width text line, built by placing words at column positions.
struct Line(String);

impl Line {
    /// Right-aligns `word` so that it ends just before column `end`.
    fn right(mut self, word: &str, end: usize) -> Self {
        pad_to(&mut self.0, end.saturating_sub(word.len()));
        self.0.push_str(word);
        self
    }

    /// Centres `word` over the columns `lo..hi`.
    fn centre(mut self, word: &str, lo: usize, hi: usize) -> Self {
        pad_to(&mut self.0, lo + (hi - lo).saturating_sub(word.len()) / 2);
        self.0.push_str(word);
        self
    }

    fn finish(self) -> String {
        self.0
    }
}

/// `text` centred between `=` runs on a 74-column line, as the chapter's
/// version banner (Table 9-9, p. 9-19).
fn banner(text: &str) -> String {
    let room = 72usize.saturating_sub(text.len());
    let left = room / 2;
    format!("{} {text} {}", "=".repeat(left), "=".repeat(room - left))
}

fn layer_names(layers: &[SummaryLayer], separator: &str) -> String {
    layers
        .iter()
        .map(|l| l.source.as_str())
        .collect::<Vec<_>>()
        .join(separator)
}

/// The atomic number the run records for its beam species.
fn beam_z(summary: &Summary) -> Result<u8> {
    summary
        .results
        .escapes
        .species
        .iter()
        .find(|s| s.beam)
        .map(|s| s.z)
        .context("summary.json: no beam species under results.escapes")
}

/// The element a target entry names: by its symbol, else by its atomic number.
fn element(e: &SummaryElement) -> Result<&'static elements::Element> {
    let (named, found) = match (&e.symbol, e.z) {
        (Some(s), _) => (format!("`{s}`"), elements::element_by_symbol(s)),
        (None, Some(z)) => (format!("with Z = {z}"), elements::element(z)),
        (None, None) => (String::from("with neither `symbol` nor `z`"), None),
    };
    found.with_context(|| format!("target element {named} is not in the element table"))
}

/// The layer's lines of the chapter's TARGET MATERIAL block (Table 9-3,
/// p. 9-11). The mass percent is the atom fraction times the standard atomic
/// weight, normalised.
fn target_material(out: &mut String, n: usize, layer: &SummaryLayer) -> Result<()> {
    writeln!(out, "Layer{n:>3} : {}", layer.source).unwrap();
    let width = layer.back_nm.map_or_else(
        || "substrate".to_string(),
        |back| format!("{}A", e_format((back - layer.front_nm) * ANGSTROM_PER_NM)),
    );
    let mass = layer
        .material
        .density_g_cm3
        .map_or_else(String::new, |rho| format!(" = {rho} g/cm3"));
    writeln!(
        out,
        "Layer Width={width}  Layer #{n}- Density={:.3E} atoms/cm3{mass}",
        layer.atom_density_per_cm3
    )
    .unwrap();
    let mut parts = Vec::new();
    for e in &layer.material.elements {
        let fraction = e.atom_fraction.with_context(|| {
            format!(
                "target layer `{}`: an element without an atom fraction",
                layer.source
            )
        })?;
        let el = element(e)?;
        parts.push((fraction, fraction * el.atomic_weight, el.symbol));
    }
    let total: f64 = parts.iter().map(|p| p.1).sum();
    if total.is_nan() || total <= 0.0 {
        bail!(
            "target layer `{}`: its atom fractions carry no mass",
            layer.source
        );
    }
    for (fraction, weight, symbol) in parts {
        writeln!(
            out,
            "  Layer #{n:>2}- {symbol:>2} = {:<4} Atomic Percent = {:<4} Mass Percent",
            percent(fraction * 100.0),
            percent(weight / total * 100.0)
        )
        .unwrap();
    }
    Ok(())
}

/// Equations 9-1 to 9-3 and the radial population variance (p. 8-25).
#[derive(Clone, Default)]
struct Spread {
    count: usize,
    abs_y_sum: f64,
    projected_square_sum: f64,
    radial_mean: f64,
    radial_m2: f64,
}

impl Spread {
    fn add(&mut self, y: f64, z: f64) {
        self.count += 1;
        self.abs_y_sum += y.abs();
        self.projected_square_sum += ((y.abs() + z.abs()) / 2.0).powi(2);
        let radius = y.hypot(z);
        let delta = radius - self.radial_mean;
        self.radial_mean += delta / self.count as f64;
        self.radial_m2 += delta * (radius - self.radial_mean);
    }

    /// Projected range, projected straggling, radial range and radial straggling in nm.
    fn values(&self) -> Option<[f64; 4]> {
        let n = self.count as f64;
        (self.count > 0).then(|| {
            [
                self.abs_y_sum / n,
                (self.projected_square_sum / n).sqrt(),
                self.radial_mean,
                (self.radial_m2 / n).sqrt(),
            ]
        })
    }
}

struct LateralProfile {
    all: Spread,
    by_depth: Vec<Spread>,
}

impl LateralProfile {
    /// The spread of the stopped ions about the beam axis `axis_nm`
    /// (`[y0, z0]`); `ions.csv` holds positions in geometry coordinates.
    fn from_ions(ions: &[Ion], depth: &[DepthBin], axis_nm: [f64; 2]) -> Self {
        let mut profile = Self {
            all: Spread::default(),
            by_depth: vec![Spread::default(); depth.len()],
        };
        for ion in ions.iter().filter(|ion| ion.fate == Fate::Stopped) {
            let [x, y, z] = ion.pos_nm;
            // The tally includes negative depths in the first bin and the
            // upper tail in the last. An ion on a lower edge belongs to that bin.
            let index = depth
                .partition_point(|bin| bin.lo_nm <= x)
                .saturating_sub(1);
            let (y, z) = (y - axis_nm[0], z - axis_nm[1]);
            profile.by_depth[index].add(y, z);
            profile.all.add(y, z);
        }
        profile
    }
}

/// The same three overall range lines appear in Tables 9-3 and 9-7.
fn range_moments(summary: &Summary, spread: Option<&Spread>) -> String {
    let d = summary.results.range.depth.as_ref();
    // Moments about an unknown axis may be offset: leave them out.
    let r = summary
        .results
        .range
        .radial
        .as_ref()
        .filter(|_| summary.beam_axis_nm().is_some());
    let [lateral, lateral_sd, radial, radial_sd] = spread
        .and_then(Spread::values)
        .map_or([None; 4], |values| values.map(Some));
    let mut out = String::new();
    for line in [
        moment_line(
            "Ion Average Range",
            d.map(|m| m.mean_nm),
            d.map(|m| m.std_dev_nm),
        ),
        moment_line("Ion Lateral Range", lateral, lateral_sd),
        moment_line(
            "Ion Radial  Range",
            r.map(|m| m.mean_nm).or(radial),
            r.map(|m| m.std_dev_nm).or(radial_sd),
        ),
    ] {
        writeln!(out, "{line}").unwrap();
    }
    out
}

/// Run identification shared by the range and lateral tables.
fn distribution_title(summary: &Summary) -> String {
    let target = if summary.input.target.is_layer_stack() {
        layer_names(&summary.physics.target, "/")
    } else {
        "solid target".to_string()
    };
    let sw = &summary.software;
    format!(
        "====== {} into {target} =======\n{} {} ({})\n",
        summary.input.beam.ion, sw.name, sw.version, sw.git_describe
    )
}

/// Table 9-7 (p. 9-17), restricted to finite bins with stopped ions.
fn lateral_txt(
    summary: &Summary,
    depth: &[DepthBin],
    profile: &LateralProfile,
    moments: &str,
) -> String {
    let mut out = distribution_title(summary);
    out.push_str("=====================================\n       LATERAL SPREAD OF IONS\n");
    out.push_str("====================================================================\n");
    out.push_str(moments);
    out.push_str("====================================================================\n");
    out.push_str("                LATERAL     Projected      LATERAL        Radial\n");
    out.push_str("  TARGET       PROJ.RANGE   Straggling      RADIAL      Straggling\n");
    out.push_str("  DEPTH (A)   (Angstroms)   (Angstroms)   (Angstroms)   (Angstroms)\n");
    out.push_str("------------ ------------- ------------- ------------- -------------\n");
    for (bin, spread) in depth
        .iter()
        .zip(&profile.by_depth)
        .take_while(|(bin, _)| bin.per_nm.is_some())
    {
        if let Some(values) = spread.values() {
            write!(out, "{:>12}", e_format(bin.lo_nm * ANGSTROM_PER_NM)).unwrap();
            for value in values {
                write!(out, " {:>13}", e_format(value * ANGSTROM_PER_NM)).unwrap();
            }
            out.push('\n');
        }
    }
    out
}

/// `IONIZ.txt`: the table of Table 9-14 (p. 9-26), the energy lost to the
/// target electrons by depth in eV per Å per ion, by ions and by recoils,
/// one row per depth bin. The chapter omits the header of this file, so the
/// two lines that open `RANGE.TXT` identify the run in its place. The energy
/// outside the grid has no row.
fn ioniz_txt(summary: &Summary, split: &[SplitBin]) -> String {
    let mut out = distribution_title(summary);
    out.push_str("===========================================================\n");
    writeln!(out, "Total Ions calculated = {}", summary.results.histories).unwrap();
    out.push_str("Ionization Units are >>>> eV / Angstrom / Ion <<<<\n");
    out.push_str("===============================================================\n");
    out.push_str(
        "  TARGET       IONIZ.       IONIZ.\n  DEPTH         by           by\n  (Ang)        IONS         RECOILS\n----------- ----------- -----------\n",
    );
    for (bin, per_nm) in split
        .iter()
        .filter_map(|bin| bin.per_nm.map(|per_nm| (bin, per_nm)))
    {
        writeln!(
            out,
            "{:>11} {:>11} {:>11}",
            e_format(bin.hi_nm * ANGSTROM_PER_NM),
            e_format(per_nm[0] / ANGSTROM_PER_NM),
            e_format(per_nm[1] / ANGSTROM_PER_NM)
        )
        .unwrap();
    }
    out
}

/// The ionization outside the depth grid, eV per ion: by ions and by
/// recoils, in the underflow and overflow rows of the split profile.
fn ionization_outside(split: &[SplitBin], histories: u64) -> (f64, f64) {
    let outside = |k: usize| {
        split
            .iter()
            .filter(|bin| bin.per_nm.is_none())
            .map(|bin| bin.ev[k])
            .sum::<f64>()
            / histories.max(1) as f64
    };
    (outside(0), outside(1))
}

/// `VACANCY.txt`: the table of Table 9-16 (p. 9-30), the primary knock-on
/// atoms of the beam and the vacancies of each target element by depth, in
/// vacancies per Å per ion, one row per depth bin at its deeper edge. The
/// defects outside the grid have no row. Unlike `IONIZ.txt`, the chapter
/// prints this file's header, and the export writes its lines: the totals
/// per ion of the summary, and the note on the second column.
fn vacancy_txt(summary: &Summary, by_element: &[DefectBin]) -> String {
    let beam = &summary.input.beam;
    let r = &summary.results;
    let cascade = &r.damage.cascade;
    let per_ion = |count: u64| plain(count as f64 / r.histories.max(1) as f64);
    let elements = target_species(summary);
    let mut out = distribution_title(summary);
    out.push_str("  Ion and Target VACANCY production\n");
    writeln!(
        out,
        " See file :  {} for calculation data",
        output::SUMMARY_FILE
    )
    .unwrap();
    writeln!(
        out,
        " Ion    = {:>2}   Energy = {:<4} keV",
        beam.ion,
        kev(beam)
    )
    .unwrap();
    out.push_str("===========================================\n");
    writeln!(out, " Total Ions calculated = {}", r.histories).unwrap();
    writeln!(
        out,
        " Total Target Vacancies     = {} /Ion",
        per_ion(cascade.vacancies)
    )
    .unwrap();
    writeln!(
        out,
        " Total Target Displacements = {} /Ion",
        per_ion(cascade.displacements)
    )
    .unwrap();
    writeln!(
        out,
        " Total Target Replacement Collisions = {} /Ion",
        per_ion(cascade.replacements)
    )
    .unwrap();
    out.push_str("!! NOTE : 2nd Column below is number of Primary Knock-Ons !!\n");
    out.push_str("  ( PKO are number of Target Atoms Recoiling from the Ion.)\n");
    out.push_str("==========================================================\n");
    out.push_str("  Table Units are  >>>> Vacancies / (Angstrom \u{2013} Ion)  <<<<\n");
    out.push_str("==========================================================\n");
    // Column k of the table, the depth, the knock-ons and then one per
    // element, occupies the eleven characters that start at 13 k.
    let mut titles = String::from("   DEPTH");
    centred(&mut titles, &beam.ion, 13, 11);
    for (k, (_, z)) in elements.iter().enumerate() {
        centred(&mut titles, elements::symbol(*z), 26 + 13 * k, 11);
    }
    writeln!(out, "{}", titles.trim_end()).unwrap();
    let mut titles = String::from("   (Ang.)");
    centred(&mut titles, "Knock-Ons", 13, 11);
    for k in 0..elements.len() {
        centred(&mut titles, "Vacancies", 26 + 13 * k, 11);
    }
    writeln!(out, "{}", titles.trim_end()).unwrap();
    out.push_str("-----------");
    for _ in 0..=elements.len() {
        out.push_str("  -----------");
    }
    out.push('\n');
    // The primary knock-ons, then the vacancies of each element.
    let knock_ons = 4 * elements.len();
    let mut columns = vec![knock_ons];
    columns.extend((0..elements.len()).map(|e| 4 * e + 1));
    for (bin, per_nm) in by_element
        .iter()
        .filter_map(|bin| bin.per_nm.as_ref().map(|per_nm| (bin, per_nm)))
    {
        write!(out, "{:>11}", e_format(bin.hi_nm * ANGSTROM_PER_NM)).unwrap();
        for column in &columns {
            // Per Å is per nm divided by ten.
            write!(out, "  {:>11}", e_format(per_nm[*column] / ANGSTROM_PER_NM)).unwrap();
        }
        out.push('\n');
    }
    out
}

/// The primary knock-on atoms and the vacancies outside the depth grid: the
/// underflow and overflow rows of the per-element defect profile, the
/// vacancies summed over the elements.
fn vacancies_outside(by_element: &[DefectBin], elements: usize) -> (u64, u64) {
    let outside = |column: usize| -> u64 {
        by_element
            .iter()
            .filter(|bin| bin.per_nm.is_none())
            .map(|bin| bin.counts[column])
            .sum()
    };
    (
        outside(4 * elements),
        (0..elements).map(|e| outside(4 * e + 1)).sum(),
    )
}

/// `RANGE.TXT`: the header of Table 9-3 and the table of Table 9-4 with the
/// ion column only (pp. 9-11 and 9-12).
fn range_txt(summary: &Summary, depth: &[DepthBin], moments: &str) -> Result<String> {
    let beam = &summary.input.beam;
    let r = &summary.results;
    let mut out = distribution_title(summary);
    out.push_str("==================================================\n");
    out.push_str("      ION Distributions\n");
    writeln!(
        out,
        "See file :  {}   for details of calculation",
        output::SUMMARY_FILE
    )
    .unwrap();
    writeln!(
        out,
        " Ion    = {:>2}   Energy = {:<4} keV",
        beam.ion,
        kev(beam)
    )
    .unwrap();
    out.push_str("============= TARGET MATERIAL ======================================\n");
    if summary.input.target.is_layer_stack() {
        for (i, layer) in summary.physics.target.iter().enumerate() {
            target_material(&mut out, i + 1, layer)?;
        }
    } else {
        writeln!(
            out,
            "Solid regions: see {} in summary.json",
            summary.input.target.region_key()
        )
        .unwrap();
    }
    out.push_str("====================================================================\n");
    writeln!(out, " Total Ions calculated = {}", r.histories).unwrap();
    let d = r.range.depth.as_ref();
    out.push_str(moments);
    out.push_str("====================================================================\n");
    writeln!(
        out,
        " Transmitted Ions = {};  Backscattered Ions = {}",
        r.primaries.transmitted, r.primaries.backscattered
    )
    .unwrap();
    out.push_str(" (These are not included in Skewness and Kurtosis below.)\n");
    writeln!(
        out,
        " Range Skewness = {:>8}  = [Σ(X-Rp)^3]/[N*Straggle^3]",
        d.map_or(String::new(), |m| format!("{:.4}", m.skewness))
    )
    .unwrap();
    writeln!(
        out,
        " Range Kurtosis = {:>8}  = [Σ(X-Rp)^4]/[N*Straggle^4]",
        d.map_or(String::new(), |m| format!("{:.4}", m.kurtosis))
    )
    .unwrap();
    out.push_str("================================================================\n");
    out.push_str("  Table Distribution Units are >>>  Atoms / Angstrom / Ion  <<<\n");
    out.push_str("================================================================\n");
    let mut titles = String::from("   DEPTH");
    centred(&mut titles, &beam.ion, 13, 10);
    writeln!(out, "{}", titles.trim_end()).unwrap();
    let mut titles = String::from("   (Ang.)");
    centred(&mut titles, "Ions", 13, 10);
    writeln!(out, "{}", titles.trim_end()).unwrap();
    out.push_str("-----------  ----------\n");
    for bin in depth {
        if let Some(per_nm) = bin.per_nm {
            writeln!(
                out,
                "{:>11}  {:>10}",
                e_format(bin.lo_nm * ANGSTROM_PER_NM),
                e_format(per_nm / ANGSTROM_PER_NM)
            )
            .unwrap();
        }
    }
    Ok(out)
}

/// The target of the chapter's calculation line (Table 9-9, p. 9-19): the
/// layers joined by `+` and the total depth in Å, with `+ substrate` when the
/// last layer is semi-infinite (the chapter's targets are always finite).
fn calc_target(summary: &Summary) -> String {
    let layers = &summary.physics.target;
    if !summary.input.target.is_layer_stack() {
        let front = layers.iter().map(|layer| layer.front_nm).reduce(f64::min);
        let back = layers
            .iter()
            .filter_map(|layer| layer.back_nm)
            .reduce(f64::max);
        return match (front, back) {
            (Some(front), Some(back)) => format!(
                "solid target( {} A )",
                e_format((back - front) * ANGSTROM_PER_NM)
            ),
            _ => "solid target".to_string(),
        };
    }
    let finite_nm: f64 = layers
        .iter()
        .filter_map(|l| l.back_nm.map(|back| back - l.front_nm))
        .sum();
    let substrate = layers.iter().any(|l| l.back_nm.is_none());
    let depth = if substrate {
        format!("{} A + substrate", e_format(finite_nm * ANGSTROM_PER_NM))
    } else {
        format!("{} A", e_format(finite_nm * ANGSTROM_PER_NM))
    };
    format!("{}( {depth} )", layer_names(layers, "+"))
}

/// A kinetics file in the layout of Table 9-9 (p. 9-19): the banner, the two
/// column-title lines, then one row per particle.
fn kinetics_txt(
    summary: &Summary,
    beam_z: u8,
    letter: char,
    file: &str,
    title: &str,
    rows: &[&Ion],
) -> String {
    let beam = &summary.input.beam;
    let version = format!(
        "{} {} ({})",
        summary.software.name, summary.software.version, summary.software.git_describe
    );
    let mut out = String::new();
    writeln!(out, "{}", banner(&version)).unwrap();
    out.push_str("==========================================================================\n");
    writeln!(out, "= {:<71}=", format!("{file} : File of {title}")).unwrap();
    for column in KINETICS_COLUMNS {
        writeln!(out, "= {column:<71}=").unwrap();
    }
    writeln!(
        out,
        "= {:<71}=",
        format!(
            "lindhard Calc.=  {}({} keV) ==> {}",
            beam.ion,
            kev(beam),
            calc_target(summary)
        )
    )
    .unwrap();
    let head = Line(String::new())
        .right("Ion", 6)
        .right("Atom", 11)
        .right("Energy", 22)
        .right("Depth", 34)
        .centre("Lateral-Position", 35, 61)
        .centre("Atom Direction", 61, 85)
        .finish();
    writeln!(out, "{}", head.trim_end()).unwrap();
    let head = Line(String::new())
        .right("Numb", 6)
        .right("Numb", 11)
        .right("(eV)", 22)
        .right("X(A)", 34)
        .right("Y(A)", 47)
        .right("Z(A)", 60)
        .right("Cos(X)", 68)
        .right("Cos(Y)", 76)
        .right("Cos(Z)", 84)
        .finish();
    writeln!(out, "{}", head.trim_end()).unwrap();
    for ion in rows {
        let [x, y, z] = ion.pos_nm;
        let [cx, cy, cz] = ion.dir;
        writeln!(
            out,
            "{letter} {:>5} {:>3} {:>11} {:>11} {:>12} {:>12} {:>7} {:>7} {:>7}",
            ion.index + 1,
            beam_z,
            e_format(ion.energy_ev),
            e_format(x * ANGSTROM_PER_NM),
            e_format(y * ANGSTROM_PER_NM),
            e_format(z * ANGSTROM_PER_NM),
            cosine(cx),
            cosine(cy),
            cosine(cz)
        )
        .unwrap();
    }
    out
}

/// What the export left out and why.
fn note(
    summary: &Summary,
    depth: &[DepthBin],
    ions: Option<&[Ion]>,
    split: Option<&[SplitBin]>,
    by_element: Option<&[DefectBin]>,
) -> Vec<String> {
    let r = &summary.results;
    let mut note = Vec::new();
    match by_element {
        Some(by_element) => {
            let (knock_ons, vacancies) =
                vacancies_outside(by_element, target_species(summary).len());
            if knock_ons + vacancies > 0 {
                note.push(format!(
                    "{VACANCY_FILE}: {knock_ons} primary knock-on atoms and {vacancies} vacancies \
                     lie outside the depth grid (the underflow and overflow rows of `{}`) and \
                     are in no row",
                    summary
                        .files
                        .damage_by_element
                        .as_deref()
                        .unwrap_or_default()
                ));
            }
        }
        None => note.push(format!(
            "{VACANCY_FILE}: not written; the run has no `damage_by_element_profile.csv`, so \
             vacancies are not recorded per element and primary knock-ons are not counted by \
             depth"
        )),
    }
    match split {
        Some(split) => {
            let (ions, recoils) = ionization_outside(split, r.histories);
            if ions > 0.0 || recoils > 0.0 {
                note.push(format!(
                    "{IONIZ_FILE}: ionization of {} eV per ion by ions and {} eV per ion by \
                     recoils lies outside the depth grid (the underflow and overflow rows of \
                     `{}`) and is in no row",
                    e_format(ions),
                    e_format(recoils),
                    summary
                        .files
                        .energy_split_profile
                        .as_deref()
                        .unwrap_or_default()
                ));
            }
        }
        None => note.push(format!(
            "{IONIZ_FILE}: not written; the run has no `energy_split_profile.csv`, so the \
             electronic loss of ions and of recoils is not recorded apart"
        )),
    }
    note.push(format!(
        "{PHONON_FILE}: not written; the lattice energy of the run is not the chapter's phonon \
         energy (docs/srim-export-format.md)"
    ));
    note.push(format!(
        "{SPUTTER_FILE}: not written; sputtered atoms are tallied as spectra \
         (`escape_spectra.csv`), not one line per atom"
    ));
    note.push(format!(
        "{RANGE_FILE}: the recoil-atom columns are left out; the run has no depth profile \
         of target atoms at rest"
    ));
    if !summary.input.target.is_layer_stack() {
        note.push(format!("{RANGE_FILE}: layer stack details are omitted for a solid target; region bounds are in summary.json"));
    }
    if summary.beam_axis_nm().is_none() {
        note.push(format!("{LATERAL_FILE}: not written; {RANGE_FILE}: the lateral and radial ranges and their straggling are blank because the run does not record its beam axis (`results.range.beam_axis_nm`) and its target is not a layer stack, so they could be offset; run it again"));
    } else if ions.is_none() {
        if r.range.radial.is_none() {
            note.push(format!("{RANGE_FILE}: radial range and straggling are blank because the run has neither radial moments nor per-ion coordinates"));
        }
        note.push(format!("{LATERAL_FILE}: not written; {RANGE_FILE}: `Ion Lateral Range` and its straggling are blank because the run has no per-ion coordinates"));
    } else {
        if depth
            .iter()
            .any(|bin| bin.per_nm.is_some() && bin.stopped == 0)
        {
            note.push(format!("{LATERAL_FILE}: finite bins without a stopped primary have no defined spread and are omitted"));
        }
        if r.range.stopped == 0 {
            note.push(format!(
                "{RANGE_FILE}, {LATERAL_FILE}: overall ranges are blank because no primary stopped"
            ));
        }
    }
    let beyond: u64 = depth
        .iter()
        .filter(|b| b.per_nm.is_none())
        .map(|b| b.stopped)
        .sum();
    if beyond > 0 {
        note.push(format!(
            "{}: {beyond} stopped primaries lie beyond the depth grid (the overflow \
             row of `depth_profile.csv`) and are in no row",
            if ions.is_some() {
                "RANGE.TXT, LATERAL.txt"
            } else {
                RANGE_FILE
            }
        ));
    }
    match ions {
        None => note.push(format!(
            "{BACKSCAT_FILE}, {TRANSMIT_FILE}: not written; the run has no `ions.csv` \
             (`tally.per_ion = false`), so no per-particle final state was recorded"
        )),
        Some(ions) => {
            let lateral = ions.iter().filter(|i| i.fate == Fate::Lateral).count();
            if lateral > 0 {
                note.push(format!(
                    "{BACKSCAT_FILE}, {TRANSMIT_FILE}: {lateral} beam particles left through a \
                     lateral face (`ions.csv` fate `lateral`) and are in neither file"
                ));
            }
            if r.recoils.transmitted > 0 {
                note.push(format!(
                    "{TRANSMIT_FILE}: {} target atoms left through the back face \
                     (`results.recoils.transmitted`) and are not recorded per atom; the file \
                     holds beam particles only",
                    r.recoils.transmitted
                ));
            }
        }
    }
    note
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A run made up by hand: B at 5 keV into 10 nm of SiO2 on silicon, every
    /// number chosen to be easy to check. Invented for these tests; no SRIM
    /// output was used.
    const SUMMARY: &str = r#"{
  "format": {"name": "lindhard-summary", "version": 1},
  "software": {"name": "lindhard", "version": "0.0.1", "git_describe": "v0.0.1-134-g11fd0d45"},
  "input": {"beam": {"ion": "B", "energy_ev": 5000.0, "tilt_deg": 7.0, "azimuth_deg": 0.0},
            "target": {"layers": [{"material": "SiO2", "thickness_nm": 10.0}], "substrate": "Si"}, "tally": {"depth_bin_nm": 10.0, "depth_bins": 3}},
  "physics": {"models": [], "target": [
    {"index": 0, "source": "SiO2", "front_nm": 0.0, "back_nm": 10.0,
     "atom_density_per_cm3": 6.615203804071035e22,
     "material": {"name": "SiO2", "density_g_cm3": 2.2, "elements": [
       {"symbol": "Si", "atom_fraction": 0.3333333333333333, "e_d_ev": 15.0},
       {"symbol": "O", "atom_fraction": 0.6666666666666666, "e_d_ev": 20.0}]}},
    {"index": 1, "source": "Si", "front_nm": 10.0, "back_nm": null,
     "atom_density_per_cm3": 4.9939703863414624e22,
     "material": {"name": "Si", "density_g_cm3": 2.329,
       "elements": [{"symbol": "Si", "atom_fraction": 1.0, "e_d_ev": 15.0}]}}
  ]},
  "results": {
    "histories": 6,
    "primaries": {"stopped": 2, "backscattered": 2, "transmitted": 1},
    "recoils": {"displaced": 0, "sputtered": 3, "transmitted": 2},
    "energy_budget_ev_per_ion": {"incident": 30.0, "electronic_nonlocal": 14.0,
                                 "electronic_local": 0.0, "lattice": 9.0, "rest": 0.0},
    "range": {"stopped": 2,
      "depth": {"n": 2, "mean_nm": 38.27258479550196, "std_dev_nm": 13.234251121507443,
                "skewness": 0.41676958728456287, "kurtosis": 3.032025043133684},
      "radial": {"n": 2, "mean_nm": 13.013406964457404, "std_dev_nm": 7.505481858914651,
                 "skewness": 0.8782337463214497, "kurtosis": 3.778191497776325}},
    "damage": {"cascade": {"displacements": 30, "replacements": 12, "vacancies": 18,
                           "interstitials": 6},
               "nrt": {"pka_count": 12}},
    "escapes": {"species": [{"species": 0, "z": 5, "symbol": "B", "beam": true},
                            {"species": 1, "z": 14, "symbol": "Si", "beam": false},
                            {"species": 2, "z": 8, "symbol": "O", "beam": false}]}
  },
  "files": {"depth_profile": "depth_profile.csv", "ions": "ions.csv",
            "damage_by_element": "damage_by_element_profile.csv"}
}"#;

    const DEPTH: &str = concat!(
        "depth_lo_nm,depth_hi_nm,stopped_primaries,fraction_per_nm\n",
        "0.0,10.0,1,0.025\n",
        "10.0,20.0,1,0.00125\n",
        "20.0,inf,0,\n",
    );

    const IONS: &str = concat!(
        "index,fate,x_nm,y_nm,z_nm,energy_ev,dir_x,dir_y,dir_z,layer\n",
        "0,stopped,5.0,1.0,2.0,3.0,0.1,0.2,0.3,1\n",
        "1,backscattered,0.0,6.862019473671732,-3.180099781745736,32.7553454892334,-0.8011145009239917,0.35489422902950557,-0.48193945948724337,0\n",
        "2,transmitted,10.0,-0.15807329254629848,-2.01664375823409,2836.08559302985,0.8556849661808028,0.49036987912545116,-0.16534999334335865,0\n",
        "3,backscattered,-1.0e-7,0.25,0.0,1562.5,0.0,-1.0,0.0,0\n",
        "4,lateral,1.0,2.0,3.0,10.0,0.0,1.0,0.0,0\n",
        "5,stopped,15.0,-2.0,0.5,4.0,0.0,0.0,1.0,1\n",
    );

    /// `RANGE.TXT` of the fixture run: the header of Table 9-3 and the table
    /// of Table 9-4 (pp. 9-11 and 9-12) with the ion column only.
    const RANGE: &str = concat!(
        "====== B into SiO2/Si =======\n",
        "lindhard 0.0.1 (v0.0.1-134-g11fd0d45)\n",
        "==================================================\n",
        "      ION Distributions\n",
        "See file :  summary.json   for details of calculation\n",
        " Ion    =  B   Energy = 5    keV\n",
        "============= TARGET MATERIAL ======================================\n",
        "Layer  1 : SiO2\n",
        "Layer Width=.10000E+03A  Layer #1- Density=6.615E22 atoms/cm3 = 2.2 g/cm3\n",
        "  Layer # 1- Si = 33.3 Atomic Percent = 46.7 Mass Percent\n",
        "  Layer # 1-  O = 66.7 Atomic Percent = 53.3 Mass Percent\n",
        "Layer  2 : Si\n",
        "Layer Width=substrate  Layer #2- Density=4.994E22 atoms/cm3 = 2.329 g/cm3\n",
        "  Layer # 2- Si = 100  Atomic Percent = 100  Mass Percent\n",
        "====================================================================\n",
        " Total Ions calculated = 6\n",
        " Ion Average Range =    382.73 A   Straggling =    132.34 A\n",
        " Ion Lateral Range =     15.00 A   Straggling =     13.81 A\n",
        " Ion Radial  Range =    130.13 A   Straggling =     75.05 A\n",
        "====================================================================\n",
        " Transmitted Ions = 1;  Backscattered Ions = 2\n",
        " (These are not included in Skewness and Kurtosis below.)\n",
        " Range Skewness =   0.4168  = [Σ(X-Rp)^3]/[N*Straggle^3]\n",
        " Range Kurtosis =   3.0320  = [Σ(X-Rp)^4]/[N*Straggle^4]\n",
        "================================================================\n",
        "  Table Distribution Units are >>>  Atoms / Angstrom / Ion  <<<\n",
        "================================================================\n",
        "   DEPTH          B\n",
        "   (Ang.)       Ions\n",
        "-----------  ----------\n",
        " .00000E+00  .25000E-02\n",
        " .10000E+03  .12500E-03\n",
    );

    /// `energy_split_profile.csv` of the fixture run, written by hand: the
    /// electronic and the lattice energy of ions and of recoils on the
    /// three-bin grid, then the underflow and the overflow row.
    const SPLIT: &str = concat!(
        "depth_lo_nm,depth_hi_nm,electronic_by_ions_ev,electronic_by_recoils_ev,\
         lattice_by_ions_ev,lattice_by_recoils_ev,electronic_by_ions_ev_per_ion_per_nm,\
         electronic_by_recoils_ev_per_ion_per_nm,lattice_by_ions_ev_per_ion_per_nm,\
         lattice_by_recoils_ev_per_ion_per_nm\n",
        "0.0,10.0,30.0,12.0,3.0,6.0,0.5,0.2,0.05,0.1\n",
        "10.0,20.0,12.0,12.0,6.0,24.0,0.2,0.2,0.1,0.4\n",
        "20.0,30.0,6.0,6.0,3.0,9.0,0.1,0.1,0.05,0.15\n",
        "-inf,0.0,0.0,0.0,0.0,0.0,,,,\n",
        "30.0,inf,6.0,0.0,0.0,3.0,,,,\n",
    );

    /// `IONIZ.txt` of the fixture run: the table of Table 9-14 (p. 9-26).
    /// The chapter omits the file's header; the two lines that open
    /// `RANGE.TXT` stand in. Per Å is per nm divided by ten.
    const IONIZ: &str = concat!(
        "====== B into SiO2/Si =======\n",
        "lindhard 0.0.1 (v0.0.1-134-g11fd0d45)\n",
        "===========================================================\n",
        "Total Ions calculated = 6\n",
        "Ionization Units are >>>> eV / Angstrom / Ion <<<<\n",
        "===============================================================\n",
        "  TARGET       IONIZ.       IONIZ.\n",
        "  DEPTH         by           by\n",
        "  (Ang)        IONS         RECOILS\n",
        "----------- ----------- -----------\n",
        " .10000E+03  .50000E-01  .20000E-01\n",
        " .20000E+03  .20000E-01  .20000E-01\n",
        " .30000E+03  .10000E-01  .10000E-01\n",
    );

    /// `damage_by_element_profile.csv` of the fixture run, written by hand:
    /// the defects of Si and of O on the three-bin grid, the primary
    /// knock-ons, then the underflow and the overflow row. The densities are
    /// the counts over six ions and 10 nm bins.
    const BY_ELEMENT: &str = concat!(
        "depth_lo_nm,depth_hi_nm,displacements_1_Si,vacancies_1_Si,interstitials_1_Si,",
        "replacements_1_Si,displacements_2_O,vacancies_2_O,interstitials_2_O,replacements_2_O,",
        "primary_knock_ons,displacements_1_Si_per_ion_per_nm,vacancies_1_Si_per_ion_per_nm,",
        "interstitials_1_Si_per_ion_per_nm,replacements_1_Si_per_ion_per_nm,",
        "displacements_2_O_per_ion_per_nm,vacancies_2_O_per_ion_per_nm,",
        "interstitials_2_O_per_ion_per_nm,replacements_2_O_per_ion_per_nm,",
        "primary_knock_ons_per_ion_per_nm\n",
        "0.0,10.0,12,6,3,6,6,6,0,0,6,0.2,0.1,0.05,0.1,0.1,0.1,0.0,0.0,0.1\n",
        "10.0,20.0,6,3,3,3,3,0,0,3,3,0.1,0.05,0.05,0.05,0.05,0.0,0.0,0.05,0.05\n",
        "20.0,30.0,0,0,0,0,0,0,0,0,0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0\n",
        "-inf,0.0,0,0,0,0,0,0,0,0,0,,,,,,,,,\n",
        "30.0,inf,3,3,0,0,0,0,0,0,3,,,,,,,,,\n",
    );

    /// `VACANCY.txt` of the fixture run: the header and the table of
    /// Table 9-16 (p. 9-30). Per Å is per nm divided by ten.
    const VACANCY: &str = concat!(
        "====== B into SiO2/Si =======\n",
        "lindhard 0.0.1 (v0.0.1-134-g11fd0d45)\n",
        "  Ion and Target VACANCY production\n",
        " See file :  summary.json for calculation data\n",
        " Ion    =  B   Energy = 5    keV\n",
        "===========================================\n",
        " Total Ions calculated = 6\n",
        " Total Target Vacancies     = 3 /Ion\n",
        " Total Target Displacements = 5 /Ion\n",
        " Total Target Replacement Collisions = 2 /Ion\n",
        "!! NOTE : 2nd Column below is number of Primary Knock-Ons !!\n",
        "  ( PKO are number of Target Atoms Recoiling from the Ion.)\n",
        "==========================================================\n",
        "  Table Units are  >>>> Vacancies / (Angstrom \u{2013} Ion)  <<<<\n",
        "==========================================================\n",
        "   DEPTH          B            Si           O\n",
        "   (Ang.)     Knock-Ons    Vacancies    Vacancies\n",
        "-----------  -----------  -----------  -----------\n",
        " .10000E+03   .10000E-01   .10000E-01   .10000E-01\n",
        " .20000E+03   .50000E-02   .50000E-02   .00000E+00\n",
        " .30000E+03   .00000E+00   .00000E+00   .00000E+00\n",
    );

    /// The first two lines of a kinetics file, in the layout of Table 9-9
    /// (p. 9-19).
    const KINETICS_OPEN: &str = concat!(
        "================= lindhard 0.0.1 (v0.0.1-134-g11fd0d45) ==================\n",
        "==========================================================================\n",
    );

    /// The lines every kinetics file shares after its title line.
    const KINETICS_REST: &str = concat!(
        "= This file tabulates the kinetics of ions or atoms leaving the target.  =\n",
        "= Column #1: S= Sputtered Atom, B= Backscattered Ion, T= Transmitted Ion.=\n",
        "= Col.#2: Ion Number, Col.#3: Z of atom leaving, Col.#4: Atom energy (eV)=\n",
        "= Col.#5-7: Last location:  X= Depth into target, Y,Z= Transverse axes.  =\n",
        "=  Col.#8-10: Cosines of final trajectory.                               =\n",
        "= lindhard Calc.=  B(5 keV) ==> SiO2+Si( .10000E+03 A + substrate )      =\n",
        "   Ion Atom     Energy       Depth      Lateral-Position          Atom Direction\n",
        "  Numb Numb       (eV)        X(A)         Y(A)         Z(A)  Cos(X)  Cos(Y)  Cos(Z)\n",
    );

    /// A complete kinetics file: the opening, its title line, the shared
    /// lines, then the rows.
    fn kinetics_text(title: &str, rows: &str) -> String {
        format!("{KINETICS_OPEN}{title}\n{KINETICS_REST}{rows}")
    }

    fn summary() -> Summary {
        serde_json::from_str(SUMMARY).expect("the fixture parses")
    }

    fn depth() -> Vec<DepthBin> {
        parse_depth(DEPTH, "depth_profile.csv", &summary().input.tally).expect("the fixture parses")
    }

    fn ions() -> Vec<Ion> {
        parse_ions(IONS, "ions.csv").expect("the fixture parses")
    }

    fn rows(ions: &[Ion], fate: Fate) -> Vec<&Ion> {
        ions.iter().filter(|i| i.fate == fate).collect()
    }

    fn split() -> Vec<SplitBin> {
        parse_energy_split(SPLIT, "energy_split_profile.csv", &summary())
            .expect("the fixture parses")
    }

    fn by_element() -> Vec<DefectBin> {
        parse_damage_by_element(BY_ELEMENT, "damage_by_element_profile.csv", &summary())
            .expect("the fixture parses")
    }

    #[test]
    fn vacancy_txt_matches_the_hand_written_fixture() {
        let s = summary();
        check_damage_by_element(Path::new("/never/written"), &s, &by_element()).unwrap();
        assert_eq!(vacancy_txt(&s, &by_element()), VACANCY);
    }

    #[test]
    fn by_element_profile_is_checked_against_the_grid_and_the_summary() {
        let run = summary();
        for (bad, complaint) in [
            (
                BY_ELEMENT.replace("0.0,10.0,12,6", "0.0,11.0,12,6"),
                "depth edges",
            ),
            // A missing bin shows at the row that follows the bins.
            (
                BY_ELEMENT.replace(
                    "20.0,30.0,0,0,0,0,0,0,0,0,0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0\n",
                    "",
                ),
                "follow the depth bins",
            ),
            (BY_ELEMENT.replace("30.0,inf,", "30.0,-inf,"), "upper edge"),
        ] {
            let e = parse_damage_by_element(&bad, "by element", &run)
                .unwrap_err()
                .to_string();
            assert!(e.contains(complaint), "{complaint}: {e}");
        }
        // The second row with one density made inconsistent with its count.
        let mut lines: Vec<&str> = BY_ELEMENT.lines().collect();
        lines[2] = "10.0,20.0,6,3,3,3,3,0,0,3,3,0.1,0.05,0.05,0.05,0.05,0.0,0.0,0.05,0.2";
        let e = parse_damage_by_element(&lines.join("\n"), "by element", &run)
            .unwrap_err()
            .to_string();
        assert!(e.contains("line 3: density 0.2 in column 20"), "{e}");
        // A header of another run: other elements, or another order.
        let other = BY_ELEMENT.replace("displacements_2_O", "displacements_2_N");
        let e = parse_damage_by_element(&other, "by element", &run)
            .unwrap_err()
            .to_string();
        assert!(
            e.contains("not the per-element defect profile of this run"),
            "{e}"
        );
        // The columns swapped between the two elements.
        let mut json: serde_json::Value = serde_json::from_str(SUMMARY).unwrap();
        json["results"]["escapes"]["species"] = serde_json::json!([
            {"species": 0, "z": 5, "beam": true},
            {"species": 1, "z": 8, "beam": false},
            {"species": 2, "z": 14, "beam": false}]);
        let swapped: Summary = serde_json::from_value(json).unwrap();
        assert!(parse_damage_by_element(BY_ELEMENT, "by element", &swapped).is_err());
        // Fewer fields in a row.
        let short = BY_ELEMENT.replacen("0.0,10.0,12,6,3,6", "0.0,10.0,12,6,3", 1);
        let e = parse_damage_by_element(&short, "by element", &run)
            .unwrap_err()
            .to_string();
        assert!(e.contains("comma-separated fields"), "{e}");

        // A profile of another run: its totals are not the summary's.
        for (key, value, complaint) in [
            ("vacancies", 17, "holds 18 vacancies, the summary says 17"),
            (
                "displacements",
                31,
                "holds 30 displacements, the summary says 31",
            ),
            (
                "pka_count",
                11,
                "holds 12 primary knock-on atoms, the summary says 11",
            ),
        ] {
            let mut json: serde_json::Value = serde_json::from_str(SUMMARY).unwrap();
            if key == "pka_count" {
                json["results"]["damage"]["nrt"]["pka_count"] = serde_json::json!(value);
            } else {
                json["results"]["damage"]["cascade"][key] = serde_json::json!(value);
            }
            let other: Summary = serde_json::from_value(json).unwrap();
            let e = check_damage_by_element(Path::new("/never/written"), &other, &by_element())
                .unwrap_err()
                .to_string();
            assert!(e.contains(complaint), "{e}");
            assert!(e.contains("damage_by_element_profile.csv"), "{e}");
        }
    }

    #[test]
    fn note_names_the_defects_outside_the_depth_grid() {
        let s = summary();
        let with = note(
            &s,
            &depth(),
            Some(&ions()),
            Some(&split()),
            Some(&by_element()),
        );
        assert!(
            with.iter().any(|item| item.contains(
                "VACANCY.txt: 3 primary knock-on atoms and 3 vacancies lie outside the depth grid \
             (the underflow and overflow rows of `damage_by_element_profile.csv`)"
            )),
            "{with:?}"
        );
        // Nothing outside the grid: no note about it.
        let inside: Vec<_> = by_element()
            .into_iter()
            .map(|mut b| {
                if b.per_nm.is_none() {
                    b.counts.iter_mut().for_each(|c| *c = 0);
                }
                b
            })
            .collect();
        assert!(!note(&s, &depth(), None, None, Some(&inside))
            .iter()
            .any(|item| item.contains("outside the depth grid")));
    }

    #[test]
    fn range_txt_matches_the_hand_written_fixture() {
        assert_eq!(
            range_txt(
                &summary(),
                &depth(),
                &range_moments(
                    &summary(),
                    Some(&LateralProfile::from_ions(&ions(), &depth(), [0.0; 2]).all)
                )
            )
            .unwrap(),
            RANGE
        );
    }

    #[test]
    fn lateral_txt_matches_the_hand_written_fixture() {
        // Two stops in the first bin, one on a lower edge, an empty bin
        // and an overflow stop. Escaping ions contribute to neither mean.
        let csv = concat!(
            "index,fate,x_nm,y_nm,z_nm,energy_ev,dir_x,dir_y,dir_z,layer\n",
            "0,stopped,1,-3,4,0,0,0,1,0\n",
            "1,stopped,2,0,0,0,0,0,1,0\n",
            "2,stopped,10,0,-2,0,0,0,1,0\n",
            "3,stopped,35,5,0,0,0,0,1,0\n",
            "4,backscattered,0,100,100,1,-1,0,0,0\n",
        );
        let d = parse_depth(
            "depth_lo_nm,depth_hi_nm,stopped_primaries,fraction_per_nm\n0,10,2,0.04\n10,20,1,0.02\n20,30,0,0\n30,inf,1,\n",
            "depth", &DepthGrid { depth_bins: 4, depth_bin_nm: 10.0 },
        ).unwrap();
        let profile = LateralProfile::from_ions(&parse_ions(csv, "ions").unwrap(), &d, [0.0; 2]);
        let mut s = summary();
        s.results.range.radial = None; // recover the radial moments from the coordinates
        let moments = range_moments(&s, Some(&profile.all));
        assert_eq!(
            lateral_txt(&s, &d, &profile, &moments),
            concat!(
                "====== B into SiO2/Si =======\n",
                "lindhard 0.0.1 (v0.0.1-134-g11fd0d45)\n",
                "=====================================\n",
                "       LATERAL SPREAD OF IONS\n",
                "====================================================================\n",
                " Ion Average Range =    382.73 A   Straggling =    132.34 A\n",
                " Ion Lateral Range =     20.00 A   Straggling =     22.08 A\n",
                " Ion Radial  Range =     30.00 A   Straggling =     21.21 A\n",
                "====================================================================\n",
                "                LATERAL     Projected      LATERAL        Radial\n",
                "  TARGET       PROJ.RANGE   Straggling      RADIAL      Straggling\n",
                "  DEPTH (A)   (Angstroms)   (Angstroms)   (Angstroms)   (Angstroms)\n",
                "------------ ------------- ------------- ------------- -------------\n",
                "  .00000E+00    .15000E+02    .24749E+02    .25000E+02    .25000E+02\n",
                "  .10000E+03    .00000E+00    .10000E+02    .20000E+02    .00000E+00\n",
            )
        );
    }

    #[test]
    fn backscat_txt_matches_the_hand_written_fixture() {
        let ions = ions();
        let backscat = kinetics_txt(
            &summary(),
            5,
            'B',
            BACKSCAT_FILE,
            "Backscattered Ions",
            &rows(&ions, Fate::Backscattered),
        );
        let expected = kinetics_text(
            "= BACKSCAT.txt : File of Backscattered Ions                              =",
            concat!(
                "B     2   5  .32755E+02  .00000E+00   .68620E+02  -.31801E+02  -.8011   .3549  -.4819\n",
                "B     4   5  .15625E+04 -.10000E-05   .25000E+01   .00000E+00   .0000 -1.0000   .0000\n",
            ),
        );
        assert_eq!(backscat, expected);
    }

    #[test]
    fn transmit_txt_is_the_same_layout_with_t_rows() {
        let ions = ions();
        let transmit = kinetics_txt(
            &summary(),
            5,
            'T',
            TRANSMIT_FILE,
            "Transmitted Ions",
            &rows(&ions, Fate::Transmitted),
        );
        let expected = kinetics_text(
            "= TRANSMIT.txt : File of Transmitted Ions                                =",
            "T     3   5  .28361E+04  .10000E+03  -.15807E+01  -.20166E+02   .8557   .4904  -.1653\n",
        );
        assert_eq!(transmit, expected);
    }

    #[test]
    fn kinetics_txt_without_rows_keeps_the_titles() {
        let text = kinetics_txt(&summary(), 5, 'B', BACKSCAT_FILE, "Backscattered Ions", &[]);
        assert_eq!(
            text,
            kinetics_text(
                "= BACKSCAT.txt : File of Backscattered Ions                              =",
                ""
            )
        );
    }

    #[test]
    fn kinetics_rows_keep_the_ion_number_separate_at_six_digits() {
        let mut ions = ions();
        for (letter, fate) in [('B', Fate::Backscattered), ('T', Fate::Transmitted)] {
            for number in [99_999, 100_000] {
                ions[0].index = number - 1;
                ions[0].fate = fate;
                let text = kinetics_txt(&summary(), 5, letter, "test", "ions", &[&ions[0]]);
                let fields: Vec<_> = text.lines().last().unwrap().split_whitespace().collect();
                assert_eq!(fields.len(), 10);
                assert_eq!(fields[0], letter.to_string());
                assert_eq!(fields[1], number.to_string());
            }
        }
    }

    #[test]
    fn ioniz_txt_matches_the_hand_written_fixture() {
        assert_eq!(ioniz_txt(&summary(), &split()), IONIZ);
    }

    #[test]
    fn note_names_every_file_and_value_left_out() {
        let s = summary();
        let d = depth();
        let sp = split();
        let with = note(&s, &d, Some(&ions()), Some(&sp), Some(&by_element()));
        let named = |file: &str| with.iter().any(|item| item.contains(file));
        for file in [
            VACANCY_FILE,
            PHONON_FILE,
            SPUTTER_FILE,
            RANGE_FILE,
            TRANSMIT_FILE,
        ] {
            assert!(named(file), "{file} is not named: {with:?}");
        }
        let omitted = |note: &[String], file: &str| {
            note.iter()
                .any(|item| item.contains(file) && item.contains("not written"))
        };
        assert!(!omitted(&with, LATERAL_FILE) && !omitted(&with, VACANCY_FILE));
        assert!(
            !omitted(&with, IONIZ_FILE),
            "a run with the split profile writes IONIZ.txt: {with:?}"
        );
        assert!(omitted(&with, PHONON_FILE) && omitted(&with, SPUTTER_FILE));
        // The ionization outside the grid is in no row, and the note says so.
        assert!(with.iter().any(|item| item.contains(
            "IONIZ.txt: ionization of .10000E+01 eV per ion by ions and .00000E+00 eV per ion \
             by recoils lies outside the depth grid"
        )));
        // A run made before the split was recorded leaves the file out, and
        // so does one made before the defects were tallied per element.
        let without = note(&s, &d, None, None, None);
        assert!(omitted(&without, IONIZ_FILE));
        assert!(without
            .iter()
            .any(|item| item.contains("energy_split_profile.csv")));
        assert!(omitted(&without, VACANCY_FILE));
        assert!(without
            .iter()
            .any(|item| item.contains("damage_by_element_profile.csv")));
        // Nothing outside the grid: no note about it.
        let inside: Vec<_> = sp
            .iter()
            .map(|b| SplitBin {
                ev: b.ev.map(|_| 0.0),
                ..*b
            })
            .collect();
        assert!(!note(&s, &d, None, Some(&inside), None)
            .iter()
            .any(|item| item.contains("outside the depth grid")));
        assert!(
            !omitted(&with, BACKSCAT_FILE),
            "a written file is in the note: {with:?}"
        );
        assert!(with
            .iter()
            .any(|item| item.contains("2 target atoms left through the back face")));
        assert!(with
            .iter()
            .any(|item| item.contains("1 beam particles left through a lateral face")));

        let without = note(&s, &d, None, None, None);
        assert!(without
            .iter()
            .any(|item| item.contains(BACKSCAT_FILE) && item.contains(TRANSMIT_FILE)));
        assert!(without
            .iter()
            .any(|item| item.contains("LATERAL.txt: not written")));
    }

    #[test]
    fn note_names_the_stopped_primaries_beyond_the_depth_grid() {
        let mut d = depth();
        d[2].stopped = 7;
        let with = note(&summary(), &d, None, None, None);
        assert!(with
            .iter()
            .any(|item| item.contains("7 stopped primaries lie beyond the depth grid")));
    }

    #[test]
    fn energy_split_profile_is_checked_against_the_grid_and_the_summary() {
        let run = summary();
        check_energy_split(Path::new("/never/written"), &run, Some(&split())).unwrap();
        for (bad, complaint) in [
            (
                SPLIT.replace("0.0,10.0,30.0,12.0", "0.0,11.0,30.0,12.0"),
                "depth edges",
            ),
            // A missing bin shows at the row that follows the bins.
            (
                SPLIT.replace("20.0,30.0,6.0,6.0,3.0,9.0,0.1,0.1,0.05,0.15\n", ""),
                "follow the depth bins",
            ),
            // A missing underflow row shows at the overflow row.
            (
                SPLIT.replace("-inf,0.0,0.0,0.0,0.0,0.0,,,,\n", ""),
                "follow the depth bins",
            ),
            (SPLIT.replace("30.0,inf,", "30.0,-inf,"), "upper edge"),
            (
                SPLIT.replace(
                    "30.0,inf,6.0,0.0,0.0,3.0,,,,",
                    "40.0,inf,6.0,0.0,0.0,3.0,,,,",
                ),
                "depth edges",
            ),
            (
                SPLIT.replace(
                    "-inf,0.0,0.0,0.0,0.0,0.0,,,,",
                    "-inf,0.0,0.0,0.0,0.0,0.0,0,0,0,0",
                ),
                "density in a row outside the grid",
            ),
            // The underflow row before the bins.
            (
                SPLIT.replacen(
                    "0.0,10.0,30.0",
                    "-inf,0.0,0.0,0.0,0.0,0.0,,,,\n0.0,10.0,30.0",
                    1,
                ),
                "follow the depth bins",
            ),
            (
                SPLIT.replacen(",0.5,0.2,0.05,0.1\n", ",,,,\n", 1),
                "empty density in a row with finite edges",
            ),
            (
                SPLIT.replacen(",0.5,0.2,0.05,0.1\n", ",0.5,0.2,0.05\n", 1),
                "comma-separated fields",
            ),
        ] {
            let e = parse_energy_split(&bad, "split", &run)
                .unwrap_err()
                .to_string();
            assert!(e.contains(complaint), "{complaint}: {e}");
        }
        // A profile of another run: its totals are not the summary's budget.
        let mut json: serde_json::Value = serde_json::from_str(SUMMARY).unwrap();
        json["results"]["energy_budget_ev_per_ion"] = serde_json::json!({
            "incident": 30.0, "electronic_nonlocal": 10.0, "electronic_local": 0.0,
            "lattice": 9.0, "rest": 0.0});
        let other: Summary = serde_json::from_value(json).unwrap();
        let e = check_energy_split(Path::new("/never/written"), &other, Some(&split()))
            .unwrap_err()
            .to_string();
        assert!(
            e.contains(
                "the split energy profile holds 84 eV of electronic loss, the summary says 60"
            ),
            "{e}"
        );
        // The lattice columns are checked the same way.
        let mut json: serde_json::Value = serde_json::from_str(SUMMARY).unwrap();
        json["results"]["energy_budget_ev_per_ion"]["rest"] = serde_json::json!(1.0);
        let other: Summary = serde_json::from_value(json).unwrap();
        let e = check_energy_split(Path::new("/never/written"), &other, Some(&split()))
            .unwrap_err()
            .to_string();
        assert!(
            e.contains("holds 54 eV of energy left in the lattice, the summary says 60"),
            "{e}"
        );
    }

    #[test]
    fn missing_moments_leave_their_values_blank() {
        let mut json: serde_json::Value = serde_json::from_str(SUMMARY).unwrap();
        json["results"]["range"]["depth"] = serde_json::Value::Null;
        json["results"]["range"]["radial"] = serde_json::Value::Null;
        let without: Summary = serde_json::from_value(json).unwrap();
        assert!(without.results.range.depth.is_none());
        let text = range_txt(&without, &depth(), &range_moments(&without, None)).unwrap();
        assert!(text.contains(" Ion Average Range =           A   Straggling =           A\n"));
        assert!(text.contains(" Ion Radial  Range =           A   Straggling =           A\n"));
        assert!(text.contains(" Range Skewness =           = ["));
        assert!(text.contains(" Range Kurtosis =           = ["));
    }

    #[test]
    fn number_notation_follows_the_chapters_rows() {
        for (x, text) in [
            (15625.0, ".15625E+05"),
            (0.3389, ".33890E+00"),
            (-4.4e-7, "-.44000E-06"),
            (100.0, ".10000E+03"),
            (0.0, ".00000E+00"),
            (-0.0, ".00000E+00"),
            (9.99996e-1, ".10000E+01"),
            (1.0, ".10000E+01"),
            (-1.0e-6, "-.10000E-05"),
            (2836.08559302985, ".28361E+04"),
        ] {
            assert_eq!(e_format(x), text, "{x}");
        }
        for (x, text) in [
            (-0.8011145009239917, "-.8011"),
            (0.35489422902950557, ".3549"),
            (0.0, ".0000"),
            (-0.0, ".0000"),
            (-1.0e-6, ".0000"),
            (-1.0, "-1.0000"),
        ] {
            assert_eq!(cosine(x), text, "{x}");
        }
        for (x, text) in [
            (100.0, "100"),
            (33.333333333333336, "33.3"),
            (46.743671254764244, "46.7"),
            (1.25, "1.25"),
            (2.0, "2"),
            (9.96, "9.96"),
            (0.01234, "0.0123"),
            (9.999, "10"),
            (0.5, "0.5"),
        ] {
            assert_eq!(percent(x), text, "{x}");
        }
        // The per-ion totals of the `VACANCY.txt` header: five significant
        // digits in plain decimal notation, trailing zeros dropped.
        for (x, text) in [
            (940.0, "940"),
            (940.123, "940.12"),
            (1077.0, "1077"),
            (137.0, "137"),
            (0.000123456, "0.00012346"),
            (0.3, "0.3"),
            (0.0, "0"),
        ] {
            assert_eq!(plain(x), text, "{x}");
        }
    }

    #[test]
    fn long_column_title_starts_at_the_column_margin() {
        let mut title = String::new();
        centred(&mut title, "overlong", 2, 3);
        assert_eq!(title, "  overlong");
    }

    #[test]
    fn banner_centres_its_text_in_74_columns() {
        assert_eq!(
            banner("SRIM-2006.02"),
            "============================== SRIM-2006.02 =============================="
        );
        assert_eq!(banner("lindhard 0.0.1 (v0.0.1-134-g11fd0d45)").len(), 74);
    }

    #[test]
    fn check_run_refuses_files_that_do_not_belong_to_one_run() {
        let s = summary();
        let dir = Path::new("/never/written");
        let mut d = depth();
        check_run(dir, &s, &d, Some(&ions())).unwrap();
        d[1].stopped = 2;
        let e = check_run(dir, &s, &d, Some(&ions()))
            .unwrap_err()
            .to_string();
        assert!(
            e.contains("the depth profile holds 3 stopped primaries"),
            "{e}"
        );
        d[1].stopped = 1;
        let mut fewer = ions();
        fewer.pop();
        let e = check_run(dir, &s, &d, Some(&fewer))
            .unwrap_err()
            .to_string();
        assert!(e.contains("does not match the primary counts"), "{e}");
    }

    #[test]
    fn depth_grid_requires_the_configured_bins_and_the_overflow() {
        let grid = summary().input.tally;
        for (bad, complaint) in [
            (
                DEPTH.replace("20.0,inf,0,\n", ""),
                "missing terminal overflow",
            ),
            (
                DEPTH.replace("10.0,20.0,1,0.00125\n20.0,inf", "10.0,inf"),
                "expected 3",
            ),
            (DEPTH.replace("10.0,20.0", "11.0,20.0"), "depth edges"),
            (DEPTH.replace("0.0,10.0", "0.0,11.0"), "depth edges"),
        ] {
            let e = parse_depth(&bad, "depth", &grid).unwrap_err().to_string();
            assert!(e.contains(complaint), "{e}");
        }
    }

    #[test]
    fn parsers_name_the_row_they_refuse() {
        let bad = "depth_lo_nm,depth_hi_nm,stopped_primaries,fraction_per_nm\n0.0,1.0,x,0.5\n";
        let e = parse_depth(bad, "d/depth_profile.csv", &summary().input.tally)
            .unwrap_err()
            .to_string();
        assert!(e.contains("d/depth_profile.csv: line 2"), "{e}");
        let e = parse_ions("index\n", "d/ions.csv").unwrap_err().to_string();
        assert!(e.contains("d/ions.csv: not a per-ion table"), "{e}");
        let e = parse_ions(
            "index,fate,x_nm,y_nm,z_nm,energy_ev,dir_x,dir_y,dir_z,layer\n0,lost,0,0,0,0,0,0,0,0\n",
            "d/ions.csv",
        )
        .unwrap_err()
        .to_string();
        assert!(e.contains("unknown fate `lost`"), "{e}");
        let e = parse_depth(
            "depth_lo_nm,depth_hi_nm,stopped_primaries,fraction_per_nm\n0.0,10.0,0,0.5\n10.0,inf,1,\n20.0,30.0,0,0.5\n",
            "d", &summary().input.tally,
        )
        .unwrap_err()
        .to_string();
        assert!(e.contains("a row follows the overflow row"), "{e}");
    }

    #[test]
    fn several_faults_in_one_row_are_reported_in_each_reader_s_order() {
        let run = summary();
        let split = |bad: &str| {
            parse_energy_split(bad, "split", &run)
                .unwrap_err()
                .to_string()
        };
        let by_element = |bad: &str| {
            parse_damage_by_element(bad, "by element", &run)
                .unwrap_err()
                .to_string()
        };
        // The energies are read before the edges, the edges before the counts.
        assert_eq!(
            split(&SPLIT.replace("0.0,10.0,30.0", "x,10.0,y")),
            "split: line 2: `y` is not a number"
        );
        assert_eq!(
            split(&SPLIT.replace("0.0,10.0,30.0", "0.0,x,-inf")),
            "split: line 2: `-inf` is not a finite number"
        );
        assert_eq!(
            by_element(&BY_ELEMENT.replace("0.0,10.0,12,6", "x,10.0,y,6")),
            "by element: line 2: `x` is not a number"
        );
        assert_eq!(
            by_element(&BY_ELEMENT.replace("0.0,10.0,12,6", "0.0,x,,6")),
            "by element: line 2: `x` is not a number"
        );
        assert_eq!(
            by_element(&BY_ELEMENT.replace("0.0,10.0,12,6", "0.0,10.0,y,6")),
            "by element: line 2: `y` is not a count"
        );
        // The densities are read before the edges are checked against the grid.
        assert_eq!(
            split(&SPLIT.replace(
                "0.0,10.0,30.0,12.0,3.0,6.0,0.5,",
                "1.0,10.0,30.0,12.0,3.0,6.0,9,"
            )),
            "split: line 2: density 9 in column 7 disagrees with the expected 0.5 eV/ion/nm"
        );
        assert_eq!(
            split(&SPLIT.replace(
                "-inf,0.0,0.0,0.0,0.0,0.0,,,,",
                "-inf,5.0,0.0,0.0,0.0,0.0,0,,,"
            )),
            "split: line 5: a density in a row outside the grid, whose densities are empty"
        );
        // A row both below and above the grid is an underflow row that fails
        // the grid, not a row out of order; in the overflow row's place, it is
        // a second row below the grid.
        assert_eq!(
            split(&SPLIT.replace(
                "-inf,0.0,0.0,0.0,0.0,0.0,,,,",
                "-inf,inf,0.0,0.0,0.0,0.0,,,,"
            )),
            "split: line 5: depth edges disagree with the grid in summary.json"
        );
        assert_eq!(
            by_element(&BY_ELEMENT.replace("-inf,0.0,0,0,0,0,", "-inf,inf,0,0,0,0,")),
            "by element: line 5: depth edges disagree with the grid in summary.json"
        );
        assert_eq!(
            split(&SPLIT.replace(
                "30.0,inf,6.0,0.0,0.0,3.0,,,,",
                "-inf,inf,6.0,0.0,0.0,3.0,,,,"
            )),
            "split: line 6: the underflow and overflow rows follow the depth bins, in that order"
        );
        assert_eq!(
            by_element(&BY_ELEMENT.replace("30.0,inf,3,3,0,", "-inf,inf,3,3,0,")),
            "by element: line 6: the underflow and overflow rows follow the depth bins, in that order"
        );
    }
}
