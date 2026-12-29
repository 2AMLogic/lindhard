//! `summary.json` and the CSV profiles.
//!
//! Layout and compatibility rules are documented in `docs/cli.md`. In short:
//! everything except the top-level `run` object is a pure function of the
//! input (and the binary), so it is byte-identical at any thread count; new
//! results are added as new keys under `results` and new entries under
//! `files`, and existing keys keep their meaning. `format.version` changes
//! only when an existing key changes or disappears.

use std::fmt::Write as _;

use lindhard::elements::symbol;
use lindhard::geometry::{Geometry, Stack};
use lindhard::input::Target;
use lindhard::input::TuningReport;
use lindhard::input::{ModelInfo, Resolved, ResolvedLayer};
use lindhard::ion::bca::{CrystalMetadata, EnergyBudget, MeanFreePath};
use lindhard::ion::scattering::ScatteringTable;
use lindhard::material::MaterialSpec;
use lindhard::tally::{
    CascadeDefects, DualPearsonFit, Histogram, IonReport, MomentSummary, NrtDamage, PearsonIv,
};
use serde::Serialize;

use crate::dynamic::DynamicSimulation;
use crate::tally::CliTally;

mod csv;
mod dynamic;
mod summary;

pub use csv::{
    damage_by_element_csv, damage_csv, depth_csv, energy_csv, energy_split_csv, escapes_csv,
    ions_csv, lateral_csv, nrt_csv,
};
pub use dynamic::{dynamic_composition_csv, dynamic_steps_csv, dynamic_summary_json};
pub use summary::summary_json;

/// Name and version of the summary format.
pub const FORMAT_NAME: &str = "lindhard-summary";
/// Name of the `dynamic_summary.json` format (same version counter rules).
pub const DYNAMIC_FORMAT_NAME: &str = "lindhard-dynamic-summary";
/// Bumped only on a breaking change (a key removed or changed in meaning).
pub const FORMAT_VERSION: u32 = 1;

pub const SUMMARY_FILE: &str = "summary.json";
pub const DEPTH_FILE: &str = "depth_profile.csv";
pub const IONS_FILE: &str = "ions.csv";
pub const LATERAL_FILE: &str = "lateral_profile.csv";
pub const DAMAGE_FILE: &str = "damage_profile.csv";
pub const ENERGY_FILE: &str = "energy_profile.csv";
pub const ENERGY_SPLIT_FILE: &str = "energy_split_profile.csv";
pub const NRT_FILE: &str = "nrt_profile.csv";
pub const DAMAGE_BY_ELEMENT_FILE: &str = "damage_by_element_profile.csv";
pub const ESCAPES_FILE: &str = "escape_spectra.csv";
pub const VOXEL_CSV_FILE: &str = "voxel_tally.csv";
pub const VOXEL_VTK_FILE: &str = "voxel_tally.vtk";
/// The versioned damage-map exchange file (`docs/damage-export-format.md`).
pub const DAMAGE_EXPORT_FILE: &str = "damage_export.csv";

pub const DYNAMIC_SUMMARY_FILE: &str = "dynamic_summary.json";
pub const DYNAMIC_STEPS_FILE: &str = "dynamic_steps.csv";
pub const DYNAMIC_COMPOSITION_FILE: &str = "dynamic_composition.csv";

pub const NM: f64 = 1e-9;

#[derive(Debug, Serialize)]
pub struct Format {
    pub name: &'static str,
    pub version: u32,
}

#[derive(Debug, Serialize)]
pub struct Software {
    pub name: &'static str,
    pub version: &'static str,
    pub git_describe: &'static str,
}

/// One layer of the `target[]` array, shared by `summary.json` and
/// `electron_summary.json` so the two describe the same record (built by
/// [`target_layers`]).
#[derive(Serialize)]
pub(crate) struct LayerOut {
    index: usize,
    source: String,
    front_nm: f64,
    /// `null` for a semi-infinite substrate.
    back_nm: Option<f64>,
    atom_density_per_cm3: f64,
    material: MaterialSpec,
}

/// The `target[]` array of a summary: the resolved stack geometry paired with
/// the layer sources it was resolved from. Every run mode writes this same
/// record, so a field added here reaches all of them at once.
pub(crate) fn target_layers(stack: &Stack, layers: &[ResolvedLayer]) -> Vec<LayerOut> {
    stack
        .layers()
        .iter()
        .zip(layers)
        .enumerate()
        .map(|(index, (g, l))| LayerOut {
            index,
            source: l.source.clone(),
            front_nm: g.front_m() / NM,
            back_nm: g.back_m().is_finite().then(|| g.back_m() / NM),
            atom_density_per_cm3: g.material().atom_number_density() * 1e-6,
            material: MaterialSpec::from(g.material().clone()),
        })
        .collect()
}

/// The `target[]` array of a summary for any target kind: one record per
/// region. For a layer stack, [`target_layers`]; otherwise the region's `x`
/// extent in place of the layer's front/back faces (of a solid or mesh, its
/// bounding box; of a voxel, its slice) and the material it is filled with.
pub(crate) fn target_records(target: &Target, layers: &[ResolvedLayer]) -> Vec<LayerOut> {
    match target {
        Target::Stack(stack) => target_layers(stack, layers),
        Target::Csg(g) => region_records(g, layers, |i| {
            let (lo, hi) = g.solid(i).bounds();
            [lo[0], hi[0]]
        }),
        Target::Voxels(g) => region_records(g, layers, |i| {
            let [ix, ..] = g.voxel_of(i);
            let h = g.spacing_m()[0];
            [ix as f64 * h, (ix + 1) as f64 * h]
        }),
        Target::Mesh(g) => region_records(g, layers, |i| {
            let (lo, hi) = g.mesh(i).bounds();
            [lo[0], hi[0]]
        }),
    }
}

fn region_records(
    g: &dyn Geometry,
    layers: &[ResolvedLayer],
    x_extent_m: impl Fn(usize) -> [f64; 2],
) -> Vec<LayerOut> {
    (0..g.n_regions())
        .map(|i| {
            let m = g.material(g.material_index(i));
            let [front, back] = x_extent_m(i);
            LayerOut {
                index: i,
                source: layers[i].source.clone(),
                front_nm: front / NM,
                back_nm: Some(back / NM),
                atom_density_per_cm3: m.atom_number_density() * 1e-6,
                material: MaterialSpec::from(m.clone()),
            }
        })
        .collect()
}

/// The only nondeterministic part of the summary.
#[derive(Debug, Serialize, Clone, Copy)]
pub struct RunInfo {
    pub threads: usize,
    pub table_build_s: f64,
    pub transport_s: f64,
    pub ions_per_s: f64,
}

pub fn software() -> Software {
    Software {
        name: "lindhard",
        version: lindhard::VERSION,
        git_describe: env!("LINDHARD_GIT_DESCRIBE"),
    }
}

/// `damage_export.csv`: the ion voxel tally in the versioned exchange format,
/// or `None` without `[tally.voxel]`. The header carries the producer, the
/// engine, the `lindhard` version, the seed and the SHA-256 of the
/// resolved-input echo (the `input` block of `summary.json`'s source,
/// serialized compactly); the `mass_kg` column holds the target mass of each
/// occupied voxel.
pub fn damage_export_csv(r: &Resolved, t: &CliTally) -> Option<String> {
    let (report, p) = damage_export_parts(r, t)?;
    Some(report.to_export_csv(&p))
}

/// The ion damage export before serialization: the voxel report with masses
/// attached and its provenance, or `None` without `[tally.voxel]`. This is
/// exactly what [`damage_export_csv`] writes.
pub fn damage_export_parts(
    r: &Resolved,
    t: &CliTally,
) -> Option<(
    lindhard::tally::VoxelReport,
    lindhard::tally::ExportProvenance,
)> {
    let report = t.voxel.as_ref()?.report();
    Some(prepare_export(
        report,
        r.geometry(),
        "ion",
        r.config.seed,
        &r.input,
    ))
}

/// The versioned damage-export text of `report` for either engine.
///
/// Deprecated, to be removed in a later breaking release. Pass the same five
/// arguments to [`prepare_export`] (which documents the header and mass
/// rules), then call
/// [`to_export_csv`](lindhard::tally::VoxelReport::to_export_csv) on the
/// returned pair; the text is byte-identical:
///
/// ```ignore
/// let (report, provenance) = prepare_export(report, geometry, engine, seed, input);
/// let csv = report.to_export_csv(&provenance);
/// ```
#[deprecated(
    note = "pass the same arguments to `lindhard_cli::output::prepare_export`, then call \
            `report.to_export_csv(&provenance)` on the returned pair"
)]
pub fn export_csv<T: serde::Serialize>(
    report: lindhard::tally::VoxelReport,
    geometry: &dyn Geometry,
    engine: &str,
    seed: u64,
    input: &T,
) -> String {
    let (report, p) = prepare_export(report, geometry, engine, seed, input);
    report.to_export_csv(&p)
}

/// Attach voxel masses from `geometry` to `report` and build the provenance
/// of the versioned damage export, for either engine; the shared step of the
/// file and live export paths. The text is then
/// `report.to_export_csv(&provenance)`
/// ([`to_export_csv`](lindhard::tally::VoxelReport::to_export_csv)).
///
/// The header carries `producer`, `engine`, the `lindhard` version, the
/// `seed` and the SHA-256 of `input` (the resolved-input echo, serialized
/// compactly). Voxel masses (`mass_kg`) come from `geometry` (a layer stack or
/// a voxel target); for a geometry that cannot supply them (a mesh or CSG
/// target) the `mass_kg` column is left empty.
pub fn prepare_export<T: serde::Serialize>(
    mut report: lindhard::tally::VoxelReport,
    geometry: &dyn Geometry,
    engine: &str,
    seed: u64,
    input: &T,
) -> (
    lindhard::tally::VoxelReport,
    lindhard::tally::ExportProvenance,
) {
    let echo = serde_json::to_vec(input).expect("the input serializes");
    let hash = crate::table_cache::sha256_hex(&echo);
    // `MassUnsupported` leaves every mass unset (an empty column); nothing is
    // changed on error.
    let _ = report.attach_masses(geometry);
    let p = lindhard::tally::ExportProvenance::new(engine, seed, &hash);
    (report, p)
}

/// A CSV text field per RFC 4180: quoted, with embedded quotes doubled, when
/// it contains a comma, double quote, CR or LF; otherwise unchanged.
pub(crate) fn csv_field(s: &str) -> std::borrow::Cow<'_, str> {
    if s.contains([',', '"', '\r', '\n']) {
        format!("\"{}\"", s.replace('"', "\"\"")).into()
    } else {
        s.into()
    }
}

/// Per-ion, per-nm density of a histogram bin.
pub fn density(count: u64, histories: u64, width_nm: f64) -> f64 {
    count as f64 / (histories.max(1) as f64 * width_nm)
}

/// Per-ion, per-nm density of the energy `sum_ev` (summed over all
/// histories) in a depth bin.
pub fn energy_density(sum_ev: f64, histories: u64, width_nm: f64) -> f64 {
    sum_ev / (histories.max(1) as f64 * width_nm)
}

/// Append one row per bin of `h` (edges divided by `unit`, then multiplied
/// by `scale`) then underflow and overflow rows. `prefix` starts every row.
pub(crate) fn hist_rows(
    out: &mut String,
    prefix: &str,
    h: &Histogram,
    histories: u64,
    unit: f64,
    scale: f64,
) {
    let b = &h.binning;
    let w = b.width() / unit * scale;
    for (i, &c) in h.counts.iter().enumerate() {
        let (lo, hi) = (b.edge(i) / unit * scale, b.edge(i + 1) / unit * scale);
        writeln!(
            out,
            "{prefix}{lo:?},{hi:?},{c},{:?}",
            density(c, histories, w)
        )
        .unwrap();
    }
    writeln!(
        out,
        "{prefix}-inf,{:?},{},",
        b.lo / unit * scale,
        h.underflow
    )
    .unwrap();
    writeln!(out, "{prefix}{:?},inf,{},", b.hi / unit * scale, h.overflow).unwrap();
}

#[cfg(test)]
mod csv_field_tests {
    use super::csv_field;

    #[test]
    fn simple_names_are_unchanged_and_special_ones_quoted() {
        assert_eq!(csv_field("Si"), "Si");
        assert_eq!(csv_field("SiO2 film"), "SiO2 film");
        assert_eq!(csv_field("a,b"), "\"a,b\"");
        assert_eq!(csv_field("a\"b"), "\"a\"\"b\"");
        assert_eq!(csv_field("a\r\nb\nc"), "\"a\r\nb\nc\"");
    }
}
