//! Static ion `summary.json`: the serde schema and its builders.

use super::*;

#[derive(Serialize)]
struct Engine {
    primary_cutoff_ev: f64,
    recoil_cutoff_ev: f64,
    follow_recoils: bool,
    primary_surface_binding_ev: f64,
    free_path: &'static str,
    #[serde(skip_serializing_if = "Option::is_none")]
    min_cm_angle_rad: Option<f64>,
    weak_collisions: u8,
    electronic_loss: &'static str,
    seed: u64,
    chunk_size: u64,
}

#[derive(Serialize)]
struct Table {
    eps_min: f64,
    eps_max: f64,
    beta_min: f64,
    beta_max: f64,
    per_decade: usize,
    max_abs_error_rad: f64,
    max_rel_error: f64,
}

/// A user stopping table, identified by file, for provenance. User tables are
/// user data: the record is the path as given, where it was read from, the
/// SHA-256 of the file's bytes and the table's own provenance string.
#[derive(Serialize)]
struct StoppingTableOut {
    path: String,
    resolved_path: String,
    sha256: String,
    provenance: String,
    ion_z: u8,
    ion_mass_amu: f64,
    target_z: u8,
    energy_min_ev: f64,
    energy_max_ev: f64,
}

/// The SRIM coefficient file, identified by file, for provenance. The file
/// is user data, so the record is the path as given, where it was read from
/// and the SHA-256 of its bytes — the same identification
/// [`StoppingTableOut`] carries. Its citations are in `physics.models`
/// (`srim`), which already quotes the dataset's own.
#[derive(Serialize)]
struct SrimDataOut {
    path: String,
    resolved_path: String,
    sha256: String,
}

#[derive(Serialize)]
struct Physics {
    models: Vec<ModelInfo>,
    /// Present only when the input has a `[stopping]` table.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    stopping_tables: Vec<StoppingTableOut>,
    /// Present only with `physics.stopping = "srim"`: the coefficient file
    /// named by `stopping.srim_data`. Added without a `format.version` bump
    /// (docs/cli.md, "Compatibility and extension").
    #[serde(skip_serializing_if = "Option::is_none")]
    srim_data: Option<SrimDataOut>,
    /// The mesh files of a `[[target.meshes]]` run. Added without a
    /// `format.version` bump, like `srim_data`.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    mesh_files: Vec<lindhard::input::DataFile>,
    engine: Engine,
    scattering_table: Table,
    target: Vec<LayerOut>,
    /// Present only when `[physics] tuning` names a set: the phenomenological
    /// calibration applied, with original and effective energies.
    #[serde(skip_serializing_if = "Option::is_none")]
    tuning: Option<TuningReport>,
    /// Present only for a run with `[[crystal]]`: what the engine reports for
    /// each crystal (lattice, orientation, search and thermal parameters,
    /// `electronic_constants_unverified` where it applies). Added without a
    /// `format.version` bump (docs/cli.md, "Compatibility and extension").
    #[serde(skip_serializing_if = "Vec::is_empty")]
    crystal: Vec<CrystalMetadata>,
    /// Present only for a run with `[beam.divergence]`: the resolved
    /// distribution, width (radians and degrees), incidence policy and
    /// random-stream segment. Added without a `format.version` bump
    /// (docs/cli.md, "Compatibility and extension").
    #[serde(skip_serializing_if = "Option::is_none")]
    beam_divergence: Option<lindhard::ion::bca::DivergenceMetadata>,
    /// Present only for a run with a `[beam]` `spectrum`: the lines with
    /// normalised weights and the random-stream segment of the energy draw.
    /// Added without a `format.version` bump (docs/cli.md, "Compatibility
    /// and extension").
    #[serde(skip_serializing_if = "Option::is_none")]
    beam_spectrum: Option<lindhard::ion::bca::EnergySpectrumMetadata>,
}

#[derive(Serialize)]
struct Primaries {
    stopped: u64,
    backscattered: u64,
    transmitted: u64,
    /// Mean depth at rest of stopped primaries, nm (`null` if none stopped).
    /// The same quantity as `results.range.depth.mean_nm` (the projected
    /// range), kept under its original key.
    stopped_depth_mean_nm: Option<f64>,
    /// Standard deviation of that depth, nm (`results.range.depth.std_dev_nm`).
    stopped_depth_std_nm: Option<f64>,
}

#[derive(Serialize)]
struct Recoils {
    displaced: u64,
    sputtered: u64,
    transmitted: u64,
}

#[derive(Serialize)]
struct Yields {
    backscattered_per_ion: f64,
    transmitted_per_ion: f64,
    sputtered_per_ion: f64,
}

#[derive(Serialize)]
struct Budget {
    incident: f64,
    electronic_nonlocal: f64,
    electronic_local: f64,
    lattice: f64,
    surface_barrier: f64,
    backscattered: f64,
    sputtered: f64,
    transmitted: f64,
    /// Energy carried out of side faces by primaries and recoils; zero for
    /// a layer stack, and written even then. Added without a
    /// `format.version` bump (docs/cli.md, "Compatibility and extension").
    lateral: f64,
    rest: f64,
    max_relative_residual: f64,
}

#[derive(Serialize)]
struct Results {
    histories: u64,
    primaries: Primaries,
    recoils: Recoils,
    yields: Yields,
    /// Mean per primary ion, eV.
    energy_budget_ev_per_ion: Budget,
    range: Range,
    damage: Damage,
    sputtering: Sputtering,
    escapes: Escapes,
}

/// Moments of a length distribution, in nm.
#[derive(Serialize)]
struct MomentsNm {
    n: u64,
    mean_nm: f64,
    std_dev_nm: f64,
    skewness: f64,
    kurtosis: f64,
    mean_std_err_nm: f64,
    std_dev_std_err_nm: f64,
    skewness_std_err: f64,
    kurtosis_std_err: f64,
}

fn moments_nm(m: &MomentSummary) -> MomentsNm {
    MomentsNm {
        n: m.n,
        mean_nm: m.mean / NM,
        std_dev_nm: m.std_dev / NM,
        skewness: m.skewness,
        kurtosis: m.kurtosis,
        mean_std_err_nm: m.mean_std_err / NM,
        std_dev_std_err_nm: m.std_dev_std_err / NM,
        skewness_std_err: m.skewness_std_err,
        kurtosis_std_err: m.kurtosis_std_err,
    }
}

/// A Pearson IV density: its four moments and Heinrich's parameters.
#[derive(Serialize)]
struct PearsonOut {
    mean_nm: f64,
    std_dev_nm: f64,
    skewness: f64,
    kurtosis: f64,
    m: f64,
    nu: f64,
    a_nm: f64,
    lambda_nm: f64,
}

fn pearson_out(p: &PearsonIv) -> PearsonOut {
    PearsonOut {
        mean_nm: p.mean / NM,
        std_dev_nm: p.std_dev / NM,
        skewness: p.skewness,
        kurtosis: p.kurtosis,
        m: p.m,
        nu: p.nu,
        a_nm: p.a / NM,
        lambda_nm: p.lambda / NM,
    }
}

#[derive(Serialize)]
struct DualPearsonOut {
    head_fraction: f64,
    head: PearsonOut,
    tail: PearsonOut,
    chi_square: f64,
    single_chi_square: Option<f64>,
    bins: usize,
    evaluations: u64,
}

fn dual_pearson_out(f: &DualPearsonFit) -> DualPearsonOut {
    DualPearsonOut {
        head_fraction: f.profile.head_fraction,
        head: pearson_out(&f.profile.head),
        tail: pearson_out(&f.profile.tail),
        chi_square: f.chi_square,
        single_chi_square: f.single_chi_square,
        bins: f.bins,
        evaluations: f.evaluations,
    }
}

/// Depth statistics of the beam particles at rest in one layer.
#[derive(Serialize)]
struct LayerRangeOut {
    layer: usize,
    stopped: u64,
    depth: Option<MomentsNm>,
}

/// `results.range`: where the beam particles came to rest. Lengths in nm.
#[derive(Serialize)]
struct Range {
    stopped: u64,
    /// `[y0, z0]` of the beam axis, nm: where the primaries started, and the
    /// origin of `lateral_y`, `lateral_z` and `radial`. Added without a
    /// `format.version` bump (docs/cli.md, "Compatibility and extension").
    #[serde(skip_serializing_if = "Option::is_none")]
    beam_axis_nm: Option<[f64; 2]>,
    /// `mean_nm` is the projected range `Rp`, `std_dev_nm` the straggle
    /// `dRp`; `null` with fewer than two stopped primaries.
    depth: Option<MomentsNm>,
    /// Pearson IV with the depth moments, when they are in the type IV
    /// region; otherwise `null` and the reason is in `pearson_iv_error`.
    pearson_iv: Option<PearsonOut>,
    pearson_iv_error: Option<String>,
    /// Present only with `tally.dual_pearson = true`.
    #[serde(skip_serializing_if = "Option::is_none")]
    dual_pearson: Option<DualPearsonOut>,
    #[serde(skip_serializing_if = "Option::is_none")]
    dual_pearson_error: Option<String>,
    lateral_y: Option<MomentsNm>,
    lateral_z: Option<MomentsNm>,
    radial: Option<MomentsNm>,
    layers: Vec<LayerRangeOut>,
}

/// Per-ion damage numbers.
#[derive(Serialize)]
struct DamagePerIon {
    pka: f64,
    pka_energy_ev: f64,
    damage_energy_ev: f64,
    nrt_displacements: f64,
    kinchin_pease_displacements: f64,
    displacements: f64,
    replacements: f64,
    vacancies: f64,
    interstitials: f64,
}

#[derive(Serialize)]
struct LayerDamageOut {
    layer: usize,
    nrt: NrtDamage,
    cascade: CascadeDefects,
}

/// `results.damage`: displacement-model estimates (`nrt`) and defects counted
/// in the simulated cascades (`cascade`), kept apart because they are not the
/// same quantity (see `lindhard::ion::damage`). Totals over all histories;
/// energies in eV.
#[derive(Serialize)]
struct Damage {
    nrt: NrtDamage,
    cascade: CascadeDefects,
    per_ion: DamagePerIon,
    layers: Vec<LayerDamageOut>,
}

/// Atoms leaving through one face, of one element.
#[derive(Serialize)]
struct SputteredElement {
    z: u8,
    symbol: &'static str,
    count: u64,
    per_ion: f64,
    mean_energy_ev: f64,
}

/// `results.sputtering`: target atoms leaving through the front face, per
/// incident ion, by element.
#[derive(Serialize)]
struct Sputtering {
    yield_per_ion: f64,
    by_element: Vec<SputteredElement>,
}

#[derive(Serialize)]
struct FaceOut {
    count: u64,
    per_ion: f64,
    mean_energy_ev: f64,
}

#[derive(Serialize)]
struct SpeciesOut {
    species: usize,
    z: u8,
    symbol: &'static str,
    beam: bool,
    front: FaceOut,
    back: FaceOut,
}

/// `results.escapes`: every species leaving each face (the spectra are in
/// `escape_spectra.csv`).
#[derive(Serialize)]
struct Escapes {
    backscatter_coefficient: f64,
    transmission_coefficient: f64,
    energy_reflection_coefficient: f64,
    species: Vec<SpeciesOut>,
}

fn range_out(r: &IonReport) -> Range {
    let g = &r.range;
    Range {
        stopped: g.stopped,
        beam_axis_nm: g.beam_axis.map(|a| a.map(|v| v / NM)),
        depth: g.depth.as_ref().map(moments_nm),
        pearson_iv: g.pearson_iv.as_ref().map(pearson_out),
        pearson_iv_error: g.pearson_iv_error.as_ref().map(ToString::to_string),
        dual_pearson: g.dual_pearson.as_ref().map(dual_pearson_out),
        dual_pearson_error: g.dual_pearson_error.as_ref().map(ToString::to_string),
        lateral_y: g.lateral_y.as_ref().map(moments_nm),
        lateral_z: g.lateral_z.as_ref().map(moments_nm),
        radial: g.radial.as_ref().map(moments_nm),
        layers: g
            .layers
            .iter()
            .map(|l| LayerRangeOut {
                layer: l.layer,
                stopped: l.stopped,
                depth: l.depth.as_ref().map(moments_nm),
            })
            .collect(),
    }
}

fn damage_out(r: &IonReport) -> Damage {
    let d = &r.damage;
    let n = (r.histories as f64).max(1.0);
    Damage {
        nrt: d.nrt,
        cascade: d.cascade,
        per_ion: DamagePerIon {
            pka: d.nrt.pka_count as f64 / n,
            pka_energy_ev: d.nrt.pka_energy_ev / n,
            damage_energy_ev: d.nrt.damage_energy_ev / n,
            nrt_displacements: d.nrt.nrt_displacements / n,
            kinchin_pease_displacements: d.nrt.kinchin_pease_displacements / n,
            displacements: d.cascade.displacements as f64 / n,
            replacements: d.cascade.replacements as f64 / n,
            vacancies: d.cascade.vacancies as f64 / n,
            interstitials: d.cascade.interstitials as f64 / n,
        },
        layers: d
            .layers
            .iter()
            .map(|l| LayerDamageOut {
                layer: l.layer,
                nrt: l.nrt,
                cascade: l.cascade,
            })
            .collect(),
    }
}

fn sputtering_out(r: &IonReport) -> Sputtering {
    Sputtering {
        yield_per_ion: r.escapes.sputter_yield,
        by_element: r
            .escapes
            .species
            .iter()
            .filter(|s| !s.beam)
            .map(|s| SputteredElement {
                z: s.z,
                symbol: symbol(s.z),
                count: s.front.count,
                per_ion: s.front.per_ion,
                mean_energy_ev: s.front.mean_energy_ev,
            })
            .collect(),
    }
}

fn escapes_out(r: &IonReport) -> Escapes {
    let e = &r.escapes;
    let face = |f: &lindhard::tally::FaceEscape| FaceOut {
        count: f.count,
        per_ion: f.per_ion,
        mean_energy_ev: f.mean_energy_ev,
    };
    Escapes {
        backscatter_coefficient: e.backscatter_coefficient,
        transmission_coefficient: e.transmission_coefficient,
        energy_reflection_coefficient: e.energy_reflection_coefficient,
        species: e
            .species
            .iter()
            .map(|s| SpeciesOut {
                species: s.species,
                z: s.z,
                symbol: symbol(s.z),
                beam: s.beam,
                front: face(&s.front),
                back: face(&s.back),
            })
            .collect(),
    }
}

#[derive(Serialize)]
struct Files {
    depth_profile: &'static str,
    ions: Option<&'static str>,
    lateral_profile: &'static str,
    damage_profile: &'static str,
    energy_profile: &'static str,
    #[serde(skip_serializing_if = "Option::is_none")]
    energy_split_profile: Option<&'static str>,
    nrt_profile: &'static str,
    /// Absent from a report saved before the cascade defects were tallied
    /// per element.
    #[serde(skip_serializing_if = "Option::is_none")]
    damage_by_element: Option<&'static str>,
    escape_spectra: &'static str,
    #[serde(skip_serializing_if = "Option::is_none")]
    voxel_tally_csv: Option<&'static str>,
    #[serde(skip_serializing_if = "Option::is_none")]
    voxel_tally_vtk: Option<&'static str>,
    #[serde(skip_serializing_if = "Option::is_none")]
    damage_export: Option<&'static str>,
}

#[derive(Serialize)]
struct Summary<'a> {
    format: Format,
    software: Software,
    input: &'a lindhard::input::Input,
    physics: Physics,
    results: Results,
    files: Files,
    run: RunInfo,
}

fn budget_per_ion(b: &EnergyBudget, n: f64, max_rel: f64) -> Budget {
    Budget {
        incident: b.incident / n,
        electronic_nonlocal: b.electronic_nonlocal / n,
        electronic_local: b.electronic_local / n,
        lattice: b.lattice / n,
        surface_barrier: b.surface_barrier / n,
        backscattered: b.backscattered / n,
        sputtered: b.sputtered / n,
        transmitted: b.transmitted / n,
        lateral: b.lateral / n,
        rest: b.rest / n,
        max_relative_residual: max_rel,
    }
}

/// The `summary.json` text (pretty-printed, trailing newline).
pub fn summary_json(
    r: &Resolved,
    table: &ScatteringTable,
    t: &CliTally,
    report: &IonReport,
    crystals: &[CrystalMetadata],
    run: RunInfo,
) -> serde_json::Result<String> {
    let c = &r.config;
    let spec = table.spec();
    let s = &t.summary;
    let n = s.histories as f64;
    let stopped = s.primaries_stopped > 0;
    // The projected range and straggle come from the range tally's
    // accumulator, so these keys equal `results.range.depth` exactly. With a
    // single stopped primary that tally has no moments; use the summary's.
    let (depth_mean, depth_std) = match &report.range.depth {
        Some(d) => (d.mean, d.std_dev),
        None => (s.mean_depth(), s.depth_std()),
    };
    let summary = Summary {
        format: Format {
            name: FORMAT_NAME,
            version: FORMAT_VERSION,
        },
        software: software(),
        input: &r.input,
        physics: Physics {
            models: r.models(),
            stopping_tables: r
                .stopping_tables
                .iter()
                .map(|l| {
                    let (lo, hi) = l.table.energy_range_ev();
                    StoppingTableOut {
                        path: l.file.path.clone(),
                        resolved_path: l.file.resolved_path.display().to_string(),
                        sha256: l.file.sha256.clone(),
                        provenance: l.table.provenance().to_string(),
                        ion_z: l.table.ion_z(),
                        ion_mass_amu: l.table.ion_mass_amu(),
                        target_z: l.table.target_z(),
                        energy_min_ev: lo,
                        energy_max_ev: hi,
                    }
                })
                .collect(),
            srim_data: r.srim.as_ref().map(|l| SrimDataOut {
                path: l.file.path.clone(),
                resolved_path: l.file.resolved_path.display().to_string(),
                sha256: l.file.sha256.clone(),
            }),
            mesh_files: r.mesh_files.clone(),
            engine: Engine {
                primary_cutoff_ev: c.primary_cutoff_ev,
                recoil_cutoff_ev: c.recoil_cutoff_ev,
                follow_recoils: c.follow_recoils,
                primary_surface_binding_ev: c.primary_surface_binding_ev,
                free_path: match c.mean_free_path {
                    MeanFreePath::Constant => "constant",
                    MeanFreePath::EnergyDependent { .. } => "energy-dependent",
                },
                min_cm_angle_rad: match c.mean_free_path {
                    MeanFreePath::Constant => None,
                    MeanFreePath::EnergyDependent { min_cm_angle_rad } => Some(min_cm_angle_rad),
                },
                weak_collisions: c.weak_collisions,
                electronic_loss: match c.electronic {
                    lindhard::ion::bca::ElectronicLoss::NonLocal => "nonlocal",
                    lindhard::ion::bca::ElectronicLoss::EquipartitionLsOr => "equipartition-ls-or",
                },
                seed: c.seed,
                chunk_size: c.chunk_size,
            },
            scattering_table: Table {
                eps_min: spec.eps_min,
                eps_max: spec.eps_max,
                beta_min: spec.beta_min,
                beta_max: spec.beta_max,
                per_decade: spec.per_decade,
                max_abs_error_rad: table.max_abs_error(),
                max_rel_error: table.max_rel_error(),
            },
            target: target_records(&r.target, &r.layers),
            tuning: r.tuning.clone(),
            crystal: crystals.to_vec(),
            beam_divergence: lindhard::ion::bca::DivergenceMetadata::new(&r.divergence),
            beam_spectrum: r
                .spectrum
                .as_ref()
                .map(lindhard::ion::bca::EnergySpectrumMetadata::new),
        },
        results: Results {
            histories: s.histories,
            primaries: Primaries {
                stopped: s.primaries_stopped,
                backscattered: s.backscattered,
                transmitted: s.transmitted,
                stopped_depth_mean_nm: stopped.then_some(depth_mean / NM),
                stopped_depth_std_nm: stopped.then_some(depth_std / NM),
            },
            recoils: Recoils {
                displaced: s.recoils,
                sputtered: s.sputtered,
                transmitted: s.recoils_transmitted,
            },
            yields: Yields {
                backscattered_per_ion: s.backscattered as f64 / n,
                transmitted_per_ion: s.transmitted as f64 / n,
                sputtered_per_ion: s.sputtered as f64 / n,
            },
            energy_budget_ev_per_ion: budget_per_ion(&s.budget, n, s.max_relative_residual),
            range: range_out(report),
            damage: damage_out(report),
            sputtering: sputtering_out(report),
            escapes: escapes_out(report),
        },
        files: Files {
            depth_profile: DEPTH_FILE,
            ions: t.per_ion.then_some(IONS_FILE),
            lateral_profile: LATERAL_FILE,
            damage_profile: DAMAGE_FILE,
            energy_profile: ENERGY_FILE,
            energy_split_profile: report.energy.split.is_some().then_some(ENERGY_SPLIT_FILE),
            nrt_profile: NRT_FILE,
            damage_by_element: report
                .damage
                .by_element
                .is_some()
                .then_some(DAMAGE_BY_ELEMENT_FILE),
            escape_spectra: ESCAPES_FILE,
            voxel_tally_csv: t.voxel.is_some().then_some(VOXEL_CSV_FILE),
            voxel_tally_vtk: t.voxel.is_some().then_some(VOXEL_VTK_FILE),
            damage_export: t.voxel.is_some().then_some(DAMAGE_EXPORT_FILE),
        },
        run,
    };
    let mut text = serde_json::to_string_pretty(&summary)?;
    text.push('\n');
    Ok(text)
}
