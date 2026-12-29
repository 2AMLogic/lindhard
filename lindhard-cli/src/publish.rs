//! The output lifecycle shared by the ion, electron, dynamic and exposure
//! run modes.
//!
//! A run replaces its CSVs in place and publishes its summary last, so the
//! summary certifies the completed output set. [`OutputSet::begin`] removes
//! the mode's previous summary right before the first CSV is touched, so a
//! failure partway through never leaves an old summary beside replaced CSVs;
//! [`OutputSet::publish`] writes the new summary to a temporary sibling and
//! renames it into place, so a final summary is never truncated.
//!
//! Only the files the caller names are touched. Concurrent writers to one
//! directory are not supported.

use std::io::Write;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use lindhard::input::electron::ResolvedElectron;
use lindhard::tally::IonReport;

use crate::dynamic::DynamicSimulation;
use crate::electron::{self, ElectronSimulation};
use crate::output;
use crate::tally::CliTally;

/// An output directory in the middle of a run, for one mode's summary file.
#[derive(Debug)]
pub struct OutputSet {
    out: PathBuf,
    summary_name: String,
    summary: String,
}

impl OutputSet {
    /// Invalidates the previous summary `summary_name` in `out` (a missing
    /// file is fine; any other failure aborts, naming the path, before any
    /// output changes). `summary` is the already-serialized new summary, held
    /// until [`publish`](Self::publish). The directory must exist.
    pub fn begin(out: &Path, summary_name: &str, summary: String) -> Result<Self> {
        let p = out.join(summary_name);
        match std::fs::remove_file(&p) {
            Err(e) if e.kind() != std::io::ErrorKind::NotFound => {
                return Err(e).with_context(|| format!("removing previous {}", p.display()));
            }
            _ => {}
        }
        Ok(Self {
            out: out.to_path_buf(),
            summary_name: summary_name.to_string(),
            summary,
        })
    }

    /// Writes (overwrites) the required file `name`.
    pub fn write(&self, name: &str, text: String) -> Result<()> {
        let p = self.out.join(name);
        std::fs::write(&p, text).with_context(|| format!("writing {}", p.display()))
    }

    /// Writes the optional file `name` if `text` is `Some`; otherwise removes
    /// the file left by an earlier run. A missing file is fine; any other
    /// failure is an error naming the path.
    pub fn reconcile_optional(&self, name: &str, text: Option<String>) -> Result<()> {
        let p = self.out.join(name);
        match text {
            Some(t) => self.write(name, t),
            None => match std::fs::remove_file(&p) {
                Err(e) if e.kind() != std::io::ErrorKind::NotFound => {
                    Err(e).with_context(|| format!("removing stale {}", p.display()))
                }
                _ => Ok(()),
            },
        }
    }

    /// Publishes the summary: written to a temporary sibling, then renamed
    /// into place.
    ///
    /// The temporary file is created exclusively (`create_new`, i.e.
    /// `O_EXCL`), so an existing file, directory or symlink (even a dangling
    /// one) at a candidate name is never opened, truncated or followed; that
    /// candidate is skipped and the next one tried. Only a file this call
    /// created is ever removed on failure.
    pub fn publish(self) -> Result<()> {
        publish_text(&self.out.join(&self.summary_name), &self.summary)
    }
}

/// Writes text to a temporary sibling and replaces the destination on success.
pub fn publish_text(dst: &Path, text: &str) -> Result<()> {
    let (tmp, mut file) = create_temp(dst)?;
    let result = file
        .write_all(text.as_bytes())
        .and_then(|()| file.sync_all())
        .with_context(|| format!("writing {}", tmp.display()))
        .and_then(|()| {
            drop(file);
            std::fs::rename(&tmp, dst).with_context(|| format!("writing {}", dst.display()))
        });
    if result.is_err() {
        let _ = std::fs::remove_file(&tmp);
    }
    result
}

/// Exclusively creates a fresh temporary sibling of the destination.
fn create_temp(dst: &Path) -> Result<(PathBuf, std::fs::File)> {
    const ATTEMPTS: u32 = 100;
    let file_name = dst
        .file_name()
        .with_context(|| format!("missing output filename in {}", dst.display()))?;
    for n in 0..ATTEMPTS {
        let mut name = std::ffi::OsString::from(".");
        name.push(file_name);
        if n != 0 {
            name.push(format!(".{}.{n}", std::process::id()));
        }
        name.push(".tmp");
        let path = dst.with_file_name(name);
        match std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&path)
        {
            Ok(f) => return Ok((path, f)),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {}
            Err(e) => return Err(e).with_context(|| format!("creating {}", path.display())),
        }
    }
    anyhow::bail!(
        "could not create a temporary file for {}: all candidate names exist",
        dst.display()
    )
}

/// Publishes a static ion run's outputs into the existing directory `out`:
/// invalidates the previous `summary.json`, replaces the four required CSVs,
/// writes or removes the optional `ions.csv` (per `tally.per_ion`) and the
/// voxel files and `damage_export` (from [`output::damage_export_csv`]), and
/// publishes `summary` last. `summary` is serialized by the caller before any
/// output is touched. Shared by the `lindhard run` command and the Python
/// bindings so both follow one directory-reuse policy.
pub fn publish_static_ion(
    out: &Path,
    summary: String,
    tally: &CliTally,
    report: &IonReport,
    damage_export: Option<String>,
) -> Result<()> {
    let set = OutputSet::begin(out, output::SUMMARY_FILE, summary)?;
    set.write(output::DEPTH_FILE, output::depth_csv(tally))?;
    set.write(output::LATERAL_FILE, output::lateral_csv(report))?;
    set.write(output::DAMAGE_FILE, output::damage_csv(report))?;
    set.write(output::ENERGY_FILE, output::energy_csv(report))?;
    set.reconcile_optional(output::ENERGY_SPLIT_FILE, output::energy_split_csv(report))?;
    set.write(output::NRT_FILE, output::nrt_csv(report))?;
    set.reconcile_optional(
        output::DAMAGE_BY_ELEMENT_FILE,
        output::damage_by_element_csv(report),
    )?;
    set.write(output::ESCAPES_FILE, output::escapes_csv(report))?;
    set.reconcile_optional(
        output::IONS_FILE,
        tally.per_ion.then(|| output::ions_csv(tally)),
    )?;
    let voxel = tally.voxel.as_ref().map(|v| v.report());
    set.reconcile_optional(output::VOXEL_CSV_FILE, voxel.as_ref().map(|r| r.to_csv()))?;
    set.reconcile_optional(output::VOXEL_VTK_FILE, voxel.as_ref().map(|r| r.to_vtk()))?;
    set.reconcile_optional(output::DAMAGE_EXPORT_FILE, damage_export)?;
    // Last, so the summary describes the completed output set.
    set.publish()
}

/// Publishes an electron run's outputs into the existing directory `out`:
/// invalidates the previous `electron_summary.json`, replaces the escape
/// spectra and table CSVs, writes or removes the CSV of each optional tally
/// and publishes `summary` last. `summary` is serialized by the caller before
/// any output is touched. Shared by the `lindhard run` command and the Python
/// bindings so both follow one directory-reuse policy.
pub fn publish_electron(
    out: &Path,
    summary: String,
    r: &ResolvedElectron,
    sim: &ElectronSimulation,
) -> Result<()> {
    let set = OutputSet::begin(out, electron::SUMMARY_FILE, summary)?;
    set.write(electron::SPECTRA_FILE, electron::spectra_csv(&sim.report))?;
    set.write(electron::TABLES_FILE, electron::tables_csv(r, sim))?;
    set.reconcile_optional(
        electron::CARTESIAN_FILE,
        electron::cartesian_csv(&sim.report),
    )?;
    set.reconcile_optional(
        electron::CYLINDRICAL_FILE,
        electron::cylindrical_csv(&sim.report),
    )?;
    set.reconcile_optional(
        electron::CHARGE_CARTESIAN_FILE,
        electron::charge_cartesian_csv(&sim.report),
    )?;
    set.reconcile_optional(
        electron::CHARGE_CYLINDRICAL_FILE,
        electron::charge_cylindrical_csv(&sim.report),
    )?;
    set.reconcile_optional(electron::PSF_PROFILE_FILE, electron::psf_profile_csv(sim))?;
    set.reconcile_optional(
        electron::PHOTON_SPECTRA_FILE,
        electron::photon_spectra_csv(&sim.report),
    )?;
    set.reconcile_optional(
        electron::DEPTH_DOSE_FILE,
        electron::depth_dose_csv(&sim.report),
    )?;
    set.reconcile_optional(
        electron::TRANSMISSION_FILE,
        electron::transmission_csv(&sim.report),
    )?;
    set.reconcile_optional(
        electron::PSF_PARAMETERS_FILE,
        electron::psf_parameters_csv(sim),
    )?;
    set.reconcile_optional(
        electron::EXPOSURE_FILE,
        electron::exposure_histogram_csv(sim),
    )?;
    set.reconcile_optional(
        electron::DAMAGE_EXPORT_FILE,
        electron::damage_export_csv(r, sim),
    )?;
    // Last, so the summary describes the completed output set.
    set.publish()
}

/// Publishes a dynamic run's outputs into the existing directory `out`:
/// invalidates the previous `dynamic_summary.json`, replaces the steps and
/// composition CSVs and publishes `summary` last. `summary` is serialized by
/// the caller before any output is touched. Shared by the `lindhard run`
/// command and the Python bindings so both follow one directory-reuse policy.
pub fn publish_dynamic(out: &Path, summary: String, d: &DynamicSimulation) -> Result<()> {
    let set = OutputSet::begin(out, output::DYNAMIC_SUMMARY_FILE, summary)?;
    set.write(output::DYNAMIC_STEPS_FILE, output::dynamic_steps_csv(d))?;
    set.write(
        output::DYNAMIC_COMPOSITION_FILE,
        output::dynamic_composition_csv(d),
    )?;
    // Last, so the summary describes the completed output set.
    set.publish()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dir(name: &str) -> PathBuf {
        let d =
            std::env::temp_dir().join(format!("lindhard-publish-{}-{name}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn begin_removes_old_summary_and_publish_writes_new() {
        let d = dir("ok");
        std::fs::write(d.join("s.json"), "old").unwrap();
        let o = OutputSet::begin(&d, "s.json", "new".into()).unwrap();
        assert!(!d.join("s.json").exists());
        o.write("a.csv", "x".into()).unwrap();
        o.publish().unwrap();
        assert_eq!(std::fs::read_to_string(d.join("s.json")).unwrap(), "new");
        assert!(!d.join(".s.json.tmp").exists());
    }

    #[test]
    fn begin_failure_names_path_and_changes_nothing() {
        let d = dir("begin-fail");
        std::fs::create_dir_all(d.join("s.json/inner")).unwrap();
        std::fs::write(d.join("a.csv"), "keep").unwrap();
        let e = OutputSet::begin(&d, "s.json", "new".into()).err().unwrap();
        assert!(format!("{e:#}").contains("s.json"));
        assert_eq!(std::fs::read_to_string(d.join("a.csv")).unwrap(), "keep");
    }

    #[test]
    fn failed_publish_leaves_no_final_summary_or_temp() {
        let d = dir("publish-fail");
        let o = OutputSet::begin(&d, "s.json", "new".into()).unwrap();
        // A directory at the destination makes the rename fail.
        std::fs::create_dir_all(d.join("s.json/inner")).unwrap();
        assert!(o.publish().is_err());
        assert!(!d.join(".s.json.tmp").exists());
        assert!(d.join("s.json").is_dir());
    }

    #[test]
    fn publish_preserves_preexisting_temp_name_file() {
        let d = dir("tmp-collision");
        let o = OutputSet::begin(&d, "s.json", "new".into()).unwrap();
        std::fs::write(d.join(".s.json.tmp"), "user data").unwrap();
        o.publish().unwrap();
        assert_eq!(std::fs::read_to_string(d.join("s.json")).unwrap(), "new");
        assert_eq!(
            std::fs::read_to_string(d.join(".s.json.tmp")).unwrap(),
            "user data"
        );
    }

    #[test]
    fn failed_publish_does_not_delete_preexisting_temp_name_file() {
        let d = dir("tmp-collision-fail");
        let o = OutputSet::begin(&d, "s.json", "new".into()).unwrap();
        std::fs::write(d.join(".s.json.tmp"), "user data").unwrap();
        std::fs::create_dir_all(d.join("s.json/inner")).unwrap();
        assert!(o.publish().is_err());
        assert_eq!(
            std::fs::read_to_string(d.join(".s.json.tmp")).unwrap(),
            "user data"
        );
    }

    #[cfg(unix)]
    #[test]
    fn publish_does_not_follow_symlink_at_temp_name() {
        let d = dir("tmp-symlink");
        let target = d.join("victim.txt");
        std::fs::write(&target, "precious").unwrap();
        std::os::unix::fs::symlink(&target, d.join(".s.json.tmp")).unwrap();
        let o = OutputSet::begin(&d, "s.json", "new".into()).unwrap();
        o.publish().unwrap();
        assert_eq!(std::fs::read_to_string(&target).unwrap(), "precious");
        assert_eq!(std::fs::read_to_string(d.join("s.json")).unwrap(), "new");
        assert!(d
            .join(".s.json.tmp")
            .symlink_metadata()
            .unwrap()
            .is_symlink());
    }

    #[cfg(unix)]
    #[test]
    fn publish_does_not_follow_dangling_symlink_at_temp_name() {
        let d = dir("tmp-dangling");
        let target = d.join("not-created.txt");
        std::os::unix::fs::symlink(&target, d.join(".s.json.tmp")).unwrap();
        let o = OutputSet::begin(&d, "s.json", "new".into()).unwrap();
        o.publish().unwrap();
        assert!(!target.exists());
        assert_eq!(std::fs::read_to_string(d.join("s.json")).unwrap(), "new");
    }

    const INPUT: &str = r#"
[beam]
ion = "B"
energy_ev = 5000.0

[target]
substrate = "Si"

[physics]
primary_cutoff_ev = 5.0
recoil_cutoff_ev = 2.0
[physics.energies.Si]
e_d_ev = 15.0

[run]
ions = 5
seed = 1
"#;

    /// Runs a tiny simulation and returns its serialized summary and parts.
    fn sim(per_ion: bool) -> (String, crate::sim::Simulation) {
        let text = format!("{INPUT}\n[tally]\nper_ion = {per_ion}\n");
        let input = lindhard::input::Input::from_toml_str(&text).unwrap();
        let r = input.resolve().unwrap();
        let s = crate::sim::simulate(&r, Some(1)).unwrap();
        let summary =
            output::summary_json(&r, &s.table, &s.tally, &s.report, &s.crystals, s.info).unwrap();
        (summary, s)
    }

    const CSVS: [&str; 5] = [
        output::DEPTH_FILE,
        output::LATERAL_FILE,
        output::DAMAGE_FILE,
        output::ENERGY_FILE,
        output::ESCAPES_FILE,
    ];

    #[test]
    fn static_ion_writes_all_files_and_summary_last() {
        let d = dir("static-ok");
        let (summary, s) = sim(true);
        publish_static_ion(&d, summary.clone(), &s.tally, &s.report, None).unwrap();
        for n in CSVS.iter().chain(&[output::IONS_FILE]) {
            assert!(d.join(n).is_file(), "{n}");
        }
        assert_eq!(
            std::fs::read_to_string(d.join(output::SUMMARY_FILE)).unwrap(),
            summary
        );
    }

    #[test]
    fn static_ion_removes_stale_ions_csv_and_keeps_unrelated_files() {
        let d = dir("static-stale");
        let (sum1, s1) = sim(true);
        publish_static_ion(&d, sum1, &s1.tally, &s1.report, None).unwrap();
        std::fs::write(d.join("notes.txt"), "mine").unwrap();
        let (sum2, s2) = sim(false);
        publish_static_ion(&d, sum2, &s2.tally, &s2.report, None).unwrap();
        assert!(!d.join(output::IONS_FILE).exists());
        assert!(d.join(output::SUMMARY_FILE).is_file());
        assert_eq!(
            std::fs::read_to_string(d.join("notes.txt")).unwrap(),
            "mine"
        );
    }

    #[test]
    fn static_ion_failed_csv_leaves_no_summary_on_reused_dir() {
        let d = dir("static-fail");
        let (sum, s) = sim(true);
        publish_static_ion(&d, sum.clone(), &s.tally, &s.report, None).unwrap();
        // Obstruct a later required CSV with a directory.
        std::fs::remove_file(d.join(output::DAMAGE_FILE)).unwrap();
        std::fs::create_dir(d.join(output::DAMAGE_FILE)).unwrap();
        let e = publish_static_ion(&d, sum, &s.tally, &s.report, None).unwrap_err();
        assert!(format!("{e:#}").contains(output::DAMAGE_FILE));
        assert!(!d.join(output::SUMMARY_FILE).exists());
    }

    #[test]
    fn static_ion_failed_invalidation_changes_no_csv() {
        let d = dir("static-invalidate");
        let (sum, s) = sim(true);
        for n in CSVS {
            std::fs::write(d.join(n), "old").unwrap();
        }
        std::fs::create_dir_all(d.join(output::SUMMARY_FILE).join("inner")).unwrap();
        let e = publish_static_ion(&d, sum, &s.tally, &s.report, None).unwrap_err();
        assert!(format!("{e:#}").contains(output::SUMMARY_FILE));
        for n in CSVS {
            assert_eq!(std::fs::read_to_string(d.join(n)).unwrap(), "old", "{n}");
        }
    }

    /// A tiny dynamic run and its serialized summary.
    fn dyn_sim() -> (String, crate::dynamic::DynamicSimulation) {
        let text = format!("{INPUT}\n[dynamic]\nfluence_cm2 = 1.0e14\nions_per_step = 5\n");
        let input = lindhard::input::Input::from_toml_str(&text).unwrap();
        let r = input.resolve().unwrap();
        let d = crate::dynamic::simulate_dynamic(&r, Some(1)).unwrap();
        (output::dynamic_summary_json(&r, &d).unwrap(), d)
    }

    #[test]
    fn dynamic_writes_all_files_and_summary_last() {
        let d = dir("dyn-ok");
        let (summary, sim) = dyn_sim();
        publish_dynamic(&d, summary.clone(), &sim).unwrap();
        for n in [output::DYNAMIC_STEPS_FILE, output::DYNAMIC_COMPOSITION_FILE] {
            assert!(d.join(n).is_file(), "{n}");
        }
        assert_eq!(
            std::fs::read_to_string(d.join(output::DYNAMIC_SUMMARY_FILE)).unwrap(),
            summary
        );
    }

    #[test]
    fn dynamic_failed_csv_leaves_no_summary_on_reused_dir() {
        let d = dir("dyn-fail");
        let (summary, sim) = dyn_sim();
        publish_dynamic(&d, summary.clone(), &sim).unwrap();
        std::fs::remove_file(d.join(output::DYNAMIC_COMPOSITION_FILE)).unwrap();
        std::fs::create_dir(d.join(output::DYNAMIC_COMPOSITION_FILE)).unwrap();
        let e = publish_dynamic(&d, summary, &sim).unwrap_err();
        assert!(format!("{e:#}").contains(output::DYNAMIC_COMPOSITION_FILE));
        assert!(!d.join(output::DYNAMIC_SUMMARY_FILE).exists());
    }
}
