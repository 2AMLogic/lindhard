//! Run an electron input with the bremsstrahlung channel on and report the
//! point-detector yield toward one direction (issue #566; the estimator is in
//! `point_detector/mod.rs`). Used by
//! `validation/experiments/bremsstrahlung.py --run --detector`.
//!
//! ```text
//! brems_point_detector INPUT.toml --window LO HI [--exclude A B]... [--aperture | --lines]
//! ```
//!
//! `LO`, `HI`, `A` and `B` are photon energies in eV. The detector is at 45
//! degrees from the front-face normal at azimuth 0, and the ring is 40 to 50
//! degrees. The input must be one material filling the half space, with a
//! point beam at the origin without divergence. `--aperture` scores the
//! energy reaching the entire An et al. detector disk from emission and
//! scattering in an elemental target. With relaxation alone, `--lines` counts
//! characteristic photons in the same disk. All modes print JSON.

#[path = "point_detector/mod.rs"]
mod point_detector;

use std::path::Path;

use lindhard::input::electron::assemble::{self, Engine};
use lindhard::input::electron::ElectronInput;
use lindhard::photon::{PhotonTable, PhotonTransport};
use point_detector::{aperture, Acceptance, PointDetector};

/// Chunks of a run: the batches the standard errors come from.
const BATCHES: u64 = 100;

struct ShellRates {
    first_positive_ev: Option<f64>,
    beam_rows: [[f64; 2]; 2],
}

fn k_rate_rows(
    shells: &[lindhard::electron::data::ShellChannelTable],
    z: u8,
    beam: f64,
) -> Result<ShellRates, Box<dyn std::error::Error>> {
    let [shell] = shells else {
        return Err("--lines needs exactly the K channel of the target".into());
    };
    if shell.z() != z || shell.subshell() != lindhard::electron::data::Subshell::K {
        return Err("--lines needs the K channel of the target".into());
    }
    let energies = shell.table().energy_ev();
    let rates = shell.table().inverse_mfp_per_m();
    let upper = energies
        .partition_point(|e| *e < beam)
        .min(energies.len() - 1);
    let lower = upper.saturating_sub(1);
    let first_active_ev = rates.iter().position(|r| *r > 0.0).map(|i| energies[i]);
    Ok(ShellRates {
        first_positive_ev: first_active_ev,
        beam_rows: [
            [energies[lower], rates[lower]],
            [energies[upper], rates[upper]],
        ],
    })
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let usage =
        "brems_point_detector INPUT.toml --window LO HI [--exclude A B]... [--aperture | --lines]";
    let path = args.next().ok_or(usage)?;
    let mut aperture = false;
    let mut lines = false;
    let mut window = None;
    let mut exclude = Vec::new();
    while let Some(flag) = args.next() {
        let mut number = || -> Result<f64, Box<dyn std::error::Error>> {
            Ok(args.next().ok_or(usage)?.parse()?)
        };
        match flag.as_str() {
            "--aperture" => aperture = true,
            "--lines" => lines = true,
            "--window" => window = Some([number()?, number()?]),
            "--exclude" => exclude.push([number()?, number()?]),
            _ => return Err(usage.into()),
        }
    }
    let path = Path::new(&path);
    let text = std::fs::read_to_string(path)?;
    let input = ElectronInput::from_toml_str(&text)?;
    let r = input.resolve_in(path.parent().unwrap_or(Path::new(".")))?;
    point_detector::validate_setup(&r)?;
    let tables = assemble::material_tables(&r)?;
    let engine = assemble::transport(&r, &tables)?;
    let Engine::Stack(transport) = &engine else {
        return Err("the target must be a layer stack".into());
    };
    let table = PhotonTable::standard();
    let photons = PhotonTransport::new(transport.geometry(), &table)?;
    let mu = |k: f64| photons.attenuation_coefficient(0, k);
    let acceptance = Acceptance {
        window_ev: window.ok_or(usage)?,
        exclude_ev: exclude,
        detector_polar_deg: 45.0,
        detector_azimuth_deg: 0.0,
        ring_deg: [40.0, 50.0],
    };
    let histories = r.input.run.histories;
    if lines != transport.vacancy_relaxation()
        || (lines && (aperture || transport.bremsstrahlung().is_some()))
    {
        return Err("--lines requires vacancy relaxation as the only photon source".into());
    }
    if aperture || lines {
        let components = transport.geometry().layers()[0].material().components();
        if components.len() != 1 {
            return Err("the aperture score requires an elemental target".into());
        }
        let z = components[0].z();
        let atom = table.atom(z).ok_or("missing photon cross sections")?;
        let channel = transport.bremsstrahlung();
        let diagnostics = if lines {
            acceptance.validate_window(0.0)?;
            Some(k_rate_rows(
                &transport.inner_shells()[0],
                z,
                r.input.electron.beam.energy_ev,
            )?)
        } else {
            acceptance.validate_window(
                channel
                    .ok_or("the aperture score requires bremsstrahlung")?
                    .cutoff_ev,
            )?;
            None
        };
        let seed = r.input.run.seed;
        let run = transport.run(
            seed,
            histories,
            histories.div_ceil(BATCHES),
            &r.primary,
            || {
                let tally = aperture::Aperture::new(&acceptance, atom, &mu, seed);
                if lines {
                    tally.line_counts()
                } else {
                    tally
                }
            },
        )?;
        if let Some(rates) = diagnostics {
            let scores = run.tally.sums;
            let result = serde_json::json!({
                "first_positive_shell_row_ev": rates.first_positive_ev,
                "shell_rows_at_beam_ev_per_m": rates.beam_rows,
                "histories": scores.histories, "vacancies": scores.vacancies,
                "emitted": scores.emitted, "collisions": scores.collisions,
                "direct_per_sr": scores.direct, "scattered_per_sr": scores.scattered,
                "history_score_squared": scores.history_score_squared, "z": z, "seed": seed,
                "beam_energy_ev": r.input.electron.beam.energy_ev, "window_ev": acceptance.window_ev,
                "solid_angle_sr": aperture::SOLID_ANGLE_SR,
            });
            println!("{result}");
            return Ok(());
        }
        let channel = channel.expect("checked for the bremsstrahlung score");
        println!(
            "{}",
            serde_json::json!({
                "format": "lindhard-brems-aperture/1",
                "version": lindhard::VERSION,
                "seed": seed,
                "z": z,
                "beam_energy_ev": r.input.electron.beam.energy_ev,
                "brems_model": channel.model,
                "cutoff_ev": channel.cutoff_ev,
                "window_ev": acceptance.window_ev,
                "exclude_ev": acceptance.exclude_ev,
                "incidence_deg": r.input.electron.beam.tilt_deg,
                "beam_azimuth_deg": r.input.electron.beam.azimuth_deg,
                "detector_polar_deg": acceptance.detector_polar_deg,
                "detector_azimuth_deg": acceptance.detector_azimuth_deg,
                "solid_angle_sr": aperture::SOLID_ANGLE_SR,
                "radius_m": aperture::RADIUS_M,
                "sums": run.tally.sums,
            })
        );
        return Ok(());
    }
    let run = transport.run(
        r.input.run.seed,
        histories,
        histories.div_ceil(BATCHES),
        &r.primary,
        || PointDetector::new(&acceptance, &mu),
    )?;
    let out = serde_json::json!({
        "format": "lindhard-brems-point-detector/1",
        "version": lindhard::VERSION,
        "histories": histories,
        "seed": r.input.run.seed,
        "brems_model": transport.bremsstrahlung().map(|b| b.model),
        "cutoff_ev": transport.bremsstrahlung().map(|b| b.cutoff_ev),
        "ring_solid_angle_sr": acceptance.ring_solid_angle_sr(),
        "batches": run.tally.into_batches(),
    });
    println!("{out}");
    Ok(())
}
