//! Run an electron input with the bremsstrahlung channel on and report the
//! point-detector yield toward one direction (issue #566; the estimator is in
//! `point_detector/mod.rs`). Used by
//! `validation/experiments/bremsstrahlung.py --run --detector`.
//!
//! ```text
//! brems_point_detector INPUT.toml --window LO HI [--exclude A B]...
//! ```
//!
//! `LO`, `HI`, `A` and `B` are photon energies in eV. The detector is at 45
//! degrees from the front-face normal at azimuth 0, and the ring is 40 to 50
//! degrees. The input must be one material filling the half space, with a
//! point beam. Prints JSON.

#[path = "point_detector/mod.rs"]
mod point_detector;

use std::path::Path;

use lindhard::input::electron::assemble::{self, Engine};
use lindhard::input::electron::ElectronInput;
use lindhard::photon::{PhotonTable, PhotonTransport};
use point_detector::{Acceptance, PointDetector};

/// Chunks of a run: the batches the standard errors come from.
const BATCHES: u64 = 100;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let usage = "brems_point_detector INPUT.toml --window LO HI [--exclude A B]...";
    let path = args.next().ok_or(usage)?;
    let mut window = None;
    let mut exclude = Vec::new();
    while let Some(flag) = args.next() {
        let mut number = || -> Result<f64, Box<dyn std::error::Error>> {
            Ok(args.next().ok_or(usage)?.parse()?)
        };
        match flag.as_str() {
            "--window" => window = Some([number()?, number()?]),
            "--exclude" => exclude.push([number()?, number()?]),
            _ => return Err(usage.into()),
        }
    }
    let path = Path::new(&path);
    let text = std::fs::read_to_string(path)?;
    let input = ElectronInput::from_toml_str(&text)?;
    let r = input.resolve_in(path.parent().unwrap_or(Path::new(".")))?;
    if r.layers.len() != 1 {
        return Err("the target must be a single semi-infinite material".into());
    }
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
