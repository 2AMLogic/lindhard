//! Native CLI equivalence, cross-platform golden and step/drain contracts.
//! The native golden uses one binomial standard deviation for a primary fate
//! count and one measured standard error for the first layer's mean deposit.
//! The incident budget is an exactly representable sum. See tests/parity.rs
//! for why different platform math can send a cascade down a different path.

use std::path::Path;

use lindhard::input::electron::ElectronInput;
use lindhard_wasm::{ElectronSimulation, Simulation};
use serde_json::{json, Value};

const INPUT: &str = include_str!("electron.toml");
const ELF: &[u8] = include_bytes!("../../examples/electron/synthetic_plasmon_elf.toml");
const PATH: &str = "synthetic_plasmon_elf.toml";
const EMPTY: &str = r#"{"histories":[]}"#;

fn session(record: u32, points: u32) -> ElectronSimulation {
    ElectronSimulation::set_data_file(PATH, ELF);
    ElectronSimulation::new(INPUT, record, points).unwrap()
}

fn parse(json: &str) -> Value {
    serde_json::from_str(json).unwrap()
}

fn finish(sim: &mut ElectronSimulation, steps: &[u32]) {
    for count in steps.iter().cycle() {
        if sim.done() {
            break;
        }
        sim.step(*count).unwrap();
    }
    assert_eq!(sim.step(u32::MAX).unwrap(), 257);
}

#[test]
fn chunk_boundaries_and_drains_preserve_results() {
    let mut reference = session(40, 160);
    assert_eq!(reference.step(0).unwrap(), 0);
    assert_eq!(parse(&reference.report_json().unwrap())["histories"], 0);
    assert!(reference
        .warnings()
        .iter()
        .any(|s| s.contains("min_energy_ev")));
    finish(&mut reference, &[257]);
    let report = reference.report_json().unwrap();
    let tracks = reference.take_trajectories_json();
    let expected = parse(&tracks);
    let histories = expected["histories"].as_array().unwrap();
    assert_eq!(histories.len(), 40);
    for (index, h) in histories.iter().enumerate() {
        assert_eq!(h["index"], index as u64);
        assert_eq!(h["tracks"][0]["generation"], 0);
        assert!(
            h["tracks"]
                .as_array()
                .unwrap()
                .iter()
                .map(|t| t["points"].as_array().unwrap().len())
                .sum::<usize>()
                <= 160
        );
    }
    assert!(histories.iter().any(|h| h["tracks"][1]["generation"] == 1));
    for steps in [&[17][..], &[250], &[0, 1, 17, 70, 250]] {
        let mut s = session(40, 160);
        let first = s.step(steps[0]).unwrap();
        assert_eq!(first, (steps[0].div_ceil(16) * 16).min(257));
        assert_eq!(parse(&s.report_json().unwrap())["histories"], first);
        finish(&mut s, steps);
        assert_eq!(s.report_json().unwrap(), report);
        assert_eq!(s.take_trajectories_json(), tracks);
        assert_eq!(s.take_trajectories_json(), EMPTY);

        let mut s = session(40, 160);
        let mut drained = Vec::new();
        for count in steps.iter().cycle() {
            s.step(*count).unwrap();
            drained.extend(
                parse(&s.take_trajectories_json())["histories"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .cloned(),
            );
            assert_eq!(s.take_trajectories_json(), EMPTY);
            if s.done() {
                break;
            }
        }
        assert_eq!(&drained, histories);
        assert_eq!(s.report_json().unwrap(), report);
    }
    let mut off = session(0, 160);
    finish(&mut off, &[257]);
    assert_eq!(off.report_json().unwrap(), report);
    assert_eq!(off.take_trajectories_json(), EMPTY);

    let mut capped = session(2, 1);
    capped.step(16).unwrap();
    let limited = parse(&capped.take_trajectories_json());
    assert_eq!(limited["histories"].as_array().unwrap().len(), 2);
    for h in limited["histories"].as_array().unwrap() {
        assert_eq!(h["truncated"], true);
        assert_eq!(h["tracks"].as_array().unwrap().len(), 1);
        assert_eq!(h["tracks"][0]["points"].as_array().unwrap().len(), 1);
    }
}

#[test]
fn complete_tally_and_psf_match_cli() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../examples/electron");
    let input = ElectronInput::from_toml_str(INPUT)
        .unwrap()
        .resolve_in(&dir)
        .unwrap();
    let cli = lindhard_cli::electron::simulate_electron(&input, Some(2), None).unwrap();
    let mut sim = session(3, 20);
    finish(&mut sim, &[17, 250]);
    let mut report = parse(&sim.report_json().unwrap());
    let psf = report.as_object_mut().unwrap().remove("psf").unwrap();
    assert_eq!(psf, parse(&serde_json::to_string(&cli.psf).unwrap()));
    assert!(!psf["report"]["profile"].is_null());
    assert_eq!(psf["report"]["fits"][0]["model"], "DoubleGaussian");
    assert_eq!(psf["errors"], json!([]));
    assert_eq!(
        report.as_object_mut().unwrap().remove("voxel").unwrap(),
        Value::Null
    );
    assert_eq!(report["dose"]["layers"].as_array().unwrap().len(), 2);
    assert!(!report["dose"]["depth"]["energy_ev"]
        .as_array()
        .unwrap()
        .is_empty());
    assert_eq!(report, parse(&serde_json::to_string(&cli.report).unwrap()));
}

#[test]
fn input_errors_are_actionable() {
    let err = |text: &str| ElectronSimulation::new(text, 0, 0).unwrap_err();
    assert!(err("[electron").contains("TOML"));
    assert!(err(include_str!("b_5keV_si.toml")).contains("electron"));
    assert!(Simulation::new(INPUT, 0, 0)
        .unwrap_err()
        .contains("ElectronSimulation"));
    for count in [0, 1_000_001] {
        assert!(
            err(&INPUT.replace("histories = 257", &format!("histories = {count}")))
                .contains("run.histories")
        );
    }
    ElectronSimulation::clear_data_files();
    assert!(err(INPUT).contains(PATH));
    ElectronSimulation::set_data_file(PATH, &[0xff]);
    assert!(err(INPUT).contains("UTF-8"));
    ElectronSimulation::set_data_file(PATH, b"energy_ev = []");
    assert!(err(INPUT).contains("optical_elf"));
    let no_source = std::str::from_utf8(ELF)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with("provenance ="))
        .collect::<Vec<_>>()
        .join("\n");
    ElectronSimulation::set_data_file(PATH, no_source.as_bytes());
    assert!(err(INPUT).contains("provenance"));
}

#[test]
fn solid_entry_uses_geometry_and_landing_offset() {
    let (beam, _) = INPUT.split_once("[electron.tally]").unwrap();
    let toml = format!(
        r#"{beam}
[[target.solids]]
shape = "cuboid"
material = "Si"
lo_nm = [12, 10, 20]
hi_nm = [60, 30, 40]

[run]
histories = 2
seed = 11
"#
    );
    ElectronSimulation::set_data_file(PATH, ELF);
    let mut sim = ElectronSimulation::new(&toml, 2, 8).unwrap();
    sim.step(2).unwrap();
    let tracks = parse(&sim.take_trajectories_json());
    assert_eq!(tracks["histories"].as_array().unwrap().len(), 2);
    for h in tracks["histories"].as_array().unwrap() {
        let p = &h["tracks"][0]["points"][0];
        let nm = |i: usize| p[i].as_f64().unwrap() * 1e9;
        assert!((nm(0) - 12.0).abs() < 1e-7);
        assert!((nm(1) - 20.75).hypot(nm(2) - 29.5) <= 0.25);
    }
    let mut miss =
        ElectronSimulation::new(&toml.replace("[0.75, -0.5]", "[200.0, 0.0]"), 2, 8).unwrap();
    assert!(miss.step(2).unwrap_err().contains("outside the target"));
    assert_eq!(miss.step(0).unwrap(), 0);
    assert_eq!(miss.take_trajectories_json(), EMPTY);
}

fn golden_quantities() -> Value {
    let mut sim = session(0, 0);
    finish(&mut sim, &[257]);
    let r = parse(&sim.report_json().unwrap());
    json!({
        "histories": r["histories"],
        "escaped_front": r["fates"]["escaped_front"],
        "incident_ev": r["budget"]["incident_ev"],
        "deposited_ev": r["budget"]["deposited_ev"],
        "deposit_mean_std_err_bound_ev": r["dose"]["layers"].as_array().unwrap().iter()
            .map(|layer| layer["energy_ev"]["std_err"].as_f64().unwrap()).sum::<f64>(),
        "first_layer_ev": r["deposition"]["per_layer_ev"][0],
        "first_layer_mean_std_err_ev": r["dose"]["layers"][0]["energy_ev"]["std_err"]
    })
}

#[test]
fn native_matches_golden() {
    let got = golden_quantities();
    let golden = parse(include_str!("electron.golden.json"));
    let num = |v: &Value, k: &str| v[k].as_f64().unwrap();
    let n = num(&golden, "histories");
    let escaped = num(&golden, "escaped_front");
    assert_eq!(got["histories"], golden["histories"]);
    assert_eq!(got["incident_ev"], golden["incident_ev"]);
    assert!(
        (num(&got, "deposited_ev") - num(&golden, "deposited_ev")).abs()
            <= n * num(&golden, "deposit_mean_std_err_bound_ev")
    );
    assert!((num(&got, "escaped_front") - escaped).abs() <= (escaped * (1.0 - escaped / n)).sqrt());
    assert!(
        (num(&got, "first_layer_ev") - num(&golden, "first_layer_ev")).abs()
            <= n * num(&golden, "first_layer_mean_std_err_ev")
    );
}

#[test]
#[ignore = "prints the native electron golden record"]
fn record_golden() {
    println!(
        "{}",
        serde_json::to_string_pretty(&golden_quantities()).unwrap()
    );
}
