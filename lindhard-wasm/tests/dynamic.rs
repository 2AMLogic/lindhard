//! [`DynamicSimulation`] against the command line's driver, and the native half
//! of the dynamic native-versus-WASM golden pair (`as_dynamic.golden.json`,
//! also checked by `node/dynamic.test.mjs`).

use lindhard::input::Input;
use lindhard_cli::dynamic::simulate_dynamic;
use lindhard_cli::output::{dynamic_composition_csv, dynamic_steps_csv};
use lindhard_wasm::{DynamicSimulation, Simulation, MAX_IONS};
use serde_json::{json, Value};

/// Fixed steps, erosion and a retention limit.
const FIXED: &str = include_str!("as_dynamic.toml");
const GOLDEN: &str = include_str!("as_dynamic.golden.json");

/// The same run with adaptive steps.
fn adaptive() -> String {
    let t = FIXED.replace(
        "ions_per_step = 250",
        "ions_per_step = 500\nmin_ions_per_step = 10\nmax_change = 0.05",
    );
    assert!(t.contains("max_change"), "the fixture changed");
    t
}

fn finished(toml: &str) -> DynamicSimulation {
    let mut sim = DynamicSimulation::new(toml).unwrap();
    while !sim.done() {
        sim.step().unwrap();
    }
    sim
}

/// A CSV file as the `{"columns", "rows"}` table of a snapshot. Integer fields
/// stay integers and the others are the exact `f64` that was written.
fn csv_table(csv: &str) -> Value {
    let mut lines = csv.lines();
    let columns: Vec<&str> = lines.next().unwrap().split(',').collect();
    let rows: Vec<Vec<Value>> = lines
        .map(|l| {
            l.split(',')
                .map(|f| {
                    if f.is_empty() {
                        Value::Null
                    } else if let Ok(n) = f.parse::<u64>() {
                        json!(n)
                    } else {
                        json!(f.parse::<f64>().unwrap())
                    }
                })
                .collect()
        })
        .collect();
    json!({ "columns": columns, "rows": rows })
}

fn assert_matches_cli(toml: &str) {
    let resolved = Input::from_toml_str(toml).unwrap().resolve().unwrap();
    let cli = simulate_dynamic(&resolved, Some(2)).unwrap();
    let sim = finished(toml);
    // Per-step values and slab compositions, bit for bit.
    assert_eq!(sim.steps(), cli.steps.as_slice());
    // The snapshot, against the files the command line writes.
    let want = json!({
        "rejected_attempts": cli.rejected_attempts,
        "steps": csv_table(&dynamic_steps_csv(&cli)),
        "composition": csv_table(&dynamic_composition_csv(&cli)),
    });
    assert_eq!(sim.snapshot_json().unwrap(), want.to_string());
    // The run does what the fixture is for.
    let last = cli.steps.last().unwrap();
    assert!(last.step > 1);
    assert!(last.recession_m > 0.0, "erosion does nothing");
    assert!(
        last.re_emitted_m2.values().sum::<f64>() > 0.0,
        "the retention limit does nothing"
    );
}

#[test]
fn fixed_steps_equal_the_cli() {
    assert_matches_cli(FIXED);
}

#[test]
fn adaptive_steps_equal_the_cli() {
    assert_matches_cli(&adaptive());
}

#[test]
fn step_after_done_runs_nothing() {
    let mut sim = finished(FIXED);
    let before = sim.snapshot_json().unwrap();
    let steps = sim.steps().len() as u32 - 1;
    assert_eq!(sim.step(), Ok(steps));
    assert!(sim.done());
    assert_eq!(sim.snapshot_json().unwrap(), before);
}

/// Fixed steps do not cap removals, so a fluence that depletes a slab by more
/// than it holds is a transport failure part way through the run.
#[test]
fn a_failed_step_keeps_the_accepted_ones() {
    let toml = FIXED
        .replace("erosion = true", "erosion = false")
        .replace("fluence_cm2 = 1.0e16", "fluence_cm2 = 2.0e16");
    let mut sim = DynamicSimulation::new(&toml).unwrap();
    let (error, accepted) = loop {
        let before = sim.snapshot_json().unwrap();
        match sim.step() {
            Ok(_) => assert!(!sim.done(), "the run did not fail"),
            Err(e) => break (e, before),
        }
    };
    assert!(sim.steps().len() > 1, "no step was accepted before {error}");
    assert!(error.starts_with("fluence step "), "{error}");
    assert!(error.contains("composition update failed"), "{error}");
    assert_eq!(sim.snapshot_json().unwrap(), accepted);
    assert_eq!(sim.step(), Err(error));
    assert_eq!(sim.snapshot_json().unwrap(), accepted);
}

#[test]
fn inputs_the_session_rejects() {
    let err = |toml: &str| DynamicSimulation::new(toml).unwrap_err();
    let static_input = FIXED.split("[dynamic]").next().unwrap();
    assert_eq!(
        err(static_input),
        "the input has no [dynamic] section; use Simulation"
    );
    assert!(Simulation::new(FIXED, 0, 10)
        .unwrap_err()
        .contains("use DynamicSimulation"));
    let too_many = FIXED.replace("ions = 2000", &format!("ions = {}", MAX_IONS + 1));
    assert!(err(&too_many).contains("run.ions"), "{}", err(&too_many));
}

/// The record the two builds are compared through.
fn record() -> Value {
    let sim = finished(FIXED);
    let last = sim.steps().last().unwrap();
    let retained: f64 = last
        .slabs
        .iter()
        .flat_map(|s| &s.inventory)
        .filter(|&&(z, _)| z == 33)
        .map(|&(_, a)| a * 1e-4)
        .sum();
    json!({
        "steps": last.step,
        "ions": last.ions_done,
        "sputtered": last.cumulative.sputtered_total(),
        "backscattered": last.cumulative.backscattered,
        "recession_nm": last.recession_m / 1e-9,
        "retained_as_cm2": retained,
    })
}

/// Tolerance (see `parity.rs`, "Tolerance"): the two builds' libm may differ in
/// the last bit, after which the cascades diverge into statistically equivalent
/// ones. The step and ion counts are fixed by the input and must be equal; a
/// count `N` may differ by its Poisson scatter `sqrt(N)`; the recession and the
/// retained As, sums over the sputtered and implanted atoms, by the same
/// relative scatter as the sputtered count.
#[test]
fn native_matches_the_golden_record() {
    let want: Value = serde_json::from_str(GOLDEN).unwrap();
    let got = record();
    let f = |v: &Value, k: &str| v[k].as_f64().unwrap();
    for k in ["steps", "ions"] {
        assert_eq!(f(&got, k), f(&want, k), "{k}");
    }
    for k in ["sputtered", "backscattered"] {
        assert!(
            (f(&got, k) - f(&want, k)).abs() <= f(&want, k).sqrt(),
            "{k}: {got} vs {want}"
        );
    }
    let relative = 1.0 / f(&want, "sputtered").sqrt();
    for k in ["recession_nm", "retained_as_cm2"] {
        assert!(
            (f(&got, k) - f(&want, k)).abs() <= relative * f(&want, k),
            "{k}: {got} vs {want}"
        );
    }
}

/// Prints the golden file: `cargo test -p lindhard-wasm --test dynamic record
/// -- --ignored --nocapture`.
#[test]
#[ignore = "prints the golden file"]
fn record_golden() {
    println!("{}", serde_json::to_string_pretty(&record()).unwrap());
}
