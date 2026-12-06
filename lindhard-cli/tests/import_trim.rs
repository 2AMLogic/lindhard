//! CLI tests with a synthetic input written from the 2008 SRIM book, Tables
//! 8-5, 8-6 and 9-1.

use std::path::Path;
use std::process::{Command, Output};

use lindhard::input::Input;

mod common;
use common::scratch;

const TRIM: &str = r#"Synthetic TRIM input
Projectile and run length
2 3.016 2.5E1 17.5 5E1 0.2 25
Calculation mode, seed, reminders
2 749 1
Disk outputs
1 0 1 1 2 10
Target description and counts
"Two films" 3 2
Plot controls
2 10 400
Target atomic numbers and masses
Atom 1 = Si =    14 29
Atom 2 = C = 6 13
Atom 3 = Si =    14 28
Layer columns
Layer units
1 "Film alpha" 500 2.8 1 2 0
2 "Film alpha" 1000 2.4 0 0 1
Layer phases
0 1
Compound corrections
0.9 1
Displacement energies
28 20 24
Lattice binding energies
2 3 1
Surface binding energies
5 6 4
Stopping version
1
"#;

fn run(dir: &Path, input: &str, to_file: bool) -> Output {
    let source = dir.join("TRIM.IN");
    std::fs::write(&source, input).unwrap();
    let mut cli = Command::new(env!("CARGO_BIN_EXE_lindhard"));
    cli.arg("import-trim").arg(source);
    if to_file {
        cli.arg("-o").arg(dir.join("input.toml"));
    }
    cli.output().unwrap()
}

#[test]
fn imports_beam_layers_energies_and_run_then_passes_check() {
    let dir = scratch("mapped");
    let output = run(&dir, &TRIM.replace('\n', "\r\n"), false);
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let text = String::from_utf8(output.stdout).unwrap();
    let input = Input::from_toml_str(&text).unwrap();
    assert_eq!(input.beam.ion, "He");
    assert_eq!(input.beam.mass_amu, Some(3.016));
    assert_eq!(input.beam.energy_ev, Some(25_000.0));
    assert_eq!(input.beam.tilt_deg, 17.5);
    assert!(input.physics.follow_recoils);
    assert_eq!((input.run.ions, input.run.seed), (50, 749));

    let layers = &input.target.layers;
    assert_eq!(layers.len(), 2);
    assert!(input.target.substrate.is_none());
    assert_eq!(
        (layers[0].thickness_nm, layers[1].thickness_nm),
        (50.0, 100.0)
    );
    let materials: Vec<_> = input.materials.values().collect();
    assert_eq!(materials.len(), 2);
    assert_eq!(materials[0].name.as_deref(), Some("Film alpha"));
    assert_eq!(materials[1].name.as_deref(), Some("Film alpha"));
    assert_eq!(materials[0].density_g_cm3, Some(2.8));
    assert_eq!(materials[1].density_g_cm3, Some(2.4));
    assert_eq!(materials[0].elements.len(), 2);
    assert_eq!(materials[1].elements.len(), 1);
    let elements = materials.iter().flat_map(|material| &material.elements);
    for (element, (z, fraction, ed, eb, es)) in elements.zip([
        (14, 1.0, 28.0, 2.0, 5.0),
        (6, 2.0, 20.0, 3.0, 6.0),
        (14, 1.0, 24.0, 1.0, 4.0),
    ]) {
        assert_eq!(element.z, Some(z));
        assert_eq!(element.atom_fraction, Some(fraction));
        assert_eq!(element.e_d_ev, Some(ed));
        assert_eq!(element.e_b_ev, Some(eb));
        assert_eq!(element.e_s_ev, Some(es));
    }

    let file = dir.join("input.toml");
    std::fs::write(&file, text).unwrap();
    let checked = Command::new(env!("CARGO_BIN_EXE_lindhard"))
        .arg("check")
        .arg(file)
        .output()
        .unwrap();
    assert!(
        checked.status.success(),
        "{}",
        String::from_utf8_lossy(&checked.stderr)
    );
    let checked = String::from_utf8_lossy(&checked.stdout);
    assert!(checked.contains(": OK"), "{checked}");
    assert!(checked.contains("layer 0: layer_1"), "{checked}");
    assert!(checked.contains("layer 1: layer_2"), "{checked}");
}

#[test]
fn writes_file_and_warns_for_each_unmapped_field() {
    let dir = scratch("warnings");
    let output = run(&dir, &TRIM.replace("2 749 1", "3 0 1"), true);
    assert!(output.status.success(), "{output:?}");
    assert!(output.stdout.is_empty());
    let input = std::fs::read_to_string(dir.join("input.toml")).unwrap();
    let parsed = Input::from_toml_str(&input).unwrap();
    assert!(parsed.physics.follow_recoils);
    assert_eq!(parsed.run.seed, 716_381);
    let explicit = run(&dir, &TRIM.replace("2 749 1", "3 716381 1"), false);
    assert!(explicit.status.success(), "{explicit:?}");
    assert_eq!(explicit.stdout, input.as_bytes());
    let warnings = String::from_utf8_lossy(&output.stderr);
    for (line, field) in [
        (1, "version banner"),
        (3, "beam Bragg correction"),
        (3, "autosave interval"),
        (5, "calculation type"),
        (5, "random seed: using TRIM's default seed 716381"),
        (5, "reminders"),
        (7, "ranges disk output"),
        (7, "backscattered ions disk output"),
        (7, "transmitted ions disk output"),
        (7, "sputtered atoms disk output"),
        (7, "collisions disk output"),
        (7, "EXYZ disk output"),
        (9, "target description"),
        (11, "plot type"),
        (11, "plot minimum depth"),
        (11, "plot maximum depth"),
        (13, "target atom 1 mass"),
        (14, "target atom 2 mass"),
        (15, "target atom 3 mass"),
        (15, "target atom 3 recoil population: lindhard combines Si recoils with target atom 1 (line 13)"),
        (21, "layer 2 gas phase"),
        (23, "layer 1 compound correction"),
        (23, "layer 2 compound correction"),
        (31, "stopping power version"),
    ] {
        let warning = format!("line {line}: {field}");
        assert!(
            warnings.contains(&warning),
            "missing {warning} in {warnings}"
        );
    }
}

#[test]
fn warns_for_unused_target_atom_fields() {
    let dir = scratch("unused_atom");
    let output = run(&dir, &TRIM.replace("500 2.8 1 2 0", "500 2.8 1 0 0"), false);
    assert!(output.status.success(), "{output:?}");
    let warnings = String::from_utf8_lossy(&output.stderr);
    for (line, field) in [
        (14, "atomic number"),
        (25, "displacement energy"),
        (27, "lattice binding energy"),
        (29, "surface binding energy"),
    ] {
        let expected = format!("line {line}: target atom 2 {field}");
        assert!(
            warnings.contains(&expected),
            "missing {expected} in {warnings}"
        );
    }
}

#[test]
fn supports_quick_mode_without_the_optional_reminders_field() {
    let dir = scratch("quick");
    let output = run(&dir, &TRIM.replace("2 749 1", "1 749"), false);
    assert!(output.status.success(), "{output:?}");
    let input = Input::from_toml_str(&String::from_utf8(output.stdout).unwrap()).unwrap();
    assert!(!input.physics.follow_recoils);
    assert!(!String::from_utf8_lossy(&output.stderr).contains("reminders"));
}

#[test]
fn accepts_upper_control_limits_and_warns_for_specialized_mode() {
    let dir = scratch("control_limits");
    let text = TRIM
        .replace("5E1 0.2 25", "9999999 0.2 3.2E4")
        .replace("2 749 1", "7 999999999")
        .replace("2 10 400", "5 10 400");
    let output = run(&dir, &text, false);
    assert!(output.status.success(), "{output:?}");
    let parsed = Input::from_toml_str(std::str::from_utf8(&output.stdout).unwrap()).unwrap();
    assert_eq!((parsed.run.ions, parsed.run.seed), (9_999_999, 999_999_999));
    assert!(parsed.physics.follow_recoils);
    assert!(String::from_utf8_lossy(&output.stderr).contains("calculation type: 7"));
}

#[test]
fn reads_both_fixed_width_and_hand_spaced_atom_labels() {
    let dir = scratch("atom_labels");
    let original = run(&dir, TRIM, false);
    assert!(original.status.success(), "{original:?}");
    for label in ["A=B=CUSTOMNAME ", "Atom X=123=999", "Atom 1 = S = "] {
        let text = TRIM.replace("Atom 1 = Si =    ", label);
        let output = run(&dir, &text, false);
        assert!(output.status.success(), "{label:?}: {output:?}");
        assert_eq!(output.stdout, original.stdout, "{label:?}");
    }
}

#[test]
fn bad_input_reports_its_line_and_leaves_output_untouched() {
    let dir = scratch("invalid");
    let file = dir.join("input.toml");
    for (text, line) in [
        (TRIM.lines().take(30).collect::<Vec<_>>().join("\n"), 31),
        (TRIM.replace("2.5E1", "negative"), 3),
        (TRIM.replace("5E1 0.2", "10000000 0.2"), 3),
        (TRIM.replace("0.2 25", "0.2 0.5"), 3),
        (TRIM.replace("0.2 25", "0.2 32001"), 3),
        (TRIM.replace("0.2 25", "0.2 0"), 3),
        (TRIM.replace("2 749 1", "0 749 1"), 5),
        (TRIM.replace("2 749 1", "8 749 1"), 5),
        (TRIM.replace("2 749 1", "2 1000000000 1"), 5),
        (TRIM.replace("1 0 1 1 2 10", "-1 0 1 1 2 10"), 7),
        (TRIM.replace("1 0 1 1 2 10", "1 2 1 1 2 10"), 7),
        (TRIM.replace("1 0 1 1 2 10", "1 0 1.5 1 2 10"), 7),
        (TRIM.replace("1 0 1 1 2 10", "1 0 1 -1 2 10"), 7),
        (TRIM.replace("1 0 1 1 2 10", "1 0 1 1 3 10"), 7),
        (TRIM.replace("1 0 1 1 2 10", "1 0 1 1 2 -1"), 7),
        (TRIM.replace("2 10 400", "6 10 400"), 11),
        (
            TRIM.replace("Stopping version\n1", "Stopping version\n2"),
            31,
        ),
        (TRIM.replace("14 29", "14 29 88"), 13),
        (
            TRIM.replace(
                "2 \"Film alpha\" 1000 2.4 0 0 1",
                "2 \"Film alpha\" 1000 2.4 0 1",
            ),
            19,
        ),
        (format!("{TRIM}2 9 5\n"), 32),
    ] {
        for to_file in [false, true] {
            std::fs::write(&file, "existing output").unwrap();
            let output = run(&dir, &text, to_file);
            let stderr = String::from_utf8_lossy(&output.stderr);
            assert!(!output.status.success(), "{output:?}");
            assert!(stderr.contains(&format!("line {line}:")), "{stderr}");
            assert!(output.stdout.is_empty());
            assert_eq!(std::fs::read_to_string(&file).unwrap(), "existing output");
        }
    }
}
