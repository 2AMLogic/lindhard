//! Tests for the electron input module.

use std::path::{Path, PathBuf};

use super::*;
use crate::electron::inelastic::{FitWeighting, MerminFitOptions, PennAlgorithm, MAX_OSCILLATORS};
use crate::electron::secondary::{KieftBoschOptions, SecondaryModel};
use crate::electron::transport::BoundaryModel;
use crate::geometry::Geometry;
use crate::input::{InputError, Target};
use crate::tally::{PsfModel, PsfNormalization};

const ELF: &str = "material = \"synthetic\"\nprovenance = \"synthetic test ELF\"\n\
                   energy_ev = [1.0, 10.0, 100.0]\nelf = [0.1, 1.0, 0.1]\n";

fn dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!(
        "lindhard-electron-input-{name}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn dir_with_elf(name: &str) -> PathBuf {
    let d = dir(name);
    std::fs::write(d.join("elf.toml"), ELF).unwrap();
    d
}

fn resolve(base_dir: &Path, text: &str) -> Result<ResolvedElectron, InputError> {
    ElectronInput::from_toml_str(text)?.resolve_in(base_dir)
}

const GOOD: &str = r#"
[electron.beam]
energy_ev = 1000.0

[electron.transport]
cutoff_ev = 20.0

[electron.elastic]
potential = "thomas-fermi-yukawa"

[electron.materials.Si]
optical_elf = "elf.toml"

[target]
substrate = "Si"

[run]
histories = 10
seed = 1
"#;

#[test]
fn detects_electron_documents() {
    assert!(ElectronInput::is_electron_toml(GOOD));
    assert!(!ElectronInput::is_electron_toml("[beam]\nion = \"B\"\n"));
}

#[test]
fn resolves_and_echoes_defaults() {
    let d = dir_with_elf("good");
    let r = resolve(&d, GOOD).unwrap();
    assert_eq!(r.layers.len(), 1);
    assert_eq!(
        r.materials[0].optical_elf.provenance(),
        "synthetic test ELF"
    );
    assert_eq!(r.materials[0].optical_elf_file.sha256.len(), 64);
    assert_eq!(r.input.electron.tables.max_energy_ev, Some(1000.0));
    assert_eq!(r.input.electron.tally.escape_energy_max_ev, Some(1000.0));
    assert_eq!(r.inelastic, PennAlgorithm::SinglePole);
    assert_eq!(*r.table_energy_ev.last().unwrap(), 1000.0);
    // The echo round-trips through TOML.
    let back = ElectronInput::from_toml_str(&r.input.to_toml_string().unwrap()).unwrap();
    assert_eq!(back, r.input);
}

#[test]
fn bremsstrahlung_cutoff_warning_accounts_for_entry_potential() {
    let d = dir_with_elf("brems-cutoff");
    let text = format!("{GOOD}\n[electron.bremsstrahlung]\ncutoff_ev = 1000.0\n");
    let warns = |text: &str| {
        resolve(&d, text)
            .unwrap()
            .warnings
            .iter()
            .any(|warning| warning.starts_with("electron.bremsstrahlung.cutoff_ev:"))
    };
    assert!(warns(&text));

    let band = r#"band = { kind = "metal", fermi_ev = 5.0, work_function_ev = 4.0, provenance = "synthetic test band" }"#;
    let barrier = text
        .replace(
            "cutoff_ev = 20.0",
            "cutoff_ev = 20.0\nboundary = \"step-barrier\"",
        )
        .replace(
            "optical_elf = \"elf.toml\"",
            &format!("optical_elf = \"elf.toml\"\n{band}"),
        );
    assert!(!warns(&barrier));
    assert!(warns(
        &barrier.replace("cutoff_ev = 1000.0", "cutoff_ev = 1009.0")
    ));
}

#[test]
fn data_without_provenance_is_refused() {
    let d = dir("noprov");
    std::fs::write(d.join("elf.toml"), ELF.replace("synthetic test ELF", " ")).unwrap();
    let e = ElectronInput::from_toml_str(GOOD)
        .unwrap()
        .resolve_in(&d)
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("electron.materials.Si.optical_elf") && e.contains("provenance"),
        "{e}"
    );
    // Band parameters without a provenance are refused too.
    std::fs::write(d.join("elf.toml"), ELF).unwrap();
    let text = GOOD.replace(
        "optical_elf = \"elf.toml\"",
        "optical_elf = \"elf.toml\"\nband = { kind = \"metal\", fermi_ev = 5.0, \
         work_function_ev = 4.0, provenance = \"\" }",
    );
    let e = ElectronInput::from_toml_str(&text)
        .unwrap()
        .resolve_in(&d)
        .unwrap_err()
        .to_string();
    assert!(e.contains("electron.materials.Si.band"), "{e}");
}

#[test]
fn metal_band_takes_an_optional_valence_binding() {
    let d = dir_with_elf("valence-binding");
    let resolve_band = |band: &str| {
        let text = GOOD.replace(
            "optical_elf = \"elf.toml\"",
            &format!("optical_elf = \"elf.toml\"\nband = {band}"),
        );
        resolve(&d, &text)
    };
    // Absent: no binding, and the echo has no such key.
    let r = resolve_band(
        "{ kind = \"metal\", fermi_ev = 5.0, work_function_ev = 4.0, provenance = \"p\" }",
    )
    .unwrap();
    assert_eq!(
        r.materials[0].band.as_ref().unwrap().valence_binding_ev(),
        None
    );
    assert!(!r
        .input
        .to_toml_string()
        .unwrap()
        .contains("valence_binding_ev"));
    for band in [
        "{ kind = \"metal\", fermi_ev = 5.0, work_function_ev = 4.0, valence_binding_ev = 7.5, \
         provenance = \"p\" }",
        "{ kind = \"free-electron-metal\", valence_electrons_per_atom = 1.0, \
         work_function_ev = 4.0, valence_binding_ev = 7.5, provenance = \"p\" }",
    ] {
        let r = resolve_band(band).unwrap();
        assert_eq!(
            r.materials[0].band.as_ref().unwrap().valence_binding_ev(),
            Some(7.5)
        );
        let back = ElectronInput::from_toml_str(&r.input.to_toml_string().unwrap()).unwrap();
        assert_eq!(back, r.input);
    }
    // Refused: a negative binding, and any binding on an insulator.
    let e = resolve_band(
        "{ kind = \"metal\", fermi_ev = 5.0, work_function_ev = 4.0, valence_binding_ev = -1.0, \
         provenance = \"p\" }",
    )
    .unwrap_err()
    .to_string();
    assert!(e.contains("electron.materials.Si.band"), "{e}");
    assert!(resolve_band(
        "{ kind = \"insulator\", valence_band_width_ev = 6.0, band_gap_ev = 3.0, \
         affinity_ev = 1.0, valence_binding_ev = 1.0, provenance = \"p\" }",
    )
    .is_err());
}

#[test]
fn errors_name_the_field() {
    let d = dir_with_elf("errors");
    let bad = |text: &str| resolve(&d, text).unwrap_err().to_string();
    let e = bad(&GOOD.replace("cutoff_ev = 20.0", "cutoff_ev = -1.0"));
    assert!(e.contains("electron.transport.cutoff_ev"), "{e}");
    let e = bad(&GOOD.replace("[electron.materials.Si]", "[electron.materials.Ge]"));
    assert!(
        e.contains("target.substrate") && e.contains("electron data"),
        "{e}"
    );
    let e = bad(&GOOD.replace(
        "cutoff_ev = 20.0",
        "cutoff_ev = 20.0\nsecondaries = \"kieft-bosch\"",
    ));
    assert!(e.contains("electron.materials.Si.band"), "{e}");
    let e = bad(&GOOD.replace("potential = \"thomas-fermi-yukawa\"", "potential = \"x\""));
    assert!(e.contains("thomas-fermi-yukawa"), "{e}");
    let e = bad(&GOOD.replace(
        "[electron.elastic]",
        "[electron.inelastic]\nmodel = \"penn\"\n[electron.elastic]",
    ));
    assert!(e.contains("electron.inelastic.model"), "{e}");
    let e = bad(&GOOD.replace("energy_ev = 1000.0", "energy_kev = 1.0"));
    assert!(e.contains("energy_kev"), "{e}");
    let e = bad(&GOOD.replace(
        "potential = \"thomas-fermi-yukawa\"",
        "potential = \"thomas-fermi-yukawa\"\n[electron.elastic.correlation_polarization.polarizability]\n",
    ));
    assert!(e.contains("no polarizability for Si"), "{e}");
}

/// The three stack shapes — finite layers only, a substrate only and finite
/// layers over a substrate — give the same regions, in order, in the stack
/// and in the layer list, at the nm-to-m depths, and each layer points at
/// its material's entry.
#[test]
fn stack_shapes_build_regions_in_order() {
    let d = dir_with_elf("stack-shapes");
    let text = |target: &str| {
        GOOD.replace(
            "[target]\nsubstrate = \"Si\"\n",
            &format!("[electron.materials.C]\noptical_elf = \"elf.toml\"\n\n{target}"),
        )
    };
    let si = "[[target.layers]]\nmaterial = \"Si\"\nthickness_nm = 10.0\n";
    let c = "[[target.layers]]\nmaterial = \"C\"\nthickness_nm = 2.5\n";
    let substrate = "[target]\nsubstrate = \"Si\"\n";
    let inf = f64::INFINITY;
    let cases = [
        (
            "finite layers only",
            format!("{si}{c}"),
            vec!["Si", "C"],
            vec![0, 1],
            vec![0.0, 10e-9, 12.5e-9],
            Some(12.5e-9),
        ),
        (
            "substrate only",
            substrate.to_string(),
            vec!["Si"],
            vec![0],
            vec![0.0, inf],
            None,
        ),
        (
            "finite layers over a substrate",
            format!("{substrate}{si}{c}"),
            vec!["Si", "C", "Si"],
            vec![0, 1, 0],
            vec![0.0, 10e-9, 12.5e-9, inf],
            None,
        ),
    ];
    for (shape, target, sources, material, faces, back_face) in cases {
        let r = resolve(&d, &text(&target)).unwrap();
        assert_eq!(
            r.layers
                .iter()
                .map(|l| l.source.as_str())
                .collect::<Vec<_>>(),
            sources,
            "{shape}"
        );
        assert_eq!(r.layer_material, material, "{shape}");
        let stack = r.stack().expect("a layer stack");
        assert_eq!(stack.layers().len(), sources.len(), "{shape}");
        assert_eq!(stack.back_face_m(), back_face, "{shape}");
        for (i, l) in stack.layers().iter().enumerate() {
            let at = format!("{shape}: region {i}");
            assert_eq!(l.material().name(), Some(sources[i]), "{at}");
            assert_eq!(l.material(), &r.layers[i].material, "{at}");
            assert_eq!(l.front_m(), faces[i], "{at}");
            assert_eq!(l.back_m(), faces[i + 1], "{at}");
            assert_eq!(r.materials[r.layer_material[i]].name, sources[i], "{at}");
        }
    }
    // A bad thickness names the indexed layer's key.
    let e = resolve(&d, &text(&format!("{si}{}", c.replace("2.5", "-2.5")))).unwrap_err();
    assert_eq!(
        e,
        InputError::Invalid {
            field: "target.layers[1].thickness_nm".to_string(),
            message: "-2.5 nm must be finite and positive".to_string(),
        }
    );
}

/// The `[[target.solids]]` block of an electron input: the regions in
/// listing order, the geometry they build and the material each region
/// points at (#1049).
const SOLIDS: &str = "[[target.solids]]\nshape = \"cuboid\"\nmaterial = \"Si\"\n\
                      lo_nm = [0.0, -500.0, -500.0]\nhi_nm = [30.0, 500.0, 500.0]\n";

/// A one-cuboid electron target resolves to a CSG target: one region per
/// solid, in listing order, each pointing at its material's entry; the beam
/// enters at the centre of the scene's front face; and the echo round-trips.
#[test]
fn solids_target_resolves_regions_in_listing_order() {
    let d = dir_with_elf("solids");
    let text = GOOD.replace("[target]\nsubstrate = \"Si\"\n", SOLIDS);
    let r = resolve(&d, &text).unwrap();
    assert!(matches!(r.target, Target::Csg(_)));
    assert!(r.stack().is_none());
    assert_eq!(
        r.layers
            .iter()
            .map(|l| l.source.as_str())
            .collect::<Vec<_>>(),
        vec!["Si"]
    );
    assert_eq!(r.layer_material, vec![0]);
    let Target::Csg(g) = &r.target else {
        panic!("a CSG target");
    };
    assert_eq!(g.n_regions(), 1);
    assert_eq!(g.n_materials(), 1);
    assert_eq!(g.entry_point(), [0.0, 0.0, 0.0]);
    assert_eq!(g.material(g.material_index(0)), &r.layers[0].material);
    assert_eq!(r.materials[0].name, "Si");
    let (lo, hi) = g.solid(0).bounds();
    assert_eq!(lo, [0.0, -500.0 * 1e-9, -500.0 * 1e-9]);
    assert_eq!(hi, [30.0 * 1e-9, 500.0 * 1e-9, 500.0 * 1e-9]);
    let back = ElectronInput::from_toml_str(&r.input.to_toml_string().unwrap()).unwrap();
    assert_eq!(back, r.input);
}

/// A mask over a block, as the ion example: the mask listed first owns the
/// overlap, and two solids of one material share one material index.
#[test]
fn solids_keep_the_ion_priority_rule_and_share_a_material_index() {
    let d = dir_with_elf("solids-priority");
    let text = GOOD.replace(
        "[target]\nsubstrate = \"Si\"\n",
        "[[target.solids]]\nshape = \"cuboid\"\nmaterial = \"C\"\n\
         lo_nm = [0.0, 0.0, -500.0]\nhi_nm = [40.0, 500.0, 500.0]\n\
         [[target.solids]]\nshape = \"cuboid\"\nmaterial = \"Si\"\n\
         lo_nm = [0.0, -500.0, -500.0]\nhi_nm = [500.0, 500.0, 500.0]\n\
         [electron.materials.C]\noptical_elf = \"elf.toml\"\n",
    );
    let r = resolve(&d, &text).unwrap();
    assert_eq!(
        r.layers
            .iter()
            .map(|l| l.source.as_str())
            .collect::<Vec<_>>(),
        vec!["C", "Si"]
    );
    assert_eq!(r.layer_material, vec![0, 1]);
    let Target::Csg(g) = &r.target else {
        panic!("a CSG target");
    };
    assert_eq!(g.n_regions(), 2);
    // The entry point, (0, 0, 0) nm, is in the mask, which is listed first.
    assert_eq!(g.locate(g.entry_point()), Some(0));
    // The same block split in two solids of one material: one material.
    let split = GOOD.replace(
        "[target]\nsubstrate = \"Si\"\n",
        &format!(
            "{SOLIDS}\
             [[target.solids]]\nshape = \"cuboid\"\nmaterial = \"Si\"\n\
             lo_nm = [30.0, -500.0, -500.0]\nhi_nm = [500.0, 500.0, 500.0]\n"
        ),
    );
    let r = resolve(&d, &split).unwrap();
    assert_eq!(r.layer_material, vec![0, 0]);
    assert_eq!(r.materials.len(), 1);
    assert_eq!(r.layers.len(), 2);
}

/// `[[target.solids]]` together with `target.substrate` (or
/// `[[target.layers]]`) is refused naming `target.solids`: before, the
/// solids were dropped without a message and the run went on the substrate
/// alone.
#[test]
fn solids_with_a_substrate_are_refused_naming_the_key() {
    let d = dir_with_elf("solids-mix");
    for extra in [
        format!("{GOOD}{SOLIDS}"),
        GOOD.replace(
            "[target]\nsubstrate = \"Si\"\n",
            &format!("[[target.layers]]\nmaterial = \"Si\"\nthickness_nm = 10.0\n{SOLIDS}"),
        ),
    ] {
        let e = resolve(&d, &extra).unwrap_err();
        assert_eq!(
            e,
            InputError::Invalid {
                field: "target.solids".to_string(),
                message: "not supported together with [[target.layers]] or \
                          target.substrate; give one target kind"
                    .to_string()
            }
        );
    }
}

/// The step barrier needs the face normal of a stack, so with solids the
/// boundary must be `"transparent"`; any other choice is refused at
/// resolution, naming `electron.transport.boundary`.
#[test]
fn solids_with_a_step_barrier_are_refused_naming_the_boundary_key() {
    let d = dir_with_elf("solids-barrier");
    let text = GOOD
        .replace("[target]\nsubstrate = \"Si\"\n", SOLIDS)
        .replace(
            "cutoff_ev = 20.0",
            "cutoff_ev = 20.0\nboundary = \"step-barrier\"",
        );
    let e = resolve(&d, &text).unwrap_err();
    assert_eq!(
        e,
        InputError::Invalid {
            field: "electron.transport.boundary".to_string(),
            message: "must be \"transparent\" with [[target.solids]]: the step barrier needs \
                      the face normal of a layer stack"
                .to_string()
        }
    );
}

/// The dose tally is per layer of a stack (thickness, areal mass), so with
/// solids `[electron.tally.dose]` is refused naming the key, at resolution
/// and not when the tally is built.
#[test]
fn solids_with_a_dose_tally_are_refused_naming_the_key() {
    let d = dir_with_elf("solids-dose");
    let text = GOOD.replace(
        "[target]\nsubstrate = \"Si\"\n",
        &format!("{SOLIDS}\n[electron.tally.dose]\ntransmission = true\n"),
    );
    let e = resolve(&d, &text).unwrap_err();
    assert_eq!(
        e,
        InputError::Invalid {
            field: "electron.tally.dose".to_string(),
            message: "needs a layer stack: a [[target.solids]] region has no thickness or \
                      areal mass"
                .to_string()
        }
    );
}

/// The solids' own errors name the key the ion input names: a scene whose
/// front-face centre lies in vacuum, and a lone half-space.
#[test]
fn solids_errors_name_the_solid_key() {
    let d = dir_with_elf("solids-errors");
    let text = |solids: &str| GOOD.replace("[target]\nsubstrate = \"Si\"\n", solids);
    let vacuum = "[[target.solids]]\nshape = \"cuboid\"\nmaterial = \"Si\"\n\
                  lo_nm = [0.0, 10.0, -500.0]\nhi_nm = [30.0, 500.0, 500.0]\n\
                  [[target.solids]]\nshape = \"cuboid\"\nmaterial = \"Si\"\n\
                  lo_nm = [0.0, -500.0, -500.0]\nhi_nm = [30.0, -10.0, 500.0]\n";
    let e = resolve(&d, &text(vacuum)).unwrap_err();
    assert_eq!(
        e,
        InputError::Invalid {
            field: "target.solids".to_string(),
            message: "the default entry point [0.0, 0.0, 0.0] (the centre of the scene's \
                      front face) lies in vacuum: no solid contains it"
                .to_string()
        }
    );
    let e = resolve(
        &d,
        &text(&SOLIDS.replace("cuboid", "half_space").replace(
            "lo_nm = [0.0, -500.0, -500.0]\nhi_nm = [30.0, 500.0, 500.0]",
            "normal = [1.0, 0.0, 0.0]\noffset_nm = 30.0",
        )),
    )
    .unwrap_err();
    assert_eq!(
        e,
        InputError::Invalid {
            field: "target.solids[0]".to_string(),
            message: "unbounded: a lone half-space has no back face; bound it with \
                      shape = \"intersection\" or \"difference\" (e.g. with a cuboid), \
                      or use a cuboid"
                .to_string()
        }
    );
}

/// `fermi_energy_ev` sets the inelastic tables of materials without a
/// band; with a band the table takes the band's Fermi energy, so a
/// nonzero value is refused instead of counted twice (#241).
#[test]
fn inelastic_fermi_energy_is_refused_with_a_band() {
    let d = dir_with_elf("fermi-band");
    let fermi = |text: &str, ev: &str| {
        text.replace(
            "[electron.elastic]",
            &format!("[electron.inelastic]\nfermi_energy_ev = {ev}\n[electron.elastic]"),
        )
    };
    let r = resolve(&d, &fermi(GOOD, "1.5")).unwrap();
    assert_eq!(r.inelastic_fermi_ev, 1.5);
    let banded = GOOD.replace(
        "optical_elf = \"elf.toml\"",
        "optical_elf = \"elf.toml\"\nband = { kind = \"metal\", fermi_ev = 5.0, \
         work_function_ev = 4.0, provenance = \"synthetic test band\" }",
    );
    let r = resolve(&d, &fermi(&banded, "0.0")).unwrap();
    assert_eq!(r.inelastic_fermi_ev, 0.0);
    let e = ElectronInput::from_toml_str(&fermi(&banded, "1.5"))
        .unwrap()
        .resolve_in(&d)
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("electron.inelastic.fermi_energy_ev") && e.contains("material Si"),
        "{e}"
    );
}

/// `[electron.materials.<name>.mermin_fit]` (#306): absent gives exactly
/// the default fit options and no echo; given, it resolves, echoes its
/// defaults and round-trips; invalid values, unknown keys and use with
/// another inelastic model are refused naming the key.
#[test]
fn mermin_fit_options_parse_validate_and_resolve() {
    let d = dir_with_elf("mermin-fit");
    let mermin = GOOD.replace(
        "[electron.elastic]",
        "[electron.inelastic]\nmodel = \"mermin-melf\"\n[electron.elastic]",
    );
    let with_fit =
        |base: &str, fit: &str| format!("{base}\n[electron.materials.Si.mermin_fit]\n{fit}\n");
    // Absent: the defaults, and nothing echoed.
    for text in [GOOD, mermin.as_str()] {
        let r = resolve(&d, text).unwrap();
        assert_eq!(r.materials[0].mermin_fit, MerminFitOptions::default());
        assert!(r.input.electron.materials["Si"].mermin_fit.is_none());
        assert!(!r.input.to_toml_string().unwrap().contains("mermin_fit"));
    }
    // Explicit defaults resolve to the same options, and the echo fills
    // in the floor.
    for fit in [
        "",
        "oscillators = 3\nweighting = \"relative\"\nrelative_floor = 0.01",
    ] {
        let r = resolve(&d, &with_fit(&mermin, fit)).unwrap();
        assert_eq!(r.materials[0].mermin_fit, MerminFitOptions::default());
        let echo = r.input.electron.materials["Si"].mermin_fit.clone().unwrap();
        assert_eq!(
            echo,
            MerminFitSpec {
                oscillators: 3,
                weighting: MerminWeightingChoice::Relative,
                relative_floor: Some(0.01),
            }
        );
        let back = ElectronInput::from_toml_str(&r.input.to_toml_string().unwrap()).unwrap();
        assert_eq!(back, r.input);
    }
    let r = resolve(
        &d,
        &with_fit(&mermin, "oscillators = 6\nrelative_floor = 0.05"),
    )
    .unwrap();
    assert_eq!(
        r.materials[0].mermin_fit,
        MerminFitOptions {
            n_oscillators: 6,
            weighting: FitWeighting::Relative { floor: 0.05 },
            ..MerminFitOptions::default()
        }
    );
    let r = resolve(
        &d,
        &with_fit(&mermin, "oscillators = 16\nweighting = \"uniform\""),
    )
    .unwrap();
    assert_eq!(r.materials[0].mermin_fit.n_oscillators, MAX_OSCILLATORS);
    assert_eq!(r.materials[0].mermin_fit.weighting, FitWeighting::Uniform);
    let echo = r.input.electron.materials["Si"].mermin_fit.clone().unwrap();
    assert_eq!(echo.relative_floor, None);
    let back = ElectronInput::from_toml_str(&r.input.to_toml_string().unwrap()).unwrap();
    assert_eq!(back, r.input);
    // Refused, naming the key.
    let bad = |text: &str| resolve(&d, text).unwrap_err().to_string();
    let key = "electron.materials.Si.mermin_fit";
    for (fit, field) in [
        ("oscillators = 0", "oscillators"),
        ("oscillators = 17", "oscillators"),
        ("relative_floor = 0.0", "relative_floor"),
        ("relative_floor = 1.5", "relative_floor"),
        ("relative_floor = nan", "relative_floor"),
        ("relative_floor = -0.1", "relative_floor"),
        (
            "weighting = \"uniform\"\nrelative_floor = 0.01",
            "relative_floor",
        ),
    ] {
        let e = bad(&with_fit(&mermin, fit));
        assert!(e.contains(&format!("{key}.{field}")), "{fit}: {e}");
    }
    let e = bad(&with_fit(&mermin, "weighting = \"absolute\""));
    assert!(e.contains("weighting") && e.contains("absolute"), "{e}");
    let e = bad(&with_fit(&mermin, "start = 1"));
    assert!(e.contains("start"), "{e}");
    let e = bad(&with_fit(&mermin, "oscillators = -1"));
    assert!(e.contains("oscillators"), "{e}");
    // Any other model: the table would be ignored, so it is refused.
    for model in ["penn-single-pole", "penn-full"] {
        let text = GOOD.replace(
            "[electron.elastic]",
            &format!("[electron.inelastic]\nmodel = \"{model}\"\n[electron.elastic]"),
        );
        let e = bad(&with_fit(&text, "oscillators = 6"));
        assert!(e.contains(key) && e.contains("mermin-melf"), "{model}: {e}");
    }
    let e = bad(&with_fit(GOOD, ""));
    assert!(e.contains(key) && e.contains("penn-single-pole"), "{e}");
}

#[test]
fn psf_section_defaults_echo_and_errors_name_fields() {
    let d = dir_with_elf("psf");
    let psf = "\n[electron.tally.psf]\ndepth_lo_nm = 0.0\ndepth_hi_nm = 5.0\nr_min_nm = 0.5\nr_max_nm = 50.0\nbins = 8\n";
    let text = format!("{GOOD}{psf}");
    let r = resolve(&d, &text).unwrap();
    let c = r.tally.psf.unwrap();
    assert_eq!(c.depth_hi_m, 5e-9);
    assert_eq!(c.radial.bins, 8);
    assert_eq!(
        r.psf_fits,
        vec![PsfModel::DoubleGaussian, PsfModel::TripleGaussian]
    );
    assert_eq!(r.psf_normalization, PsfNormalization::SlabTotal);
    let echo = r.input.electron.tally.psf.clone().unwrap();
    assert_eq!(echo.fits, default_psf_fits());
    assert_eq!(echo.normalization, PsfNormalizationSpec::SlabTotal);
    let back = ElectronInput::from_toml_str(&r.input.to_toml_string().unwrap()).unwrap();
    assert_eq!(back, r.input);
    // No PSF: nothing resolved.
    let r0 = resolve(&d, GOOD).unwrap();
    assert!(r0.tally.psf.is_none() && r0.psf_fits.is_empty());
    // Empty and explicit fit lists, free normalisation.
    let free = text.replace(
        "bins = 8",
        "bins = 8\nfits = [\"triple\", \"triple\"]\nnormalization = \"free\"",
    );
    let r = resolve(&d, &free).unwrap();
    assert_eq!(r.psf_fits, vec![PsfModel::TripleGaussian]);
    assert_eq!(r.psf_normalization, PsfNormalization::Free);
    let r = resolve(&d, &text.replace("bins = 8", "bins = 8\nfits = []")).unwrap();
    assert!(r.psf_fits.is_empty());
    // Errors.
    let bad = |from: &str, to: &str| {
        resolve(&d, &text.replace(from, to))
            .unwrap_err()
            .to_string()
    };
    let e = bad("depth_hi_nm = 5.0", "depth_hi_nm = 0.0");
    assert!(e.contains("electron.tally.psf.depth_hi_nm"), "{e}");
    let e = bad("r_max_nm = 50.0", "r_max_nm = 0.5");
    assert!(e.contains("electron.tally.psf.r_max_nm"), "{e}");
    let e = bad("r_min_nm = 0.5", "r_min_nm = 0.0");
    assert!(e.contains("electron.tally.psf.r_min_nm"), "{e}");
    let e = bad("bins = 8", "bins = 0");
    assert!(e.contains("electron.tally.psf.bins"), "{e}");
    let e = bad("bins = 8", "bins = 8\nfits = [\"quadruple\"]");
    assert!(e.contains("quadruple") && e.contains("fits"), "{e}");
    let e = bad("bins = 8", "bins = 8\nnormalization = \"x\"");
    assert!(e.contains("normalization"), "{e}");
    let e = bad("bins = 8", "bins = 8\nbogus = 1");
    assert!(e.contains("bogus"), "{e}");
}

#[test]
fn every_option_resolves_and_is_recorded() {
    let d = dir_with_elf("rich");
    let text = r#"
[electron.beam]
energy_ev = 2000.0
tilt_deg = 30.0
azimuth_deg = 10.0

[electron.transport]
cutoff_ev = 2.0
cutoff_reference = "vacuum-level"
escape_rule = "front-only"
max_events = 1000
secondaries = "kieft-bosch"
instantaneous_momentum = false
boundary = "step-barrier"
refraction = false

[electron.elastic]
potential = "thomas-fermi-yukawa"
exchange = true
[electron.elastic.correlation_polarization]
b_pol_squared = 1.0
polarizability.Si = { bohr3 = 40.0, source = "synthetic test value" }
polarizability.O = { bohr3 = 5.0, source = "synthetic test value" }

[electron.inelastic]
model = "mermin-melf"

[electron.materials.Ox]
optical_elf = "elf.toml"
band = { kind = "insulator", valence_band_width_ev = 6.0, band_gap_ev = 3.0, affinity_ev = 1.0, provenance = "synthetic test band" }
phonon = { preset = "sio2-63mev", temperature_k = 300.0 }
polaron = { c_per_nm = 0.1, gamma_per_ev = 0.5, provenance = "synthetic test polaron" }

[electron.materials.Si]
optical_elf = "elf.toml"
band = { kind = "free-electron-metal", valence_electrons_per_atom = 4.0, work_function_ev = 4.0, provenance = "synthetic test band" }

[electron.tally]
cartesian = { x = { lo_nm = 0.0, hi_nm = 10.0, bins = 2 }, y = { lo_nm = -5.0, hi_nm = 5.0, bins = 2 }, z = { lo_nm = -5.0, hi_nm = 5.0, bins = 2 } }
cylindrical = { r = { lo_nm = 0.0, hi_nm = 5.0, bins = 2 }, depth = { lo_nm = 0.0, hi_nm = 10.0, bins = 2 } }

[materials.Ox]
density_g_cm3 = 2.2
elements = [{ symbol = "Si", atom_fraction = 1.0 }, { symbol = "O", atom_fraction = 2.0 }]

[[target.layers]]
material = "Ox"
thickness_nm = 5.0

[target]
substrate = "Si"

[run]
histories = 10
seed = 3
"#;
    let r = resolve(&d, text).unwrap();
    assert_eq!(r.layer_material, vec![0, 1]);
    assert_eq!(r.materials[0].name, "Ox");
    assert!(r.materials[0].channels.phonon.is_some());
    assert!(r.materials[0].channels.polaron.is_some());
    assert!(r.materials[1].band.as_ref().unwrap().fermi_ev() > 0.0);
    assert_eq!(r.inelastic, PennAlgorithm::Mermin);
    assert_eq!(
        r.config.secondaries,
        SecondaryModel::KieftBosch(KieftBoschOptions {
            instantaneous_momentum: false,
            momentum_conservation: true
        })
    );
    assert_eq!(
        r.config.boundary,
        BoundaryModel::StepBarrier {
            quantum_transmission: true,
            refraction: false
        }
    );
    assert!(r.tally.cartesian.is_some() && r.tally.cylindrical.is_some());
    assert_eq!(r.elastic.correlation_polarization.len(), 2);
    let desc = r.elastic.corrections_description();
    assert!(desc.contains("exchange") && desc.contains("synthetic test value"));
    let names: Vec<_> = r.models().iter().map(|m| m.name).collect();
    for n in [
        "furness-mccarthy",
        "salvat-2003",
        "mermin-melf",
        "frohlich",
        "ganachaud-mokrani",
    ] {
        assert!(names.contains(&n), "{n}: {names:?}");
    }
    // The echo has the defaulted options filled in and round-trips.
    let t = &r.input.electron.transport;
    assert_eq!(t.momentum_conservation, Some(true));
    assert_eq!(t.quantum_transmission, Some(true));
    let max = r.input.electron.tables.max_energy_ev.unwrap();
    assert!(
        max > 2000.0,
        "beam energy plus the largest inner potential: {max}"
    );
    let back = ElectronInput::from_toml_str(&r.input.to_toml_string().unwrap()).unwrap();
    assert_eq!(back, r.input);
    // A preset fixes its own source.
    let e = ElectronInput::from_toml_str(&text.replace(
        "preset = \"sio2-63mev\", temperature_k = 300.0",
        "preset = \"sio2-63mev\", temperature_k = 300.0, provenance = \"x\"",
    ))
    .unwrap()
    .resolve_in(&d)
    .unwrap_err()
    .to_string();
    assert!(e.contains("electron.materials.Ox.phonon"), "{e}");
}

/// `[electron.materials.<name>.inner_shells]` (#156): absent gives none,
/// present resolves to the embedded EADL2017 table, and bad subshells or
/// another inelastic model are refused naming the field.
#[test]
fn inner_shells_parse_validate_and_resolve() {
    let d = dir_with_elf("inner-shells");
    let with = |body: &str| format!("{GOOD}\n[electron.materials.Si.inner_shells]\n{body}\n");

    let r = resolve(&d, GOOD).unwrap();
    assert!(r.materials[0].inner_shells.is_none());
    assert!(!r.input.to_toml_string().unwrap().contains("inner_shells"));

    let r = resolve(&d, &with("subshells = [\"K\", \"L3\"]")).unwrap();
    let s = r.materials[0].inner_shells.as_ref().unwrap();
    let labels: Vec<_> = s.subshells.iter().map(|x| x.label()).collect();
    assert_eq!(labels, ["K", "L3"]);
    assert!(s.binding_file.is_none());
    assert!(s.binding.atom(14).is_some());
    assert!(r
        .models()
        .iter()
        .any(|m| m.role == "inner-shell ionisation"));
    assert!(r.input.to_toml_string().unwrap().contains("inner_shells"));

    for (body, what) in [
        ("subshells = []", "at least one"),
        ("subshells = [\"M1\"]", "unsupported"),
        ("subshells = [\"nope\"]", "unsupported"),
        ("subshells = [\"K\", \"K\"]", "twice"),
        (
            "subshells = [\"K\"]\nbinding = \"missing.toml\"",
            "cannot read",
        ),
    ] {
        let e = resolve(&d, &with(body)).unwrap_err().to_string();
        assert!(
            e.contains("electron.materials.Si.inner_shells"),
            "{body}: {e}"
        );
        assert!(e.contains(what), "{body}: {e}");
    }

    let penn_full = with("subshells = [\"K\"]").replace(
        "[electron.elastic]",
        "[electron.inelastic]\nmodel = \"penn-full\"\n\n[electron.elastic]",
    );
    let e = resolve(&d, &penn_full).unwrap_err().to_string();
    assert!(e.contains("electron.materials.Si.inner_shells") && e.contains("penn-single-pole"));
}

/// `[electron.beam]` landing point, profile and divergence: the default is a
/// point beam that echoes unchanged, a full table round-trips, and errors
/// name the field.
#[test]
fn beam_profile_defaults_round_trip_and_errors_name_fields() {
    use crate::electron::beam::{BeamProfile, BeamSpread};
    use crate::ion::crystal::Divergence;
    let d = dir_with_elf("beam-profile");

    let r = resolve(&d, GOOD).unwrap();
    assert_eq!(r.beam, BeamSpread::default());
    let echo = toml::to_string(&r.input).unwrap();
    assert!(
        !echo.contains("landing") && !echo.contains("profile") && !echo.contains("divergence"),
        "{echo}"
    );

    let full = GOOD.replace(
        "energy_ev = 1000.0",
        "energy_ev = 1000.0\nlanding_nm = [10.0, -5.0]\n\
         [electron.beam.profile]\nmodel = \"gaussian\"\nsigma_nm = 4.0\n\
         [electron.beam.divergence]\nmodel = \"uniform-cone\"\nhalf_angle_deg = 0.5",
    );
    let i = ElectronInput::from_toml_str(&full).unwrap();
    let again = ElectronInput::from_toml_str(&toml::to_string(&i).unwrap()).unwrap();
    assert_eq!(i, again);
    let r = i.resolve_in(&d).unwrap();
    assert_eq!(r.beam.landing_m, [10.0e-9, -5.0e-9]);
    assert_eq!(r.beam.profile, BeamProfile::Gaussian { sigma_m: 4.0e-9 });
    assert_eq!(
        r.beam.divergence,
        Divergence::UniformCone {
            half_angle_rad: 0.5_f64.to_radians()
        }
    );

    let bad = |extra: &str| {
        let text = GOOD.replace(
            "energy_ev = 1000.0",
            &format!("energy_ev = 1000.0\n{extra}"),
        );
        resolve(&d, &text).unwrap_err().to_string()
    };
    let e = bad("[electron.beam.profile]\nmodel = \"gaussian\"\nsigma_nm = 0.0");
    assert!(e.contains("electron.beam.profile.sigma_nm"), "{e}");
    let e = bad("[electron.beam.profile]\nmodel = \"disc\"\nradius_nm = -1.0");
    assert!(e.contains("electron.beam.profile.radius_nm"), "{e}");
    let e =
        bad("[electron.beam.profile]\nmodel = \"rectangle\"\nwidth_y_nm = 1.0\nwidth_z_nm = 0.0");
    assert!(e.contains("electron.beam.profile.width_z_nm"), "{e}");
    let e = bad("[electron.beam.divergence]\nmodel = \"gaussian\"\nsigma_deg = 11.0");
    assert!(e.contains("electron.beam.divergence.sigma_deg"), "{e}");
    let e = bad("landing_nm = [nan, 0.0]");
    assert!(e.contains("electron.beam.landing_nm"), "{e}");
}

/// `[electron.materials.<name>.e_pair]`: absent gives none (no default),
/// present needs a positive value and a citation.
#[test]
fn e_pair_has_no_default_and_needs_a_source() {
    let d = dir_with_elf("e-pair");
    let with = |body: &str| format!("{GOOD}\n[electron.materials.Si.e_pair]\n{body}\n");

    let r = resolve(&d, GOOD).unwrap();
    assert!(r.materials[0].e_pair.is_none());
    assert!(!r.input.to_toml_string().unwrap().contains("e_pair"));

    let r = resolve(&d, &with("ev = 3.6\nsource = \" a test source \"")).unwrap();
    let p = r.materials[0].e_pair.as_ref().unwrap();
    assert_eq!((p.ev, p.source.as_str()), (3.6, "a test source"));
    assert!(r.input.to_toml_string().unwrap().contains("e_pair"));

    for (body, field) in [
        ("ev = 0.0\nsource = \"s\"", "e_pair.ev"),
        ("ev = -1.0\nsource = \"s\"", "e_pair.ev"),
        ("ev = 3.6\nsource = \"  \"", "e_pair.source"),
    ] {
        let e = resolve(&d, &with(body)).unwrap_err().to_string();
        assert!(e.contains(field), "{body}: {e}");
    }
    // A missing source is a parse error, not a silent default.
    assert!(ElectronInput::from_toml_str(&with("ev = 3.6")).is_err());
}

#[test]
fn exposure_section_resolves_echoes_and_names_bad_fields() {
    let d = dir_with_elf("exposure");
    let sec = "\n[electron.tally.exposure]\nlambda = 5.0\nbeam = { kind = \"gaussian\", sigma_nm = 2.0 }\n\
[[electron.tally.exposure.volumes]]\nname = \"a\"\nshape = \"cylinder\"\nradius_nm = 10.0\ndepth_lo_nm = 0.0\ndepth_hi_nm = 5.0\n\
[[electron.tally.exposure.volumes]]\nname = \"n\"\nshape = \"box\"\nhalf_y_nm = 5.0\nhalf_z_nm = 5.0\ndepth_lo_nm = 0.0\ndepth_hi_nm = 5.0\noffset_y_nm = 30.0\n";
    let r = resolve(&d, &format!("{GOOD}{sec}")).unwrap();
    let x = r.tally.exposure.clone().unwrap();
    assert_eq!(x.volumes.len(), 2);
    assert_eq!(x.bins, 200);
    assert!((x.volumes[1].offset_y_m - 30e-9).abs() < 1e-18);
    assert!(r.input.electron.tally.exposure.unwrap().x_max_ev.is_some());
    let e = ElectronInput::from_toml_str(&format!(
        "{GOOD}{}",
        sec.replace("lambda = 5.0", "lambda = -1.0")
    ))
    .unwrap()
    .resolve_in(&d)
    .unwrap_err()
    .to_string();
    assert!(e.contains("electron.tally.exposure"), "{e}");
    let e = ElectronInput::from_toml_str(&format!(
        "{GOOD}{}",
        sec.replace("name = \"n\"", "name = \"a\"")
    ))
    .unwrap()
    .resolve_in(&d)
    .unwrap_err()
    .to_string();
    assert!(e.contains("volumes[1].name"), "{e}");
}

#[test]
fn voxel_table_resolves_echoes_and_names_bad_fields() {
    let d = dir_with_elf("voxel");
    let sec = "\n[electron.tally.voxel]\norigin_nm = [0.0, -10.0, -10.0]\n\
spacing_nm = [4.0, 10.0, 10.0]\ndims = [10, 2, 2]\n";
    let r = resolve(&d, &format!("{GOOD}{sec}")).unwrap();
    assert!(r.voxel_grid.is_some());
    let echoed = r.input.electron.tally.voxel.clone().unwrap();
    assert_eq!(echoed.dims, [10, 2, 2]);
    // The echo round-trips through TOML.
    let text = toml::to_string(&r.input).unwrap();
    assert!(text.contains("[electron.tally.voxel]"), "{text}");
    // Without the table there is no grid.
    assert!(resolve(&d, GOOD).unwrap().voxel_grid.is_none());

    for (from, to, field) in [
        ("origin_nm = [0.0,", "origin_nm = [nan,", "voxel.origin_nm"),
        (
            "spacing_nm = [4.0,",
            "spacing_nm = [0.0,",
            "voxel.spacing_nm",
        ),
        (
            "spacing_nm = [4.0,",
            "spacing_nm = [inf,",
            "voxel.spacing_nm",
        ),
        ("dims = [10,", "dims = [0,", "voxel.dims"),
    ] {
        let input =
            ElectronInput::from_toml_str(&format!("{GOOD}{}", sec.replace(from, to))).unwrap();
        let e = input.resolve_in(&d).unwrap_err().to_string();
        assert!(e.contains(&format!("electron.tally.{field}")), "{e}");
    }
}

#[test]
fn exposure_beam_reads_legacy_and_new_spellings_and_rectangle() {
    use crate::electron::beam::BeamProfile;
    let d = dir_with_elf("exposure_beam");
    let vol = "[[electron.tally.exposure.volumes]]\nname = \"a\"\nshape = \"cylinder\"\nradius_nm = 10.0\ndepth_lo_nm = 0.0\ndepth_hi_nm = 5.0\n";
    let beam_of = |beam: &str| {
        let sec = format!("\n[electron.tally.exposure]\nlambda = 5.0\nbeam = {beam}\n{vol}");
        resolve(&d, &format!("{GOOD}{sec}")).map(|r| r.tally.exposure.unwrap().beam)
    };
    let disc = BeamProfile::Disc {
        radius_m: 3.0 * 1e-9,
    };
    assert_eq!(
        beam_of("{ kind = \"uniform-disc\", radius_nm = 3.0 }"),
        Ok(disc)
    );
    assert_eq!(beam_of("{ model = \"disc\", radius_nm = 3.0 }"), Ok(disc));
    assert_eq!(
        beam_of("{ model = \"rectangle\", width_y_nm = 4.0, width_z_nm = 6.0 }"),
        Ok(BeamProfile::Rectangle {
            width_y_m: 4.0 * 1e-9,
            width_z_m: 6.0 * 1e-9
        })
    );
    for bad in [
        "{ kind = \"disc\", model = \"disc\", radius_nm = 3.0 }",
        "{ model = \"disc\", sigma_nm = 3.0 }",
        "{ model = \"disc\", radius_nm = 3.0, extra = 1 }",
    ] {
        assert!(beam_of(bad).is_err(), "{bad}");
    }
    for bad in [
        "{ model = \"rectangle\", width_y_nm = 0.0, width_z_nm = 6.0 }",
        "{ model = \"disc\", radius_nm = -1.0 }",
        "{ model = \"gaussian\", sigma_nm = nan }",
    ] {
        assert!(beam_of(bad).is_err(), "{bad}");
    }
    // A non-finite size is named with the exposure beam's own error key (the
    // `[electron.beam.profile]` resolver uses its own); positivity is not
    // checked here but by `tally::exposure`, which is why the zero and
    // negative sizes above fail under its message instead of these keys.
    let e = beam_of("{ model = \"gaussian\", sigma_nm = nan }")
        .unwrap_err()
        .to_string();
    assert!(e.contains("electron.tally.exposure.beam.sigma_nm"), "{e}");
    let e = beam_of("{ model = \"rectangle\", width_y_nm = inf, width_z_nm = 6.0 }")
        .unwrap_err()
        .to_string();
    assert!(e.contains("electron.tally.exposure.beam.width_y_nm"), "{e}");
    let e = beam_of("{ model = \"disc\", radius_nm = nan }")
        .unwrap_err()
        .to_string();
    assert!(e.contains("electron.tally.exposure.beam.radius_nm"), "{e}");
}
