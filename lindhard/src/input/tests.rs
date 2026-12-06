//! Tests for the input module.

use std::path::Path;

use super::*;
use crate::elements::element_by_symbol;
use crate::geometry::{Csg, Geometry};
use crate::ion::bca::{ElectronicLoss, MeanFreePath};
use crate::ion::potential::{Screening, ScreeningLength};
use crate::ion::stopping::straggling::StragglingModel;

const B_SI: &str = r#"
[beam]
ion = "B"
energy_ev = 5000.0
tilt_deg = 7.0

[target]
substrate = "Si"

[physics]
primary_cutoff_ev = 5.0
recoil_cutoff_ev = 2.0
[physics.energies.Si]
e_d_ev = 15.0

[run]
ions = 10
seed = 1
"#;

fn err(text: &str) -> InputError {
    Input::from_toml_str(text)
        .and_then(|i| i.resolve().map(|_| ()))
        .unwrap_err()
}

fn field(e: &InputError) -> &str {
    match e {
        InputError::Invalid { field, .. } => field,
        InputError::Parse(_) => panic!("expected a value error, got {e}"),
    }
}

#[test]
fn minimal_input_resolves_with_defaults() {
    let i = Input::from_toml_str(B_SI).unwrap();
    let r = i.resolve().unwrap();
    assert_eq!(r.beam.ion.z(), 5);
    assert!((r.beam.polar_rad - 7f64.to_radians()).abs() < 1e-15);
    assert_eq!(r.stack().unwrap().layers().len(), 1);
    assert_eq!(r.config.mean_free_path, MeanFreePath::Constant);
    assert_eq!(r.config.electronic, ElectronicLoss::NonLocal);
    assert_eq!(r.config.seed, 1);
    assert_eq!(r.screening, Screening::ZblUniversal);
    assert_eq!(r.screening_length, ScreeningLength::Universal);
    assert_eq!(
        r.layers[0]
            .material
            .displacement_energy_ev(14)
            .unwrap()
            .to_bits(),
        15f64.to_bits()
    );
    assert_eq!(
        r.input.physics.screening_length,
        Some(LengthChoice::Universal)
    );
    assert!(r.warnings.is_empty(), "{:?}", r.warnings);
}

#[test]
fn straggling_choice_resolves_and_echoes() {
    let text = |s: &str| {
        format!(
            r#"
[beam]
ion = "B"
energy_ev = 5000.0

[target]
substrate = "Si"

[physics]
primary_cutoff_ev = 5.0
recoil_cutoff_ev = 2.0
{s}
[physics.energies.Si]
e_d_ev = 15.0

[run]
ions = 10
seed = 1
"#
        )
    };
    // Default: the engine draws nothing for straggling.
    let r = Input::from_toml_str(&text("")).unwrap().resolve().unwrap();
    assert_eq!(r.config.straggling, None);
    // The echoed input of a default run omits the key entirely, so a
    // default run's metadata is unchanged.
    let echoed = Input::from_toml_str(&text("")).unwrap().echo();
    assert!(!toml::to_string(&echoed).unwrap().contains("straggling"));
    // Both spellings resolve to their engine models.
    let r = Input::from_toml_str(&text("straggling = \"bohr\"\n"))
        .unwrap()
        .resolve()
        .unwrap();
    assert_eq!(r.config.straggling, Some(StragglingModel::Bohr));
    assert_eq!(r.input.physics.straggling, StragglingChoice::Bohr,);
    let r = Input::from_toml_str(&text("straggling = \"bohr-relativistic\"\n"))
        .unwrap()
        .resolve()
        .unwrap();
    assert_eq!(r.config.straggling, Some(StragglingModel::BohrRelativistic));
    // A set choice is echoed and round-trips.
    let echoed = Input::from_toml_str(&text("straggling = \"bohr\"\n"))
        .unwrap()
        .echo();
    assert!(toml::to_string(&echoed).unwrap().contains("straggling"));
    // An unknown value is a parse error naming the key's accepted values.
    let e = Input::from_toml_str(&text("straggling = \"landau\"\n")).unwrap_err();
    match e {
        InputError::Parse(msg) => {
            assert!(msg.contains("unknown variant"), "{msg}");
            assert!(msg.contains("bohr-relativistic"), "{msg}");
        }
        e => panic!("expected a parse error, got {e}"),
    }
}

#[test]
fn straggling_warns_below_bohr_floor() {
    let text = |e: f64, s: &str| {
        format!(
            r#"
[beam]
ion = "B"
energy_ev = {e}

[target]
substrate = "Si"

[physics]
primary_cutoff_ev = 5.0
recoil_cutoff_ev = 2.0
{s}
[physics.energies.Si]
e_d_ev = 15.0

[run]
ions = 10
seed = 1
"#
        )
    };
    // 5 keV B with the constant free path: only the validity advisory fires —
    // the fluctuation is drawn per accumulated segment, so short flights no
    // longer bias anything and there is no truncation advisory to clear.
    let r = Input::from_toml_str(&text(5000.0, "straggling = \"bohr\"\n"))
        .unwrap()
        .resolve()
        .unwrap();
    assert!(
        r.warnings
            .iter()
            .any(|w| w.contains("validity floor") && w.contains("Bohr")),
        "{:?}",
        r.warnings
    );
    assert!(
        !r.warnings.iter().any(|w| w.contains("free_path")),
        "{:?}",
        r.warnings
    );
    assert!(
        !r.warnings.iter().any(|w| w.contains("[[crystal]]")),
        "{:?}",
        r.warnings
    );
    // 5 MeV is above the floor for B (about 2.3 MeV): straggling is silent.
    let r = Input::from_toml_str(&text(5.0e6, "straggling = \"bohr\"\n"))
        .unwrap()
        .resolve()
        .unwrap();
    assert!(
        !r.warnings.iter().any(|w| w.contains("straggling")),
        "{:?}",
        r.warnings
    );
    // Straggling off is silent on both.
    let r = Input::from_toml_str(&text(5000.0, ""))
        .unwrap()
        .resolve()
        .unwrap();
    assert!(r.warnings.is_empty(), "{:?}", r.warnings);
}

#[test]
fn straggling_is_silent_on_crystals_and_constant_free_paths() {
    // A 5 MeV beam sits above Bohr's floor for B (about 2.3 MeV); stopping
    // is bethe-bloch so the lindhard-scharff validity range does not add its
    // own advisory, and only a straggling advisory could fire here. None
    // does: the fluctuation is drawn per accumulated path segment, so the
    // lattice flights of a crystal region and the N^(-1/3) flights of the
    // constant free path no longer bias the sampled mean. The mixed-stack
    // case extends the target with an amorphous C layer, so it carries its
    // own energy override for C.
    let text = |s: &str, target: &str, extra_energies: &str| {
        format!(
            r#"
[beam]
ion = "B"
energy_ev = 5.0e6

{target}

[physics]
stopping = "bethe-bloch"
primary_cutoff_ev = 5.0
recoil_cutoff_ev = 2.0
{s}
[physics.energies.Si]
e_d_ev = 15.0
{extra_energies}
[run]
ions = 10
seed = 1
"#
        )
    };
    let substrate = "[target]\nsubstrate = \"Si\"\n";
    let crystal =
        "[[crystal]]\nlayers = [0]\npreset = \"Si\"\nnormal = [0, 0, 1]\nreference = [0, 1, 0]\n";
    // A crystal region with straggling on: silent (other advisories, such
    // as the stopping model's validity range at this energy, are unrelated
    // and not pinned here).
    let r = Input::from_toml_str(&text(
        "straggling = \"bohr\"\n",
        &format!("{substrate}{crystal}"),
        "",
    ))
    .unwrap()
    .resolve()
    .unwrap();
    assert!(
        !r.warnings.iter().any(|w| w.contains("straggling")),
        "{:?}",
        r.warnings
    );
    // A mixed stack (layer 0 the amorphous C film, layer 1 the crystalline
    // Si substrate) is silent too.
    let mixed = format!(
        "{substrate}[[target.layers]]\nmaterial = \"C\"\nthickness_nm = 10.0\n\
         [[crystal]]\nlayers = [1]\npreset = \"Si\"\nnormal = [0, 0, 1]\nreference = [0, 1, 0]\n"
    );
    let r = Input::from_toml_str(&text(
        "straggling = \"bohr\"\n",
        &mixed,
        "[physics.energies.C]\ne_d_ev = 20.0\n",
    ))
    .unwrap()
    .resolve()
    .unwrap();
    assert!(
        !r.warnings.iter().any(|w| w.contains("straggling")),
        "{:?}",
        r.warnings
    );
    // Straggling off: a crystal run says nothing about straggling.
    let r = Input::from_toml_str(&text("", &format!("{substrate}{crystal}"), ""))
        .unwrap()
        .resolve()
        .unwrap();
    assert!(
        !r.warnings.iter().any(|w| w.contains("straggling")),
        "{:?}",
        r.warnings
    );
}

#[test]
fn echo_round_trips_and_drops_threads() {
    let mut i = Input::from_toml_str(B_SI).unwrap();
    i.run.threads = Some(3);
    let e = i.echo();
    assert_eq!(e.run.threads, None);
    let text = toml::to_string(&e).unwrap();
    assert_eq!(Input::from_toml_str(&text).unwrap(), e);
}

#[test]
fn layers_by_name_and_inline() {
    let text = r#"
[beam]
ion = "As"
energy_ev = 5.0e4

[materials.SiO2]
density_g_cm3 = 2.2
elements = [
  { symbol = "Si", atom_fraction = 1.0 },
  { symbol = "O", atom_fraction = 2.0, e_d_ev = 20.0, e_s_ev = 2.0 },
]

[target]
substrate = "Si"

[[target.layers]]
material = "SiO2"
thickness_nm = 10.0

[[target.layers]]
material = { elements = [ { symbol = "Si", atom_fraction = 1.0 } ] }
thickness_nm = 5.0

[physics]
primary_cutoff_ev = 5.0
recoil_cutoff_ev = 1.0
free_path = "energy-dependent"
min_cm_angle_deg = 0.5
stopping = "equipartition-ls-or"
[physics.energies.Si]
e_d_ev = 15.0

[run]
ions = 10
seed = 2
"#;
    let r = Input::from_toml_str(text).unwrap().resolve().unwrap();
    assert_eq!(r.stack().unwrap().layers().len(), 3);
    assert_eq!(r.layers[0].source, "SiO2");
    assert_eq!(r.layers[1].source, "inline");
    assert_eq!(r.layers[2].source, "Si");
    // The override reached Si in every layer.
    for l in &r.layers {
        assert_eq!(l.material.displacement_energy_ev(14).unwrap(), 15.0);
    }
    assert_eq!(r.config.electronic, ElectronicLoss::EquipartitionLsOr);
    assert!(matches!(
        r.config.mean_free_path,
        MeanFreePath::EnergyDependent { .. }
    ));
    assert!((r.stack().unwrap().layers()[1].back_m() - 15e-9).abs() < 1e-20);
    // Echo of a mixed input round-trips through TOML.
    let back = Input::from_toml_str(&toml::to_string(&r.input).unwrap()).unwrap();
    assert_eq!(back, r.input);
}

#[test]
fn weak_collisions_reach_the_engine_and_echo() {
    let r = Input::from_toml_str(&B_SI.replace(
        "primary_cutoff_ev = 5.0",
        "primary_cutoff_ev = 5.0\nweak_collisions = 3",
    ))
    .unwrap()
    .resolve()
    .unwrap();
    assert_eq!(r.config.weak_collisions, 3);
    let echo = toml::to_string(&r.input).unwrap();
    assert!(echo.contains("weak_collisions = 3"), "{echo}");
    // The default is 0 and is not echoed, so older echoes are unchanged.
    let r0 = Input::from_toml_str(B_SI).unwrap().resolve().unwrap();
    assert_eq!(r0.config.weak_collisions, 0);
    assert!(!toml::to_string(&r0.input)
        .unwrap()
        .contains("weak_collisions"));
}

#[test]
fn unknown_key_is_named() {
    let e = err(&B_SI.replace("tilt_deg", "tilt_degrees"));
    assert!(matches!(e, InputError::Parse(_)));
    assert!(e.to_string().contains("tilt_degrees"), "{e}");
}

#[test]
fn missing_displacement_energy_is_named() {
    let e = err(&B_SI.replace("[physics.energies.Si]\ne_d_ev = 15.0\n", ""));
    assert_eq!(field(&e), "target.substrate");
    assert!(e.to_string().contains("e_d_ev"), "{e}");
    assert!(e.to_string().contains("physics.energies.Si"), "{e}");
}

#[test]
fn negative_thickness_is_named() {
    let text = B_SI.replace(
        "[target]\nsubstrate = \"Si\"\n",
        "[[target.layers]]\nmaterial = \"Si\"\nthickness_nm = -3.0\n",
    );
    let e = err(&text);
    assert_eq!(field(&e), "target.layers[0].thickness_nm");
}

/// The three stack shapes — finite layers only, a substrate only and finite
/// layers over a substrate — give the same regions, in order, in the
/// resolved layers and in the built geometry, at the nm-to-m depths; the
/// geometry's materials carry the energy overrides and the tuning, so it is
/// built from the tuned layers and not before them.
#[test]
fn stack_shapes_build_the_same_regions_into_the_geometry() {
    let si = "[[target.layers]]\nmaterial = \"Si\"\nthickness_nm = 10.0\n";
    let c = "[[target.layers]]\nmaterial = \"C\"\nthickness_nm = 2.5\n";
    let substrate = "[target]\nsubstrate = \"Si\"\n";
    let text = |target: &str| {
        let c_energies = if target.contains(c) {
            "[physics.energies.C]\ne_d_ev = 20.0\n"
        } else {
            ""
        };
        format!(
            r#"
[beam]
ion = "B"
energy_ev = 5000.0

{target}

[physics]
primary_cutoff_ev = 5.0
recoil_cutoff_ev = 2.0
[physics.energies.Si]
e_d_ev = 15.0
{c_energies}
[run]
ions = 10
seed = 1
"#
        )
    };
    let inf = f64::INFINITY;
    let cases = [
        (
            "finite layers only",
            format!("{si}{c}"),
            vec!["Si", "C"],
            vec![0.0, 10e-9, 12.5e-9],
            Some(12.5e-9),
        ),
        (
            "substrate only",
            substrate.to_string(),
            vec!["Si"],
            vec![0.0, inf],
            None,
        ),
        (
            "finite layers over a substrate",
            format!("{substrate}{si}{c}"),
            vec!["Si", "C", "Si"],
            vec![0.0, 10e-9, 12.5e-9, inf],
            None,
        ),
    ];
    for (shape, target, sources, faces, back_face) in cases {
        let r = Input::from_toml_str(&text(&target))
            .unwrap()
            .resolve()
            .unwrap();
        assert_eq!(
            r.layers
                .iter()
                .map(|l| l.source.as_str())
                .collect::<Vec<_>>(),
            sources,
            "{shape}"
        );
        let stack = r.stack().unwrap();
        assert_eq!(stack.layers().len(), sources.len(), "{shape}");
        assert_eq!(stack.back_face_m(), back_face, "{shape}");
        for (i, l) in stack.layers().iter().enumerate() {
            let at = format!("{shape}: region {i}");
            assert_eq!(l.material().name(), Some(sources[i]), "{at}");
            assert_eq!(l.front_m(), faces[i], "{at}");
            assert_eq!(l.back_m(), faces[i + 1], "{at}");
            assert_eq!(l.material(), &r.layers[i].material, "{at}");
            let (z, e_d) = match sources[i] {
                "Si" => (14u8, 15.0),
                "C" => (6, 20.0),
                other => panic!("{other}"),
            };
            assert_eq!(l.material().displacement_energy_ev(z).unwrap(), e_d, "{at}");
        }
    }
    // The tuning reaches the geometry as well: each region's surface binding
    // energy is multiplied there, as it is in the resolved layers.
    let plain = Input::from_toml_str(&text(&format!("{substrate}{si}")))
        .unwrap()
        .resolve()
        .unwrap();
    let tuned = resolve_fix(
        &with_tuning(&text(&format!("{substrate}{si}")), "fixture"),
        &[FIX],
    )
    .unwrap();
    assert_eq!(tuned.stack().unwrap().layers().len(), 2);
    for i in [0, 1] {
        let geom_es = |r: &Resolved| {
            r.stack().unwrap().layers()[i]
                .material()
                .surface_binding_energy_ev(14)
                .unwrap()
        };
        assert_eq!(geom_es(&tuned), geom_es(&plain) * 1.25, "region {i}");
        assert_eq!(
            tuned.stack().unwrap().layers()[i].material(),
            &tuned.layers[i].material,
            "region {i}"
        );
    }
}

#[test]
fn value_errors_name_their_field() {
    let cases = [
        (B_SI.replace("ion = \"B\"", "ion = \"b\""), "beam.ion"),
        (B_SI.replace("5000.0", "-1.0"), "beam.energy_ev"),
        (B_SI.replace("7.0", "90.0"), "beam.tilt_deg"),
        (B_SI.replace("ions = 10", "ions = 0"), "run.ions"),
        (
            B_SI.replace("substrate = \"Si\"", "substrate = \"Unobtainium\""),
            "target.substrate",
        ),
        (
            B_SI.replace("substrate = \"Si\"", "substrate = \"O\""),
            "target.substrate",
        ),
        (
            B_SI.replace("recoil_cutoff_ev = 2.0", "recoil_cutoff_ev = 0.0"),
            "physics.recoil_cutoff_ev",
        ),
        (
            B_SI.replace(
                "primary_cutoff_ev = 5.0",
                "primary_cutoff_ev = 5.0\nmin_cm_angle_deg = 1.0",
            ),
            "physics.min_cm_angle_deg",
        ),
        (
            B_SI.replace(
                "primary_cutoff_ev = 5.0",
                "primary_cutoff_ev = 5.0\nfree_path = \"energy-dependent\"",
            ),
            "physics.min_cm_angle_deg",
        ),
        (
            B_SI.replace(
                "primary_cutoff_ev = 5.0",
                "primary_cutoff_ev = 5.0\nweak_collisions = 4",
            ),
            "physics.weak_collisions",
        ),
        (
            B_SI.replace(
                "primary_cutoff_ev = 5.0",
                "primary_cutoff_ev = 5.0\nweak_collisions = 2\nfree_path = \"energy-dependent\"\nmin_cm_angle_deg = 1.0",
            ),
            "physics.weak_collisions",
        ),
        (
            B_SI.replace("[physics.energies.Si]", "[physics.energies.Ge]"),
            "physics.energies.Ge",
        ),
        (
            B_SI.replace("e_d_ev = 15.0", "e_d_ev = -15.0"),
            "physics.energies.Si.e_d_ev",
        ),
        (
            format!("{B_SI}\n[tally]\ndepth_bin_nm = 0.0\n"),
            "tally.depth_bin_nm",
        ),
        (
            format!("{B_SI}\n[tally]\nlateral_bin_nm = -1.0\n"),
            "tally.lateral_bin_nm",
        ),
        (
            format!("{B_SI}\n[tally]\nlateral_bins = 0\n"),
            "tally.lateral_bins",
        ),
        (
            format!("{B_SI}\n[tally]\nescape_energy_bins = 0\n"),
            "tally.escape_energy_bins",
        ),
        (
            format!("{B_SI}\n[tally]\nescape_polar_bins = 0\n"),
            "tally.escape_polar_bins",
        ),
        (
            format!("{B_SI}\n[tally]\nescape_energy_max_ev = 0.0\n"),
            "tally.escape_energy_max_ev",
        ),
    ];
    for (text, want) in cases {
        let e = err(&text);
        assert_eq!(field(&e), want, "{e}");
    }
}

#[test]
fn unknown_model_name_is_a_parse_error() {
    let e = err(&B_SI.replace(
        "primary_cutoff_ev = 5.0",
        "primary_cutoff_ev = 5.0\npotential = \"zbl2\"",
    ));
    assert!(matches!(e, InputError::Parse(_)));
    assert!(e.to_string().contains("zbl2"), "{e}");
}

#[test]
fn warns_outside_stopping_validity() {
    let text = B_SI.replace(
        "primary_cutoff_ev = 5.0",
        "primary_cutoff_ev = 5.0\nstopping = \"bethe-bloch\"",
    );
    let r = Input::from_toml_str(&text).unwrap().resolve().unwrap();
    assert!(
        r.warnings.iter().any(|w| w.contains("bethe-bloch")),
        "{:?}",
        r.warnings
    );
}

#[test]
fn models_list_every_choice() {
    let r = Input::from_toml_str(B_SI).unwrap().resolve().unwrap();
    let names: Vec<_> = r.models().iter().map(|m| m.name).collect();
    for n in ["zbl-universal", "universal", "lindhard-scharff", "constant"] {
        assert!(names.contains(&n), "{names:?}");
    }
    assert!(r.models().iter().all(|m| !m.citation.is_empty()));
}

// Tuning plumbing. The sets below are synthetic fixtures, not fitted
// coefficients.
const FIX: TuningSet = TuningSet {
    name: "fixture",
    version: 3,
    ions: &["B"],
    energy_range_ev: (1000.0, 10000.0),
    e_s_factors: &[("Si", 1.25), ("Ag", 0.5)],
    provenance: "synthetic test fixture",
};

fn with_tuning(text: &str, name: &str) -> Input {
    let mut i = Input::from_toml_str(text).unwrap();
    i.physics.tuning = name.to_string();
    i
}

fn resolve_fix(i: &Input, sets: &[TuningSet]) -> Result<Resolved, InputError> {
    i.resolve_with_sets(Path::new("."), sets)
}

fn es(r: &Resolved, layer: usize, z: u8) -> f64 {
    r.layers[layer]
        .material
        .surface_binding_energy_ev(z)
        .unwrap()
}

#[test]
fn tuning_none_and_omitted_are_identical() {
    let a = Input::from_toml_str(B_SI).unwrap().resolve().unwrap();
    let b = with_tuning(B_SI, "none").resolve().unwrap();
    assert!(a.tuning.is_none() && b.tuning.is_none());
    assert_eq!(es(&a, 0, 14), es(&b, 0, 14));
    assert_eq!(
        toml::to_string(&a.input).unwrap(),
        toml::to_string(&b.input).unwrap()
    );
    assert!(!toml::to_string(&a.input).unwrap().contains("tuning"));
}

#[test]
fn tuning_multiplies_resolved_default_once() {
    let base = Input::from_toml_str(B_SI).unwrap().resolve().unwrap();
    let r = resolve_fix(&with_tuning(B_SI, "fixture"), &[FIX]).unwrap();
    let t = r.tuning.as_ref().unwrap();
    assert_eq!((t.set.as_str(), t.version), ("fixture", 3));
    assert_eq!(t.components.len(), 1);
    let c = &t.components[0];
    assert_eq!(c.e_s_original_ev, es(&base, 0, 14));
    assert_eq!(c.factor, 1.25);
    assert_eq!(c.e_s_effective_ev, es(&r, 0, 14));
    assert_eq!(c.e_s_effective_ev, c.e_s_original_ev * 1.25);
    assert_eq!(
        toml::to_string(&r.input)
            .unwrap()
            .matches("fixture")
            .count(),
        1
    );
}

#[test]
fn tuning_acts_on_explicit_override_and_each_layer() {
    let text = B_SI.replace("e_d_ev = 15.0", "e_d_ev = 15.0\ne_s_ev = 4.0").replace(
        "[target]\nsubstrate = \"Si\"\n",
        "[target]\nsubstrate = \"Si\"\n[[target.layers]]\nmaterial = \"Si\"\nthickness_nm = 5.0\n",
    );
    let r = resolve_fix(&with_tuning(&text, "fixture"), &[FIX]).unwrap();
    let t = r.tuning.unwrap();
    assert_eq!(t.components.len(), 2);
    for c in &t.components {
        assert_eq!(c.e_s_original_ev, 4.0);
        assert_eq!(c.e_s_effective_ev, 5.0);
    }
}

#[test]
fn tuning_rejections() {
    let fe = |i: &Input, sets: &[TuningSet]| resolve_fix(i, sets).unwrap_err();
    let e = fe(&with_tuning(B_SI, "nope"), &[FIX]);
    assert_eq!(field(&e), "physics.tuning");
    assert!(e.to_string().contains("unknown tuning set"), "{e}");
    // A fixture name is unknown to the shipped registry.
    assert_eq!(
        field(&err(&B_SI.replace("[run]", "[run]\n").replace(
            "recoil_cutoff_ev = 2.0",
            "recoil_cutoff_ev = 2.0\ntuning = \"fixture\""
        ))),
        "physics.tuning"
    );
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let factors: &'static [(&str, f64)] = Box::leak(Box::new([("Si", bad)]));
        let s = TuningSet {
            e_s_factors: factors,
            ..FIX
        };
        assert_eq!(
            field(&fe(&with_tuning(B_SI, "fixture"), &[s])),
            "physics.tuning"
        );
    }
    let unknown_el = TuningSet {
        e_s_factors: &[("Xx", 1.0)],
        ..FIX
    };
    assert!(fe(&with_tuning(B_SI, "fixture"), &[unknown_el])
        .to_string()
        .contains("Xx"));
    let dup = TuningSet {
        e_s_factors: &[("Si", 1.0), ("Si", 2.0)],
        ..FIX
    };
    assert!(fe(&with_tuning(B_SI, "fixture"), &[dup])
        .to_string()
        .contains("twice"));
    // Compound layer.
    let compound = B_SI.replace(
        "[target]\nsubstrate = \"Si\"\n",
        "[materials.SiO2]\ndensity_g_cm3 = 2.2\nelements = [\n  { symbol = \"Si\", atom_fraction = 1.0 },\n  { symbol = \"O\", atom_fraction = 2.0, e_d_ev = 20.0, e_s_ev = 2.0 },\n]\n[target]\nsubstrate = \"SiO2\"\n",
    );
    let e = fe(&with_tuning(&compound, "fixture"), &[FIX]);
    assert!(e.to_string().contains("single-element"), "{e}");
    // Unset energy stays an error, not a default.
    let none_set = TuningSet {
        e_s_factors: &[("Si", 1.0)],
        ..FIX
    };
    let r = resolve_fix(&with_tuning(B_SI, "fixture"), &[none_set]).unwrap();
    assert!(r.warnings.iter().any(|w| w.contains("nothing changed")));
    // A beam the set was not fitted for.
    let e = fe(
        &with_tuning(&B_SI.replace("ion = \"B\"", "ion = \"P\""), "fixture"),
        &[FIX],
    );
    assert_eq!(field(&e), "physics.tuning");
    assert!(e.to_string().contains("beam ion"), "{e}");
    // A target element the set does not list.
    let ge = B_SI
        .replace("substrate = \"Si\"", "substrate = \"Ge\"")
        .replace("[physics.energies.Si]", "[physics.energies.Ge]");
    let e = fe(&with_tuning(&ge, "fixture"), &[FIX]);
    assert!(e.to_string().contains("no factor for Ge"), "{e}");
    // A malformed energy range.
    for range in [(0.0, 1.0), (2.0, 1.0), (1.0, f64::INFINITY)] {
        let s = TuningSet {
            energy_range_ev: range,
            ..FIX
        };
        assert_eq!(
            field(&fe(&with_tuning(B_SI, "fixture"), &[s])),
            "physics.tuning"
        );
    }
}

#[test]
fn tuning_warns_outside_the_fitted_domain() {
    // B_SI: 5 keV (inside 1..10 keV) at 7 deg tilt.
    let r = resolve_fix(&with_tuning(B_SI, "fixture"), &[FIX]).unwrap();
    assert!(r.warnings.iter().any(|w| w.contains("normal incidence")));
    assert!(!r.warnings.iter().any(|w| w.contains("fitted at 1000")));
    let low = B_SI
        .replace("energy_ev = 5000.0", "energy_ev = 500.0")
        .replace("tilt_deg = 7.0", "tilt_deg = 0.0");
    let r = resolve_fix(&with_tuning(&low, "fixture"), &[FIX]).unwrap();
    assert!(r.warnings.iter().any(|w| w.contains("extrapolation")));
    assert!(!r.warnings.iter().any(|w| w.contains("normal incidence")));
    assert_eq!(r.tuning.unwrap().components[0].factor, 1.25);
}

#[test]
fn shipped_sets_are_well_formed() {
    let mut names = std::collections::BTreeSet::new();
    for s in TUNING_SETS {
        assert!(names.insert(s.name), "duplicate set name {}", s.name);
        assert_ne!(s.name, NO_TUNING);
        assert!(!s.ions.is_empty() && !s.e_s_factors.is_empty());
        assert!(!s.provenance.is_empty());
        for &(sym, k) in s.e_s_factors {
            assert!(element_by_symbol(sym).is_some(), "{sym}");
            assert!(k.is_finite() && k > 0.0, "{sym}: {k}");
        }
        // Every listed element resolves for every listed ion, once.
        for ion in s.ions {
            for &(sym, k) in s.e_s_factors {
                let text = format!(
                    "[beam]\nion = \"{ion}\"\nenergy_ev = {}\n[target]\nsubstrate = \"{sym}\"\n\
                     [physics]\nprimary_cutoff_ev = 2.0\nrecoil_cutoff_ev = 1.0\ntuning = \"{}\"\n\
                     [physics.energies.{sym}]\ne_d_ev = 10.0\n\
                     [run]\nions = 1\nseed = 1\n",
                    s.energy_range_ev.0, s.name
                );
                let r = Input::from_toml_str(&text).unwrap().resolve().unwrap();
                let c = &r.tuning.as_ref().unwrap().components[0];
                assert_eq!(c.factor, k);
                assert_eq!(c.e_s_effective_ev, c.e_s_original_ev * k);
                assert_eq!(
                    es(&r, 0, element_by_symbol(sym).unwrap().z),
                    c.e_s_effective_ev
                );
            }
        }
    }
}

const CRYSTAL_SI: &str = r#"
[[crystal]]
layers = [0]
preset = "Si"
normal = [0, 0, 1]
reference = [0, 1, 0]
wafer_rotation_deg = 45.0
p_max_nm = 0.3
[crystal.thermal]
temperature_k = 300.0
"#;

#[test]
fn crystal_resolves_with_the_beam_angles_and_round_trips() {
    let text = format!("{B_SI}{CRYSTAL_SI}");
    let i = Input::from_toml_str(&text).unwrap();
    let r = i.resolve().unwrap();
    let c = &r.crystals[0];
    assert_eq!(c.regions, vec![0]);
    assert_eq!(c.target.orientation.tilt_rad(), 7f64.to_radians());
    assert_eq!(c.target.orientation.twist_rad(), 0.0);
    assert_eq!(
        c.target.orientation.wafer_rotation_rad(),
        45f64.to_radians()
    );
    assert_eq!(c.target.p_max_m, Some(0.3e-9));
    assert_eq!(c.target.thermal.unwrap().debye_temperature_k, 640.0);
    assert!(r.models().iter().any(|m| m.role == "crystal transport"));
    let again = Input::from_toml_str(&i.to_toml_string().unwrap()).unwrap();
    assert_eq!(again, i);
    // An amorphous input echoes no crystal key.
    let a = Input::from_toml_str(B_SI).unwrap();
    assert!(a.resolve().unwrap().crystals.is_empty());
    assert!(!a.to_toml_string().unwrap().contains("crystal"));
}

#[test]
fn crystal_rejects_unsupported_physics_with_the_key() {
    let tuned = format!(
        "{}{CRYSTAL_SI}",
        B_SI.replace("[physics]\n", "[physics]\ntuning = \"es-sputter-ar-v1\"\n")
    );
    assert_eq!(field(&err(&tuned)), "physics.tuning");
    let nref = format!(
        "{B_SI}{}",
        CRYSTAL_SI.replace("reference = [0, 1, 0]\n", "")
    );
    assert!(matches!(err(&nref), InputError::Parse(m) if m.contains("reference")));
}

fn with_divergence(table: &str) -> String {
    B_SI.replace(
        "tilt_deg = 7.0\n",
        &format!("tilt_deg = 7.0\n[beam.divergence]\n{table}\n"),
    )
}

#[test]
fn beam_divergence_resolves_in_radians_and_echoes() {
    assert_eq!(
        Input::from_toml_str(B_SI)
            .unwrap()
            .resolve()
            .unwrap()
            .divergence,
        crate::ion::crystal::Divergence::None
    );
    let text = with_divergence("model = \"uniform-cone\"\nhalf_angle_deg = 2.0");
    let i = Input::from_toml_str(&text).unwrap();
    let r = i.resolve().unwrap();
    assert_eq!(
        r.divergence,
        crate::ion::crystal::Divergence::UniformCone {
            half_angle_rad: 2f64.to_radians()
        }
    );
    // The echo (and so the output metadata) keeps the input spelling, and the
    // TOML round-trips.
    assert_eq!(r.input.beam.divergence, i.beam.divergence);
    assert_eq!(
        Input::from_toml_str(&i.to_toml_string().unwrap()).unwrap(),
        i
    );
}

#[test]
fn bad_beam_divergence_is_diagnosed_with_the_field() {
    for (table, want) in [
        (
            "model = \"gaussian\"\nsigma_deg = -1.0",
            "beam.divergence.sigma_deg",
        ),
        (
            "model = \"gaussian\"\nsigma_deg = nan",
            "beam.divergence.sigma_deg",
        ),
        (
            "model = \"gaussian\"\nsigma_deg = 30.0",
            "beam.divergence.sigma_deg",
        ),
        (
            "model = \"uniform-cone\"\nhalf_angle_deg = inf",
            "beam.divergence.half_angle_deg",
        ),
    ] {
        let e = err(&with_divergence(table));
        assert_eq!(field(&e), want, "{table}");
    }
    let dynamic = with_divergence("model = \"gaussian\"\nsigma_deg = 0.1").replace(
        "[run]",
        "[dynamic]\nfluence_cm2 = 1e14\nions_per_step = 5\n[run]",
    );
    assert_eq!(field(&err(&dynamic)), "beam.divergence");
}

fn with_spectrum(lines: &str) -> String {
    B_SI.replace("energy_ev = 5000.0\n", &format!("{lines}\n"))
}

const TWO_LINES: &str = "spectrum = [{ energy_ev = 1000.0, weight = 3.0 }, \
                         { energy_ev = 2000.0, weight = 1.0 }]";

#[test]
fn beam_spectrum_resolves_normalises_and_echoes() {
    assert!(Input::from_toml_str(B_SI)
        .unwrap()
        .resolve()
        .unwrap()
        .spectrum
        .is_none());
    let i = Input::from_toml_str(&with_spectrum(TWO_LINES)).unwrap();
    let r = i.resolve().unwrap();
    let sp = r.spectrum.as_ref().expect("spectrum");
    assert_eq!(sp.lines(), &[(1000.0, 0.75), (2000.0, 0.25)]);
    // The engine beam carries the largest line.
    assert_eq!(r.beam.energy_ev, 2000.0);
    // The echo keeps the input spelling (raw weights) and round-trips.
    assert_eq!(r.input.beam.spectrum, i.beam.spectrum);
    assert_eq!(r.input.beam.energy_ev, None);
    assert_eq!(
        Input::from_toml_str(&i.to_toml_string().unwrap()).unwrap(),
        i
    );
}

#[test]
fn beam_spectrum_input_errors_name_the_field() {
    // Both, or neither, of energy_ev and spectrum.
    let both = B_SI.replace("tilt_deg", &format!("{TWO_LINES}\ntilt_deg"));
    assert_eq!(field(&err(&both)), "beam");
    let neither = B_SI.replace("energy_ev = 5000.0\n", "");
    assert_eq!(field(&err(&neither)), "beam");
    // Empty list, bad weight, bad energy.
    assert_eq!(
        field(&err(&with_spectrum("spectrum = []"))),
        "beam.spectrum"
    );
    for (lines, f) in [
        (
            "spectrum = [{ energy_ev = 1000.0, weight = 0.0 }]",
            "beam.spectrum[0].weight",
        ),
        (
            "spectrum = [{ energy_ev = 1000.0, weight = -1.0 }]",
            "beam.spectrum[0].weight",
        ),
        (
            "spectrum = [{ energy_ev = 1000.0, weight = 1.0 }, { energy_ev = -5.0, weight = 1.0 }]",
            "beam.spectrum[1].energy_ev",
        ),
    ] {
        assert_eq!(field(&err(&with_spectrum(lines))), f, "{lines}");
    }
    // The primary cutoff is checked against the smallest line.
    let low = with_spectrum(
        "spectrum = [{ energy_ev = 4.0, weight = 1.0 }, { energy_ev = 9000.0, weight = 1.0 }]",
    );
    assert_eq!(field(&err(&low)), "physics.primary_cutoff_ev");
    // Unknown keys in a line are refused.
    assert!(Input::from_toml_str(&with_spectrum(
        "spectrum = [{ energy_ev = 1000.0, weight = 1.0, tilt = 1.0 }]"
    ))
    .is_err());
}

// --- [[target.solids]] ---

/// A layer-stack-free input with the given `[[target.solids]]` body.
fn with_solids(solids: &str) -> String {
    format!(
        r#"
[beam]
ion = "B"
energy_ev = 5000.0
tilt_deg = 7.0

[target]
{solids}

[physics]
primary_cutoff_ev = 5.0
recoil_cutoff_ev = 2.0
[physics.energies.Si]
e_d_ev = 15.0

[run]
ions = 10
seed = 1
"#
    )
}

const MASKED_SI: &str = r#"
[[target.solids]]
shape = "cuboid"
material = "Si"
lo_nm = [0.0, -500.0, -500.0]
hi_nm = [300.0, 500.0, 500.0]
"#;

#[test]
fn solids_parse_every_shape() {
    // Cuboid.
    let r = Input::from_toml_str(&with_solids(MASKED_SI))
        .unwrap()
        .resolve()
        .unwrap();
    let g = match &r.target {
        Target::Csg(g) => g,
        Target::Stack(_) => panic!("expected a CSG target"),
    };
    assert_eq!(g.n_regions(), 1);
    assert_eq!(r.layers.len(), 1);
    assert_eq!(r.layers[0].source, "Si");
    let (lo, hi) = g.bounds();
    assert_eq!(lo, [0.0, -500.0 * 1e-9, -500.0 * 1e-9]);
    assert_eq!(hi, [300.0 * 1e-9, 500.0 * 1e-9, 500.0 * 1e-9]);

    // Cylinder with an axis that is not a coordinate axis: accepted (next
    // to a cuboid that holds the scene's default entry point), and the axis
    // arrives at the engine normalised.
    let cyl = with_solids(&format!(
        "{MASKED_SI}[[target.solids]]\nshape = \"cylinder\"\nmaterial = \"Si\"\nbase_nm = [400.0, 0.0, 0.0]\naxis = [1.0, 2.0, 3.0]\nradius_nm = 50.0\nheight_nm = 200.0"
    ));
    let r = Input::from_toml_str(&cyl).unwrap().resolve().unwrap();
    let g = match &r.target {
        Target::Csg(g) => g,
        Target::Stack(_) => panic!("expected a CSG target"),
    };
    assert_eq!(g.n_regions(), 2);
    let axis = match g.solid(1) {
        Csg::Primitive(crate::geometry::Primitive::Cylinder { axis, .. }) => *axis,
        s => panic!("expected a cylinder, got {s:?}"),
    };
    let l = (14.0f64).sqrt();
    assert!(
        (axis[0] - 1.0 / l).abs() < 1e-12 && (axis[2] - 3.0 / l).abs() < 1e-12,
        "{axis:?}"
    );

    // Half-space bounded only by an intersection with a cuboid: accepted.
    let bounded = with_solids(
        r#"[[target.solids]]
shape = "intersection"
material = "Si"
of = [
  { shape = "half_space", normal = [0.0, 0.0, -1.0], offset_nm = 100.0 },
  { shape = "cuboid", lo_nm = [0.0, -50.0, -50.0], hi_nm = [200.0, 50.0, 50.0] },
]"#,
    );
    let r = Input::from_toml_str(&bounded).unwrap().resolve().unwrap();
    assert_eq!(r.geometry().n_regions(), 1);

    // Echo of a solids input round-trips through TOML.
    let i = Input::from_toml_str(&bounded).unwrap();
    let back = Input::from_toml_str(&toml::to_string(&i).unwrap()).unwrap();
    assert_eq!(back, i);
    let r = i.resolve().unwrap();
    let back = Input::from_toml_str(&toml::to_string(&r.input).unwrap()).unwrap();
    assert_eq!(back, r.input);
}

#[test]
fn solids_errors_name_the_key() {
    // An unknown material reference.
    let e = err(&with_solids(
        &MASKED_SI.replace("material = \"Si\"", "material = \"Bananium\""),
    ));
    assert_eq!(field(&e), "target.solids[0].material");
    // A lone half-space is unbounded.
    let e = err(&with_solids(
        "[[target.solids]]\nshape = \"half_space\"\nmaterial = \"Si\"\nnormal = [0.0, 0.0, -1.0]\noffset_nm = 100.0",
    ));
    assert_eq!(field(&e), "target.solids[0]");
    assert!(e.to_string().contains("unbounded"), "{e}");
    // A zero cylinder axis.
    let e = err(&with_solids(
        "[[target.solids]]\nshape = \"cylinder\"\nmaterial = \"Si\"\nbase_nm = [0.0, 0.0, 0.0]\naxis = [0.0, 0.0, 0.0]\nradius_nm = 50.0\nheight_nm = 200.0",
    ));
    assert_eq!(field(&e), "target.solids[0].axis");
    // An inverted cuboid.
    let e = err(&with_solids(
        &MASKED_SI.replace("hi_nm = [300.0", "hi_nm = [-300.0"),
    ));
    assert_eq!(field(&e), "target.solids[0]");
    // An entry point in vacuum: two disjoint solids, so the scene's
    // front-face centre (the hull's) misses every solid.
    let e = err(&with_solids(
        r#"[[target.solids]]
shape = "cuboid"
material = "Si"
lo_nm = [0.0, -50.0, -50.0]
hi_nm = [100.0, 50.0, 50.0]

[[target.solids]]
shape = "cuboid"
material = "Si"
lo_nm = [0.0, 200.0, 200.0]
hi_nm = [100.0, 300.0, 300.0]"#,
    ));
    assert_eq!(field(&e), "target.solids");
    assert!(e.to_string().contains("entry point"), "{e}");

    // Combinations with the other target kinds are refused.
    let both = with_solids(&format!(
        "{MASKED_SI}\n[[target.layers]]\nmaterial = \"Si\"\nthickness_nm = 10.0"
    ));
    assert_eq!(field(&err(&both)), "target.solids");
    let substrate = with_solids(&format!("substrate = \"Si\"\n\n{MASKED_SI}"));
    assert_eq!(field(&err(&substrate)), "target.solids");
    let crystal = with_solids(&format!(
        "{MASKED_SI}\n[[crystal]]\nlayers = [0]\npreset = \"Si\"\nnormal = [0, 0, 1]\nreference = [1, 0, 0]"
    ));
    assert_eq!(field(&err(&crystal)), "crystal");
    let dynamic = with_solids(&format!(
        "{MASKED_SI}\n[dynamic]\nfluence_cm2 = 1e13\nions_per_step = 100"
    ));
    assert_eq!(field(&err(&dynamic)), "target.solids");
    // Neither layers/substrate nor solids.
    let e = err(&with_solids(""));
    assert_eq!(field(&e), "target");
    // Unknown keys inside a solid are refused (deny_unknown_fields).
    let unknown = Input::from_toml_str(&with_solids(&format!("{MASKED_SI}width_nm = 1.0")));
    assert!(unknown.is_err(), "unknown solid key must be a parse error");
}

#[test]
fn solids_share_one_material_per_two_solids() {
    // Two solids, one material: one region each, and one shared material
    // index, so crossing between them is not an event.
    let two = with_solids(&format!(
        "{MASKED_SI}[[target.solids]]\nshape = \"cuboid\"\nmaterial = \"Si\"\nlo_nm = [300.0, -500.0, -500.0]\nhi_nm = [600.0, 500.0, 500.0]"
    ));
    let r = Input::from_toml_str(&two).unwrap().resolve().unwrap();
    let g = r.geometry();
    assert_eq!(g.n_regions(), 2);
    assert_eq!(g.n_materials(), 1);
    assert_eq!(g.material_index(0), g.material_index(1));
}
