//! `[[target.solids]]` in an electron input (#1049): the CSG scene resolves
//! through the same rules as the ion input (one region per solid in listing
//! order, the first listed owning an overlap, the beam entering at the centre
//! of the scene's front face), a solids target together with layers or a
//! substrate is refused naming the key, and the step barrier and the dose
//! tally, which both need a layer stack, are refused at resolution too.
//!
//! The target of a one-cuboid input is then transported against the
//! equivalent `[[target.layers]]` slab: a stack is laterally infinite and a
//! cuboid is finite in every direction, so the two agree where the cuboid's
//! side faces are out of reach. Both runs take the same seed, so they draw
//! the same random stream and follow the same histories; the agreement is
//! **not** bit for bit, because the two geometry back ends place an electron
//! on a face differently (a stack sets the depth to the face value exactly, a
//! CSG scene computes the point along the flight), and it is **not**
//! statistical either: the integer counts must be identical and the energies
//! agree to rounding. The tolerances are far above that rounding and far
//! below any systematic difference.

use std::path::{Path, PathBuf};

use lindhard::electron::beam::BeamProfile;
use lindhard::electron::transport::SummaryTally;
use lindhard::exposure::{direct_dose, DirectConfig, Grid, Shot};
use lindhard::input::electron::{assemble, ElectronInput, ResolvedElectron};
use lindhard::input::{InputError, Target};
use lindhard::tally::ElectronReport;

mod common;
use common::with_threads;

fn examples() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../examples/electron")
}

const SUBSTRATE: &str = "[target]\nsubstrate = \"Si\"\n";

/// A 10 keV electron run on a 30 nm Si slab, as a layers-only stack (no
/// substrate, so it has a back face like the cuboid).
fn toml(target: &str) -> String {
    format!(
        r#"
[electron.beam]
energy_ev = 10000.0

[electron.transport]
cutoff_ev = 20.0

[electron.elastic]
potential = "thomas-fermi-yukawa"

[electron.tables]
min_energy_ev = 20.0
points_per_decade = 3.0

[electron.materials.Si]
optical_elf = "synthetic_plasmon_elf.toml"

{target}

[run]
histories = 10
seed = 1
"#
    )
}

const STACK: &str = "[[target.layers]]\nmaterial = \"Si\"\nthickness_nm = 30.0\n";

/// One cuboid: the 30 nm slab, 10 um wide so that no electron reaches a
/// side face.
const CUBOID: &str = "[[target.solids]]\nshape = \"cuboid\"\nmaterial = \"Si\"\n\
                      lo_nm = [0.0, -5000.0, -5000.0]\nhi_nm = [30.0, 5000.0, 5000.0]\n";

fn resolve(text: &str) -> Result<ResolvedElectron, InputError> {
    ElectronInput::from_toml_str(text).and_then(|i| i.resolve_in(&examples()))
}

#[test]
fn solids_with_a_substrate_are_refused_naming_the_key() {
    // The defect the issue reports: the solids used to be dropped without a
    // message and the run went on the substrate alone.
    let e = resolve(&toml(&format!("{SUBSTRATE}{CUBOID}"))).unwrap_err();
    assert_eq!(
        e,
        InputError::Invalid {
            field: "target.solids".to_string(),
            message: "not supported together with [[target.layers]] or target.substrate; \
                      give one target kind"
                .to_string()
        }
    );
    let e = resolve(&toml(&format!("{STACK}{CUBOID}"))).unwrap_err();
    assert_eq!(
        e,
        InputError::Invalid {
            field: "target.solids".to_string(),
            message: "not supported together with [[target.layers]] or target.substrate; \
                      give one target kind"
                .to_string()
        }
    );
}

#[test]
fn solids_with_the_step_barrier_are_refused_naming_the_boundary_key() {
    let text = toml(CUBOID).replace(
        "cutoff_ev = 20.0",
        "cutoff_ev = 20.0\nboundary = \"step-barrier\"",
    );
    let e = resolve(&text).unwrap_err();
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

#[test]
fn solids_with_a_dose_tally_are_refused_naming_the_key() {
    let text = toml(&format!(
        "{CUBOID}\n[electron.tally.dose]\ntransmission = true\n"
    ));
    let e = resolve(&text).unwrap_err();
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

/// Resolve `text` and assemble its engine through the library's one path.
fn engine(text: &str) -> (ResolvedElectron, assemble::Engine) {
    let r = resolve(text).unwrap();
    let tables = assemble::material_tables(&r).unwrap();
    let e = assemble::transport(&r, &tables).unwrap();
    (r, e)
}

fn report(e: &assemble::Engine, r: &ResolvedElectron, n: u64, seed: u64) -> ElectronReport {
    let proto = e.tally(r.tally.clone()).unwrap();
    e.run(seed, n, 16, &r.primary, || proto.clone())
        .unwrap()
        .tally
        .report()
}

fn threshold_target(
    resist_affinity: f64,
    si_affinity: f64,
) -> (ResolvedElectron, assemble::Engine) {
    let text = include_str!("../../examples/electron/e_10keV_si_masked.toml")
        .replace(
            "energy_ev = 10000.0",
            "energy_ev = 17.0\nlanding_nm = [-100.0, 0.0]",
        )
        .replace(
            "affinity_ev = 1.0",
            &format!("affinity_ev = {resist_affinity:.1}"),
        )
        .replace(
            "affinity_ev = 3.0",
            &format!("affinity_ev = {si_affinity:.1}"),
        )
        .replace("40.0, 1500.0", "2.0, 1500.0")
        .replace("3000.0, 1500.0", "2.0, 1500.0");
    engine(&text)
}

#[test]
fn offset_beams_and_direct_shots_use_the_landing_material_threshold() {
    let grid = Grid {
        x0_m: -1e-7,
        y0_m: 0.0,
        dx_m: 2e-8,
        dy_m: 2e-8,
        nx: 1,
        ny: 1,
    };
    let config = DirectConfig {
        histories_per_shot: 16,
        replicas: 2,
        chunk_size: 8,
        seed: 1,
        depth_lo_m: 0.0,
        depth_hi_m: 2e-9,
    };
    // The entry point belongs to Resist. The beam and the shot land in Si.
    for (resist_affinity, si_affinity, expected_error) in
        [(6.0, 3.0, None), (1.0, 6.0, Some("19 eV"))]
    {
        let (r, e) = threshold_target(resist_affinity, si_affinity);
        let run = e.run_beam(1, 16, 8, &r.primary, &r.beam, SummaryTally::default);
        let dose = direct_dose(
            e.csg().unwrap(),
            &r.primary,
            &[Shot::point(r.beam.landing_m[0], r.beam.landing_m[1], 1.0)],
            0.0,
            &grid,
            &config,
        );
        if let Some(threshold) = expected_error {
            for error in [run.unwrap_err().to_string(), dose.unwrap_err().to_string()] {
                assert!(
                    error.contains("primary energy") && error.contains(threshold),
                    "{error}"
                );
            }
        } else {
            assert_eq!(run.unwrap().tally.histories, 16);
            assert!(dose.is_ok(), "{dose:?}");
        }
    }
}

#[test]
fn each_sample_of_a_finite_beam_uses_its_landing_material_threshold() {
    let (r, e) = threshold_target(6.0, 3.0);
    let mut beam = r.beam;
    beam.profile = BeamProfile::Rectangle {
        width_y_m: 100e-9,
        width_z_m: 100e-9,
    };
    // The whole beam lands in Si at first, then the wider profile reaches
    // Resist even though its centre still lies in Si.
    e.run_beam(1, 32, 8, &r.primary, &beam, SummaryTally::default)
        .unwrap();
    beam.profile = BeamProfile::Rectangle {
        width_y_m: 400e-9,
        width_z_m: 100e-9,
    };
    let error = e
        .run_beam(1, 32, 8, &r.primary, &beam, SummaryTally::default)
        .unwrap_err()
        .to_string();
    assert!(
        error.contains("primary energy") && error.contains("21 eV"),
        "{error}"
    );
}

#[test]
fn cuboid_target_follows_the_equivalent_stack() {
    let (rs, es) = engine(&toml(STACK));
    let (rc, ec) = engine(&toml(CUBOID));
    assert!(matches!(rs.target, Target::Stack(_)) && es.stack().is_some());
    assert!(matches!(rc.target, Target::Csg(_)) && ec.csg().is_some());
    assert!(es.csg().is_none() && ec.stack().is_none());
    assert_eq!(ec.geometry().n_regions(), 1);

    let n = 3_000;
    let a = report(&es, &rs, n, 7);
    let b = report(&ec, &rc, n, 7);
    // The sizing: no electron reaches a side face, and the slab is thin
    // enough to transmit and thick enough to backscatter some.
    assert_eq!(b.fates.escaped_side, 0, "a side escape biases the profile");
    assert_eq!(b.budget.escaped_side_ev, 0.0);
    assert!(b.side.is_none());
    assert!(a.front.count > 0 && a.back.count > 0);
    assert!(b.budget.relative_imbalance < 1e-12);

    // Same seed, so the same stream and the same histories: the integer
    // counts are identical, and the energies agree to the rounding of the
    // crossing points (module docs).
    assert_eq!(a.fates, b.fates);
    assert_eq!(a.front.count, b.front.count);
    assert_eq!(a.back.count, b.back.count);
    for (x, y) in [
        (a.budget.deposited_ev, b.budget.deposited_ev),
        (a.budget.escaped_ev, b.budget.escaped_ev),
        (a.deposition.per_layer_ev[0], b.deposition.per_layer_ev[0]),
    ] {
        assert!((x - y).abs() <= 1e-9 * x.abs().max(y.abs()), "{x} vs {y}");
    }
}

#[test]
fn cuboid_results_are_bit_identical_across_thread_counts() {
    let (r, e) = engine(&toml(CUBOID));
    let proto = e.tally(r.tally.clone()).unwrap();
    let mut tallies = Vec::new();
    for threads in [1, 2, 8] {
        tallies.push(with_threads(threads, || {
            e.run(0xC5B, 3_000, 16, &r.primary, || proto.clone())
                .unwrap()
                .tally
        }));
    }
    assert_eq!(tallies[0], tallies[1]);
    assert_eq!(tallies[0], tallies[2]);
}

/// A 30 nm slab 60 nm wide: electrons leave through its side faces too, and
/// the side escapes are in the energy balance.
#[test]
fn electrons_leave_a_narrow_cuboid_through_its_side_faces() {
    let narrow = CUBOID.replace("-5000.0", "-30.0").replace("5000.0", "30.0");
    let (r, e) = engine(&toml(&narrow));
    let b = report(&e, &r, 3_000, 11);
    assert!(b.fates.escaped_side > 0 && b.fates.escaped_front > 0);
    let side = b.side.expect("side escapes are reported");
    assert!(side.count > 0 && b.budget.escaped_side_ev > 0.0);
    assert!(b.budget.relative_imbalance < 1e-12);
    assert!(
        (b.budget.escaped_ev
            - (b.budget.escaped_front_ev + b.budget.escaped_back_ev + b.budget.escaped_side_ev))
            .abs()
            <= 1e-9 * b.budget.escaped_ev
    );
}

#[test]
fn translating_the_scene_preserves_beam_relative_scores() {
    let target = CUBOID.replace("30.0,", "3000.0,");
    let shifted = target
        .replace("-5000.0, -5000.0", "5000.0, -25000.0")
        .replace("5000.0, 5000.0", "15000.0, -15000.0");
    let grids = r#"
[electron.tally.cylindrical]
r = { lo_nm = 0.0, hi_nm = 1500.0, bins = 15 }
depth = { lo_nm = 0.0, hi_nm = 3000.0, bins = 3 }
[electron.tally.psf]
depth_lo_nm = 0.0
depth_hi_nm = 3000.0
r_min_nm = 1.0
r_max_nm = 1500.0
bins = 8
"#;
    let score = |target| {
        let (r, e) = engine(&format!("{}{grids}", toml(target)));
        report(&e, &r, 32, 1)
    };
    let (a, b) = (score(&target), score(&shifted));
    assert!(a.budget.deposited_ev > 0.0 && a.stopping_points.stopped > 1);
    assert_eq!(a.deposition.cylindrical, b.deposition.cylindrical);
    assert_eq!(a.deposition.psf, b.deposition.psf);
    assert_eq!(a.charge.cylindrical, b.charge.cylindrical);
    let (ga, gb) = (a.generation_volume.unwrap(), b.generation_volume.unwrap());
    for (u, v) in [
        (ga.mean_radius_m, gb.mean_radius_m),
        (ga.rms_radius_m, gb.rms_radius_m),
        (ga.radius_std_dev_m, gb.radius_std_dev_m),
        (
            a.stopping_points.radial.unwrap().mean,
            b.stopping_points.radial.unwrap().mean,
        ),
        (ga.mean_m[1] + 1e-5, gb.mean_m[1]),
        (ga.mean_m[2] - 2e-5, gb.mean_m[2]),
    ] {
        assert!((u - v).abs() < 1e-17, "{u} vs {v}");
    }
}

#[test]
fn side_polar_angle_uses_the_surface_normal() {
    let target = CUBOID
        .replace("-5000.0, -5000.0", "-0.001, -5000.0")
        .replace("5000.0, 5000.0", "0.001, 5000.0");
    let text = toml(&target).replace(
        "energy_ev = 10000.0",
        "energy_ev = 10000.0\ntilt_deg = 78.0",
    );
    let (r, e) = engine(&format!(
        "{text}\n[electron.tally]\nescape_polar_bins = 18\n"
    ));
    let b = report(&e, &r, 16, 1);
    let side = b.side.unwrap();
    assert_eq!(side.fast.count, 16);
    assert_eq!(side.energy_ev, b.budget.incident_ev);
    // The side normal points along y, 12 degrees from the flight.
    assert_eq!(side.fast.polar_histogram.counts[2], 16);
}

#[test]
fn a_same_material_face_preserves_the_flight_and_updates_its_region() {
    // Both slices are far thinner than the mean free path. A flight from
    // the entry to the absorbing back face can cross both in one query.
    let front = CUBOID.replace("30.0,", "0.01,");
    let back = front
        .replace("lo_nm = [0.0,", "lo_nm = [0.01,")
        .replace("hi_nm = [0.01,", "hi_nm = [0.02,");
    let text = toml(&format!("{front}{back}")).replace(
        "cutoff_ev = 20.0",
        "cutoff_ev = 20.0\nescape_rule = \"front-only\"",
    );
    let (r, e) = engine(&text);
    let score = report(&e, &r, 16, 1);
    assert_eq!(e.geometry().n_materials(), 1);
    assert!(score.fates.absorbed > 0);
    assert_eq!(
        score.charge.per_layer.counts[1].stopped_primary,
        score.fates.absorbed
    );
}

#[test]
fn solids_with_bremsstrahlung_are_refused_naming_the_key() {
    let text = toml(&format!("{CUBOID}\n[electron.bremsstrahlung]\n"));
    let e = resolve(&text).unwrap_err();
    assert!(
        matches!(&e, InputError::Invalid { field, .. } if field == "electron.bremsstrahlung"),
        "{e:?}"
    );
}
