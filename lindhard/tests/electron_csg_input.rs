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
