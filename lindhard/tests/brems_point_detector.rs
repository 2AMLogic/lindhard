//! Checks of the point-detector estimate of
//! `examples/point_detector/mod.rs` (issue #566).

mod common;
#[path = "../examples/point_detector/mod.rs"]
mod point_detector;

use std::path::Path;

use lindhard::electron::transport::{
    BremsPhoton, ElectronState, ElectronTally, Face, Fate, PhotonOutcome,
};
use lindhard::geometry::Stack;
use lindhard::input::electron::{ElectronInput, ResolvedElectron};
use lindhard::material::Material;
use lindhard::photon::{PhotonSource, PhotonTable, PhotonTransport};
use lindhard::rng::stream;
use point_detector::{aperture, Acceptance, Batch, PointDetector};

fn resolve_setup(beam: &str, target: &str) -> ResolvedElectron {
    let input = format!(
        r#"
[electron.beam]
energy_ev = 5000.0
{beam}

[electron.transport]
cutoff_ev = 50.0

[electron.elastic]
potential = "thomas-fermi-yukawa"

[electron.materials.Si]
optical_elf = "synthetic_plasmon_elf.toml"

{target}

[run]
histories = 10
seed = 1
"#
    );
    let example_data = Path::new(env!("CARGO_MANIFEST_DIR")).join("../examples/electron");
    ElectronInput::from_toml_str(&input)
        .unwrap()
        .resolve_in(&example_data)
        .unwrap()
}

const SUBSTRATE: &str = "[target]\nsubstrate = \"Si\"";

#[test]
fn the_setup_requires_one_semi_infinite_material() {
    assert_eq!(
        point_detector::validate_setup(&resolve_setup("", SUBSTRATE)),
        Ok(())
    );
    let foil = "[[target.layers]]\nmaterial = \"Si\"\nthickness_nm = 1.0";
    for target in [foil.to_owned(), format!("{SUBSTRATE}\n{foil}")] {
        assert_eq!(
            point_detector::validate_setup(&resolve_setup("", &target)),
            Err("the target must be a single semi-infinite material")
        );
    }
}

#[test]
fn the_setup_rejects_beam_settings_the_example_cannot_use() {
    for beam in [
        "landing_nm = [1.0, 0.0]",
        "[electron.beam.profile]\nmodel = \"disc\"\nradius_nm = 1.0",
        "[electron.beam.divergence]\nmodel = \"uniform-cone\"\nhalf_angle_deg = 10.0",
    ] {
        assert_eq!(
            point_detector::validate_setup(&resolve_setup(beam, SUBSTRATE)),
            Err("the beam must be a point beam at the origin without divergence")
        );
    }
}

fn acceptance() -> Acceptance {
    Acceptance {
        window_ev: [2000.0, 25_000.0],
        exclude_ev: vec![[7000.0, 9000.0]],
        detector_polar_deg: 45.0,
        detector_azimuth_deg: 0.0,
        ring_deg: [40.0, 50.0],
    }
}

/// One history of one photon emitted at `depth` by an electron moving along
/// `u`, leaving the run by `outcome`.
fn score(
    a: &Acceptance,
    mu: f64,
    k: f64,
    depth: f64,
    u: [f64; 3],
    outcome: PhotonOutcome,
) -> Batch {
    let attenuation = move |_: f64| mu;
    let mut tally = PointDetector::new(a, &attenuation);
    let state = ElectronState {
        region: 0,
        pos: [depth, 0.0, 0.0],
        dir: u,
        energy_ev: 1000.0,
        layer: 0,
    };
    tally.bremsstrahlung(
        &state,
        &BremsPhoton {
            energy_ev: k,
            position: state.pos,
            direction: [-1.0, 0.0, 0.0],
            outcome,
        },
    );
    tally.end_history(0, Fate::Stopped);
    tally.into_batches().remove(0)
}

fn absorbed() -> PhotonOutcome {
    PhotonOutcome::Absorbed {
        deposits: Vec::new(),
    }
}

#[test]
fn detector_direction_is_at_right_angles_to_the_beam() {
    let n = acceptance().detector();
    let beam = [
        std::f64::consts::FRAC_1_SQRT_2,
        std::f64::consts::FRAC_1_SQRT_2,
        0.0,
    ];
    assert!((n[0] * beam[0] + n[1] * beam[1] + n[2] * beam[2]).abs() < 1e-15);
    assert!(n[0] < 0.0 && n[1] > 0.0);
    // The ring of the ring-average comparison.
    assert!((acceptance().ring_solid_angle_sr() - 0.774).abs() < 5e-4);
}

#[test]
fn score_is_the_dipole_pattern_times_the_attenuation() {
    let a = acceptance();
    let (k, mu, depth) = (5000.0, 1.0e5, 2.0e-6);
    let n = a.detector();
    let base = k * 3.0 / (16.0 * std::f64::consts::PI)
        * (-mu * depth / std::f64::consts::FRAC_1_SQRT_2).exp();
    // Electron moving at the detector: pattern 1 + 1; across it: 1 + 0.
    let along = score(&a, mu, k, depth, n, absorbed());
    let across = score(&a, mu, k, depth, [0.0, 0.0, 1.0], absorbed());
    assert!((along.detector_ev_per_sr / (2.0 * base) - 1.0).abs() < 1e-12);
    assert!((across.detector_ev_per_sr / base - 1.0).abs() < 1e-12);
    assert_eq!(along.emitted, 1);
}

#[test]
fn ring_average_matches_a_direct_quadrature() {
    let a = acceptance();
    let (k, mu, depth) = (4000.0, 3.0e5, 3.0e-6);
    let u = [0.48, -0.6, 0.64];
    let got = score(&a, mu, k, depth, u, absorbed()).ring_ev_per_sr;
    let (lo, hi) = (50f64.to_radians().cos(), 40f64.to_radians().cos());
    let (nc, np) = (2000, 360);
    let mut sum = 0.0;
    for i in 0..nc {
        let c = lo + (hi - lo) * (i as f64 + 0.5) / nc as f64;
        let s = (1.0 - c * c).sqrt();
        for j in 0..np {
            let phi = std::f64::consts::TAU * j as f64 / np as f64;
            let dot = -c * u[0] + s * phi.cos() * u[1] + s * phi.sin() * u[2];
            sum += (1.0 + dot * dot) * (-mu * depth / c).exp();
        }
    }
    let want = k * 3.0 / (16.0 * std::f64::consts::PI) * sum / (nc * np) as f64;
    assert!((got / want - 1.0).abs() < 1e-6, "{got} {want}");
}

#[test]
fn window_and_exclusion_are_half_open() {
    let a = acceptance();
    for (k, inside) in [
        (1999.0, false),
        (2000.0, true),
        (7000.0, false),
        (8999.0, false),
        (9000.0, true),
        (25_000.0, false),
    ] {
        let b = score(&a, 0.0, k, 0.0, [1.0, 0.0, 0.0], absorbed());
        assert_eq!(b.emitted == 1, inside, "{k}");
        assert_eq!(b.detector_ev_per_sr > 0.0, inside, "{k}");
    }
}

#[test]
fn escapes_in_the_ring_are_split_by_whether_they_scattered() {
    let a = acceptance();
    let escaped = |energy_ev, direction: [f64; 3], uncollided| PhotonOutcome::Escaped {
        face: Face::Front,
        energy_ev,
        direction,
        cos_exit: std::f64::consts::FRAC_1_SQRT_2,
        deposits: Vec::new(),
        uncollided,
    };
    // `score` emits along -x.
    let straight = score(
        &a,
        0.0,
        5000.0,
        0.0,
        [1.0, 0.0, 0.0],
        escaped(5000.0, [-1.0, 0.0, 0.0], true),
    );
    assert_eq!((straight.ring_uncollided, straight.ring_scattered), (1, 0));
    let turned = score(
        &a,
        0.0,
        5000.0,
        0.0,
        [1.0, 0.0, 0.0],
        escaped(4900.0, [-0.6, 0.8, 0.0], false),
    );
    assert_eq!((turned.ring_uncollided, turned.ring_scattered), (0, 1));
    assert_eq!(turned.ring_scattered_ev, 4900.0);
}

/// The transport normalises the emission direction, so a photon that leaves
/// without interacting can carry an exit direction that differs from it in the
/// last bits. It is still uncollided.
#[test]
fn an_oblique_direct_escape_from_the_transport_is_uncollided() {
    let material = Material::from_atom_fractions(&[(13, 1.0)], Some(2700.0)).unwrap();
    let stack = Stack::new(vec![(material, 1.0)], None).unwrap();
    let table = PhotonTable::standard();
    let transport = PhotonTransport::new(&stack, &table).unwrap();
    // A unit direction 45 degrees from the outward normal that normalising
    // changes.
    let normalised = |d: [f64; 3]| {
        let n = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        d.map(|v| v / n)
    };
    let direction = (0..1000)
        .map(|i| {
            let (s, c) = (f64::from(i) * 1e-3).sin_cos();
            let h = std::f64::consts::FRAC_1_SQRT_2;
            [-h, h * c, h * s]
        })
        .find(|&d| normalised(d) != d)
        .expect("some direction changes on normalising");
    let source = PhotonSource {
        energy_ev: 5000.0,
        position: Some([1.0e-12, 0.0, 0.0]),
        direction,
    };
    let outcome = transport.trace(&source, &mut stream(1, 0), None);
    let PhotonOutcome::Escaped {
        direction: exit,
        uncollided,
        ..
    } = &outcome
    else {
        panic!("{outcome:?}");
    };
    assert!(*uncollided);
    assert_ne!(*exit, direction);

    let a = acceptance();
    let attenuation = |_: f64| 0.0;
    let mut tally = PointDetector::new(&a, &attenuation);
    let state = ElectronState {
        region: 0,
        pos: [1.0e-12, 0.0, 0.0],
        dir: [1.0, 0.0, 0.0],
        energy_ev: 1000.0,
        layer: 0,
    };
    tally.bremsstrahlung(
        &state,
        &BremsPhoton {
            energy_ev: source.energy_ev,
            position: state.pos,
            direction,
            outcome,
        },
    );
    tally.end_history(0, Fate::Stopped);
    let batch = tally.into_batches().remove(0);
    assert_eq!((batch.ring_uncollided, batch.ring_scattered), (1, 0));
}

#[test]
fn chunks_stay_separate_and_in_order() {
    let a = acceptance();
    let mu = |_: f64| 0.0;
    let mut total = PointDetector::new(&a, &mu);
    for n in [2, 3] {
        let mut chunk = PointDetector::new(&a, &mu);
        for i in 0..n {
            chunk.end_history(i, Fate::Stopped);
        }
        total.merge(chunk);
    }
    let histories: Vec<u64> = total.into_batches().iter().map(|b| b.histories).collect();
    assert_eq!(histories, [2, 3]);
}

#[test]
fn aperture_window_is_finite_and_covered_by_the_generated_spectrum() {
    let mut a = acceptance();
    assert!(a.validate_window(2000.0).is_ok());
    assert!(a.validate_window(2500.0).is_err());
    for window in [
        [2000.0, 2000.0],
        [2000.0, f64::NAN],
        [2000.0, f64::INFINITY],
    ] {
        a.window_ev = window;
        assert!(a.validate_window(2000.0).is_err());
    }
    a.window_ev = [2000.0, 5000.0];
    assert!(a.validate_window(2000.0).is_err()); // exclusion above the window
}

#[test]
fn aperture_moments_are_bit_identical_across_threads() {
    use lindhard::electron::transport::{Primary, Transport, TransportConfig};
    use lindhard::photon::KramersBrems;

    let table = PhotonTable::standard();
    let stack =
        Stack::semi_infinite(Material::from_atom_fractions(&[(13, 1.0)], Some(2699e3)).unwrap());
    let engine = Transport::new(
        stack,
        vec![common::synthetic_scattering(2e-8, 3e-8, 0.1)],
        TransportConfig::new(50.0),
    )
    .unwrap()
    .with_bremsstrahlung(KramersBrems::new(2000.0).unwrap(), &table)
    .unwrap();
    let photons = PhotonTransport::new(engine.geometry(), &table).unwrap();
    let mu = |k| photons.attenuation_coefficient(0, k);
    let a = acceptance();
    let run = |threads| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| {
                let tally = engine
                    .run(11, 2000, 16, &Primary::normal(20000.0), || {
                        aperture::Aperture::new(&a, table.atom(13).unwrap(), &mu, 11)
                    })
                    .unwrap()
                    .tally;
                serde_json::to_string(&tally.sums).unwrap()
            })
    };
    let one = run(1);
    let sums: serde_json::Value = serde_json::from_str(&one).unwrap();
    assert!(sums["direct_ev_per_sr"].as_f64().unwrap() > 0.0);
    assert!(sums["scattered_ev_per_sr"].as_f64().unwrap() > 0.0);
    assert_eq!(sums["histories"], 2000);
    for threads in [2, 8] {
        assert_eq!(one, run(threads));
    }
}
