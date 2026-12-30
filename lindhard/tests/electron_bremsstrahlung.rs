//! The bremsstrahlung channel of the electron transport (issue #566): off by
//! default and absent from the report, energy balance and photon bookkeeping
//! with it on, bit-identical reports across thread counts, the hook contract,
//! the refused configurations, and the Kramers energy integral against the
//! radiative stopping power of NIST ESTAR.
//!
//! The electron cross-section tables are synthetic (constant mean free paths,
//! isotropic angles, losses uniform on a fraction of the energy), not material
//! data; the target is aluminium at a thousand times its density, so that a
//! short run generates enough photons to test. The photon data are the
//! committed table.

use std::sync::{Arc, Mutex};

use lindhard::electron::boundary::{BandModel, BandStructure};
use lindhard::electron::transport::{
    BoundaryModel, BremsPhoton, ElectronState, ElectronTally, Fate, Primary, Transport,
    TransportConfig, TransportError,
};
use lindhard::geometry::{Boundary, Stack, VoxelGrid};
use lindhard::material::Material;
use lindhard::photon::data::Curve;
use lindhard::photon::{KramersBrems, PhotonOutcome, PhotonSource, PhotonTable, PhotonTransport};
use lindhard::tally::{
    Binning, ElectronReport, ElectronTallyConfig, FullElectronTally, PhotonSpectrumConfig,
};
use serde::Deserialize;

mod common;
use common::{empty_layer, synthetic_scattering};

const E0: f64 = 2.0e4;
const CUTOFF: f64 = 1000.0;
/// Thickness of the target, m.
const THICK: f64 = 1.0e-6;
/// Histories of the runs that need photons.
const HISTORIES: u64 = 2000;

fn aluminium(density_kg_m3: f64) -> Material {
    Material::from_atom_fractions(&[(13, 1.0)], Some(density_kg_m3)).unwrap()
}

/// A slab of aluminium at a thousand times its density with synthetic tables:
/// isotropic elastic scattering at 20 nm, inelastic losses uniform on
/// `[0, 0.1 E]` at 30 nm.
fn slab(density_kg_m3: f64) -> Stack {
    Stack::new(vec![(aluminium(density_kg_m3), THICK)], None).unwrap()
}

fn transport(stack: Stack) -> Transport<Stack> {
    Transport::new(
        stack,
        vec![synthetic_scattering(2.0e-8, 3.0e-8, 0.1)],
        TransportConfig::new(50.0),
    )
    .unwrap()
}

fn with_brems(t: Transport<Stack>, cutoff: f64, table: &PhotonTable) -> Transport<Stack> {
    t.with_bremsstrahlung(KramersBrems::new(cutoff).unwrap(), table)
        .unwrap()
}

fn config() -> ElectronTallyConfig {
    let mut c = ElectronTallyConfig::new(
        Binning::new(0.0, E0, 40).unwrap(),
        Binning::new(0.0, std::f64::consts::FRAC_PI_2, 9).unwrap(),
    );
    c.photon = Some(PhotonSpectrumConfig {
        energy: Binning::new(0.0, E0, 50).unwrap(),
        polar: Binning::new(0.0, std::f64::consts::FRAC_PI_2, 9).unwrap(),
        azimuth: None,
    });
    c
}

fn run(t: &Transport<Stack>, energy: f64, threads: usize) -> ElectronReport {
    let proto = FullElectronTally::new(t, config()).unwrap();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap();
    pool.install(|| {
        t.run(11, HISTORIES, 16, &Primary::normal(energy), || {
            proto.clone()
        })
        .unwrap()
        .tally
        .report()
    })
}

/// Every photon the `bremsstrahlung` hook reported, with the flight it was
/// emitted on.
#[derive(Debug, Default)]
struct Recorder {
    segment: Option<([f64; 3], [f64; 3])>,
    photons: Vec<Seen>,
    histories: u64,
}

#[derive(Debug, Clone, PartialEq)]
struct Seen {
    photon: BremsPhoton,
    after: ElectronState,
    from: [f64; 3],
    end: [f64; 3],
}

/// Incident energy, eV, and completed histories behind a shared handle.
#[derive(Clone, Default)]
struct SharedCounts(Arc<Mutex<(f64, u64)>>);

impl ElectronTally for SharedCounts {
    fn begin_history(&mut self, _index: u64, start: &ElectronState) {
        self.0.lock().unwrap().0 += start.energy_ev;
    }
    fn end_history(&mut self, _index: u64, _fate: Fate) {
        self.0.lock().unwrap().1 += 1;
    }
    fn merge(&mut self, other: Self) {
        let (ev, n) = *other.0.lock().unwrap();
        let mut own = self.0.lock().unwrap();
        own.0 += ev;
        own.1 += n;
    }
}

impl ElectronTally for Recorder {
    fn step(&mut self, from: [f64; 3], end: &ElectronState, _length_m: f64) {
        self.segment = Some((from, end.pos));
    }

    fn bremsstrahlung(&mut self, after: &ElectronState, photon: &BremsPhoton) {
        let (from, end) = self
            .segment
            .expect("a photon is reported after the step of its flight");
        self.photons.push(Seen {
            photon: photon.clone(),
            after: *after,
            from,
            end,
        });
    }

    fn end_history(&mut self, _index: u64, _fate: lindhard::electron::transport::Fate) {
        self.histories += 1;
    }

    fn merge(&mut self, other: Self) {
        self.photons.extend(other.photons);
        self.histories += other.histories;
    }
}

fn record(t: &Transport<Stack>) -> Recorder {
    t.run(11, HISTORIES, 16, &Primary::normal(E0), Recorder::default)
        .unwrap()
        .tally
}

#[test]
fn channel_off_leaves_the_report_untouched() {
    let t = transport(slab(2699.0e3));
    assert!(t.bremsstrahlung().is_none());
    let run = t
        .run(11, HISTORIES, 16, &Primary::normal(E0), || {
            FullElectronTally::new(&t, config()).unwrap()
        })
        .unwrap();
    let report = run.tally.report();
    assert!(report.photons.is_none());
    assert_eq!(report.budget.bremsstrahlung_ev, 0.0);
    let json = serde_json::to_value(&report).unwrap();
    assert!(json.get("photons").is_none());
    assert!(json["budget"].get("bremsstrahlung_ev").is_none());
    let metadata = serde_json::to_value(&run.metadata).unwrap();
    assert!(metadata.get("bremsstrahlung").is_none());
    let recorded = record(&t);
    assert!(recorded.photons.is_empty());
    assert_eq!(recorded.histories, HISTORIES);
}

#[test]
fn energy_closes_with_the_channel_on() {
    let table = PhotonTable::standard();
    let off = transport(slab(2699.0e3));
    let on = with_brems(off.clone(), CUTOFF, &table);
    let meta = on.bremsstrahlung().unwrap();
    assert_eq!(meta.model, "kramers-born");
    assert_eq!(meta.cutoff_ev, CUTOFF);
    assert_eq!(meta.photon_table_min_ev, 1000.0);
    assert_eq!(meta.photon_table_provenance, table.provenance());
    let r_off = run(&off, E0, 2);
    let r_on = run(&on, E0, 2);
    let b = &r_on.budget;
    assert!(b.relative_imbalance < 1e-9, "{}", b.relative_imbalance);
    let p = r_on.photons.as_ref().expect("photons were generated");
    assert!(p.generated > 200, "{} photons", p.generated);
    assert_eq!(
        p.generated_per_primary,
        p.generated as f64 / r_on.histories as f64
    );
    assert!((p.radiated_ev - b.bremsstrahlung_ev).abs() < 1e-9 * p.radiated_ev);
    assert!(
        (p.radiated_ev - p.escaped_ev - p.deposited_ev - p.missed_ev).abs() < 1e-9 * p.radiated_ev
    );
    assert_eq!(p.missed_ev, 0.0);
    assert_eq!(p.deposited_per_layer_ev.len(), 1);
    assert!((p.deposited_per_layer_ev[0] - p.deposited_ev).abs() < 1e-9 * p.deposited_ev);
    let channels: f64 = p.deposited_by_channel_ev.iter().sum();
    assert!((channels - p.deposited_ev).abs() < 1e-9 * p.deposited_ev);
    let faces = p
        .front
        .iter()
        .chain(&p.back)
        .chain(&p.side)
        .map(|f| f.energy_ev)
        .sum::<f64>();
    assert!((faces - p.escaped_ev).abs() < 1e-9 * p.escaped_ev);
    assert!(p.front.is_some() && p.back.is_some() && p.side.is_none());
    for f in [p.front.as_ref().unwrap(), p.back.as_ref().unwrap()] {
        let h = f.energy_histogram.as_ref().unwrap();
        assert_eq!(h.total(), f.count);
        assert_eq!(h.underflow, 0);
        assert_eq!(
            f.joint_spectrum.iter().map(|bin| bin.count).sum::<u64>(),
            f.count
        );
        let sum: f64 = f.joint_spectrum.iter().map(|bin| bin.sum_ev).sum();
        assert!((sum - f.energy_ev).abs() < 1e-9 * f.energy_ev);
        let polar = f.polar_energy_histogram.as_ref().unwrap();
        assert!((polar.total() - f.energy_ev).abs() < 1e-9 * f.energy_ev);
    }
    // The same electrons: the incident energy and the electron side of the
    // balance are unchanged in total.
    assert!((r_on.budget.incident_ev - r_off.budget.incident_ev).abs() < 1e-9);
    assert!(b.bremsstrahlung_ev > 0.0 && b.bremsstrahlung_ev < 0.5 * b.incident_ev);
    let seen = record(&on);
    assert_eq!(seen.photons.len() as u64, p.generated);
    for s in &seen.photons {
        assert!(s.photon.energy_ev >= CUTOFF && s.photon.energy_ev < E0);
        assert_eq!(s.after.pos, s.end);
        let d = [
            s.end[0] - s.from[0],
            s.end[1] - s.from[1],
            s.end[2] - s.from[2],
        ];
        let r = [
            s.photon.position[0] - s.from[0],
            s.photon.position[1] - s.from[1],
            s.photon.position[2] - s.from[2],
        ];
        let f =
            (r[0] * d[0] + r[1] * d[1] + r[2] * d[2]) / (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        assert!((0.0..=1.0).contains(&f), "fraction {f}");
        for k in 0..3 {
            assert!((r[k] - f * d[k]).abs() <= 1e-9 * THICK);
        }
        assert!(s.after.energy_ev >= 0.0);
        let n = s.photon.direction[0].powi(2)
            + s.photon.direction[1].powi(2)
            + s.photon.direction[2].powi(2);
        assert!((n - 1.0).abs() < 1e-12);
        match &s.photon.outcome {
            PhotonOutcome::Escaped {
                energy_ev,
                face,
                direction,
                cos_exit,
                deposits,
                uncollided,
            } => {
                if *uncollided {
                    assert!(deposits.is_empty());
                    assert_eq!(*energy_ev, s.photon.energy_ev);
                }
                // The escape closes the photon's balance with the recoil
                // deposits made before it left.
                let dep: f64 = deposits.iter().map(|d| d.energy_ev).sum();
                assert!((energy_ev + dep - s.photon.energy_ev).abs() < 1e-9 * s.photon.energy_ev);
                assert!(*cos_exit > 0.0 && *cos_exit <= 1.0);
                assert!((cos_exit - direction[0].abs()).abs() < 1e-12);
                assert!(matches!(
                    face,
                    lindhard::geometry::Face::Front | lindhard::geometry::Face::Back
                ));
                assert!(direction[0].abs() > 0.0);
            }
            PhotonOutcome::Absorbed { deposits } => {
                assert!(!deposits.is_empty());
                let sum: f64 = deposits.iter().map(|d| d.energy_ev).sum();
                assert!((sum - s.photon.energy_ev).abs() < 1e-9 * s.photon.energy_ev);
                assert!(deposits.iter().all(|d| d.region == 0));
            }
            PhotonOutcome::Missed => panic!("a photon emitted inside the target cannot miss it"),
        }
    }
}

#[test]
fn report_is_bit_identical_across_thread_counts() {
    let on = with_brems(transport(slab(2699.0e3)), CUTOFF, &PhotonTable::standard());
    let one = run(&on, E0, 1);
    assert!(one.photons.as_ref().unwrap().generated > 200);
    // The energy per polar-angle bin is an `f64` sum: compare its bits too.
    let bits = |r: &ElectronReport| -> Vec<Vec<u64>> {
        let p = r.photons.as_ref().unwrap();
        [&p.front, &p.back]
            .into_iter()
            .flatten()
            .map(|f| {
                f.polar_energy_histogram
                    .as_ref()
                    .unwrap()
                    .sums
                    .iter()
                    .map(|v| v.to_bits())
                    .collect()
            })
            .collect()
    };
    let one_bits = bits(&one);
    assert_eq!(one_bits.len(), 2);
    for threads in [2, 8] {
        let r = run(&on, E0, threads);
        assert_eq!(r, one, "{threads} threads");
        assert_eq!(bits(&r), one_bits, "{threads} threads");
    }
}

#[test]
fn electrons_below_the_cutoff_change_nothing() {
    let table = PhotonTable::standard();
    let off = transport(slab(2699.0));
    let on = with_brems(transport(slab(2699.0)), CUTOFF, &table);
    let e = 900.0;
    let a = run(&off, e, 2);
    let b = run(&on, e, 2);
    assert!(a.photons.is_none() && b.photons.is_none());
    assert_eq!(a, b);
    assert!(record(&on).photons.is_empty());
    // Just above the cutoff the dense target does generate photons.
    let dense = with_brems(transport(slab(2699.0e3)), CUTOFF, &table);
    let run = dense
        .run(11, 20_000, 16, &Primary::normal(1200.0), || {
            FullElectronTally::new(&dense, config()).unwrap()
        })
        .unwrap();
    let report = run.tally.report();
    let p = report.photons.as_ref().expect("photons above the cutoff");
    assert!(p.generated > 0);
    assert!(p.front.is_some());
}

#[test]
fn refused_configurations() {
    let table = PhotonTable::standard();
    let err = |r: Result<Transport<Stack>, TransportError>| match r {
        Err(TransportError::Invalid { what, why }) => (what, why),
        other => panic!("expected an invalid-configuration error, got {other:?}"),
    };
    let (what, why) =
        err(transport(slab(2699.0)).with_bremsstrahlung(KramersBrems::new(999.0).unwrap(), &table));
    assert_eq!(what, "bremsstrahlung cutoff");
    assert!(why.contains("999 eV"), "{why}");
    assert!(transport(slab(2699.0))
        .with_bremsstrahlung(KramersBrems::new(1000.0).unwrap(), &table)
        .is_ok());

    // A photon table without aluminium.
    let cu = table.atom(29).unwrap().clone();
    let partial = PhotonTable::new("aluminium missing", vec![cu]).unwrap();
    let (what, why) =
        err(transport(slab(2699.0))
            .with_bremsstrahlung(KramersBrems::new(1000.0).unwrap(), &partial));
    assert_eq!(what, "bremsstrahlung");
    assert!(why.contains("Z = 13"), "{why}");

    // Above the photon table's highest energy the photons could not be followed.
    let on = with_brems(transport(slab(2699.0)), CUTOFF, &table);
    let err = on.run(1, 4, 16, &Primary::normal(1.1e6), || {
        FullElectronTally::new(&on, config()).unwrap()
    });
    let why = match err {
        Err(TransportError::Invalid { what, why }) => {
            assert_eq!(what, "primary energy");
            why
        }
        other => panic!("expected an invalid-primary error, got {other:?}"),
    };
    assert!(why.contains("1000000 eV"), "{why}");
}

#[test]
fn photons_leave_through_the_entrance_face() {
    let on = with_brems(transport(slab(2699.0e3)), CUTOFF, &PhotonTable::standard());
    let r = run(&on, E0, 2);
    let front = r.photons.unwrap().front.unwrap();
    assert!(
        front.count > 5,
        "{} photons left through the front face",
        front.count
    );
    assert_eq!(front.per_primary, front.count as f64 / r.histories as f64);
    assert!(
        front
            .energy_histogram
            .as_ref()
            .unwrap()
            .counts
            .iter()
            .sum::<u64>()
            == front.count
    );
}

#[derive(Deserialize)]
struct Fixture {
    provenance: String,
    element: Vec<Element>,
}

#[derive(Deserialize)]
struct Element {
    symbol: String,
    z: u8,
    rows: Vec<Row>,
}

#[derive(Deserialize)]
struct Row {
    energy_ev: f64,
    radiative_stopping_mev_cm2_g: f64,
    radiation_yield: f64,
}

#[test]
fn kramers_energy_integral_against_estar() {
    let fixture: Fixture =
        toml::from_str(include_str!("data/estar_radiative_stopping.toml")).unwrap();
    assert!(fixture.provenance.contains("ESTAR"));
    let model = KramersBrems::new(1000.0).unwrap();
    let mut lines = Vec::new();
    for element in &fixture.element {
        let weight = lindhard::elements::element(element.z)
            .unwrap()
            .atomic_weight;
        let atoms_per_g = lindhard::constants::AVOGADRO / weight;
        // barns·eV -> cm²·eV -> MeV·cm²/g.
        let kramers = model.energy_cross_section(element.z) * 1.0e-24 * atoms_per_g * 1.0e-6;
        for row in &element.rows {
            assert!(row.radiation_yield > 0.0 && row.radiation_yield < 0.02);
            let ratio = kramers / row.radiative_stopping_mev_cm2_g;
            lines.push(format!(
                "{} {} keV: {:.4} (ESTAR yield {})",
                element.symbol,
                row.energy_ev / 1.0e3,
                ratio,
                row.radiation_yield
            ));
            assert!(
                (0.78..=1.55).contains(&ratio),
                "{} at {} eV: Kramers/ESTAR = {ratio:.4}",
                element.symbol,
                row.energy_ev
            );
        }
    }
    println!("{}", lines.join("\n"));
}

#[test]
fn an_escaping_photon_carries_its_earlier_compton_deposits() {
    use lindhard::photon::{PhotonSource, PhotonTransport};
    use lindhard::rng::stream;
    let table = PhotonTable::standard();
    let geometry = Stack::new(vec![(aluminium(2699.0), 2.0e-3)], None).unwrap();
    let transport = PhotonTransport::new(&geometry, &table).unwrap();
    let e0 = 40_000.0;
    let source = PhotonSource {
        energy_ev: e0,
        position: Some([1.0e-3, 0.0, 0.0]),
        direction: [1.0, 0.0, 0.0],
    };
    let mut scattered_escapes = 0;
    for i in 0..400 {
        let mut rng = stream(1, i);
        match transport.trace(&source, &mut rng, None) {
            PhotonOutcome::Escaped {
                energy_ev,
                deposits,
                cos_exit,
                ..
            } => {
                let dep: f64 = deposits.iter().map(|d| d.energy_ev).sum();
                assert!((energy_ev + dep - e0).abs() < 1e-9 * e0);
                assert!((0.0..=1.0).contains(&cos_exit));
                if !deposits.is_empty() {
                    scattered_escapes += 1;
                }
            }
            PhotonOutcome::Absorbed { deposits } => {
                let dep: f64 = deposits.iter().map(|d| d.energy_ev).sum();
                assert!((dep - e0).abs() < 1e-9 * e0);
            }
            PhotonOutcome::Missed => panic!("started inside"),
        }
    }
    assert!(scattered_escapes > 0, "no scattering followed by escape");
}

fn silicon() -> Material {
    Material::from_atom_fractions(&[(14, 1.0)], Some(2329.0)).unwrap()
}

fn radiation_only(stack: Stack, config: TransportConfig) -> Transport<Stack> {
    let tables = stack.layers().iter().map(|_| empty_layer()).collect();
    let t = Transport::new(stack, tables, config).unwrap();
    with_brems(t, CUTOFF, &PhotonTable::standard())
}

#[test]
fn a_radiation_only_flight_emits_at_its_free_path_or_crosses_an_earlier_interface() {
    use lindhard::electron::transport::Fate;
    let first_emission = |stack| {
        let t = radiation_only(stack, TransportConfig::new(8500.0));
        let mut seen = Recorder::default();
        let mut rng = lindhard::rng::stream(23, 0);
        let fate = t
            .history(&mut seen, &mut rng, 0, &Primary::normal(9000.0))
            .unwrap();
        assert_eq!(fate, Fate::Stopped);
        assert_eq!(seen.photons.len(), 1);
        seen.photons.pop().unwrap()
    };
    // Replay the same first flight, moving the interface relative to its
    // sampled endpoint. Even the softest emission stops this electron.
    let free = first_emission(Stack::semi_infinite(silicon()))
        .photon
        .position[0];
    let layered = |depth| Stack::new(vec![(silicon(), depth)], Some(aluminium(2699.0))).unwrap();
    let face = 0.5 * free;
    let crossed = first_emission(layered(face));
    assert_eq!(
        crossed.after.layer, 1,
        "the electron must first enter the substrate"
    );
    assert!(crossed.photon.position[0] > face);

    let coincident = first_emission(layered(free));
    assert_eq!(coincident.after.layer, 0);
    assert_eq!(coincident.photon.position[0], free);
}

#[test]
fn an_emission_at_an_interface_consumes_the_event_budget() {
    use lindhard::electron::transport::Fate;

    let mut config = TransportConfig::new(50.0);
    config.max_events = 1;
    let first_emission = |stack| {
        let t = radiation_only(stack, config);
        let mut seen = Recorder::default();
        let mut rng = lindhard::rng::stream(23, 1);
        let fate = t
            .history(&mut seen, &mut rng, 1, &Primary::normal(9000.0))
            .unwrap();
        assert_eq!(fate, Fate::EventCap);
        assert_eq!(seen.photons.len(), 1);
        let emission = seen.photons.pop().unwrap();
        assert!(emission.after.energy_ev > CUTOFF);
        emission
    };

    let homogeneous = first_emission(Stack::semi_infinite(silicon()));
    let interface = homogeneous.photon.position[0];
    let layered = Stack::new(vec![(silicon(), interface)], Some(silicon())).unwrap();
    let coincident = first_emission(layered);
    assert_eq!(coincident.after.layer, 0);
    assert_eq!(coincident.photon.position, homogeneous.photon.position);
}

#[test]
fn first_radiative_event_stops_each_primary_at_the_sampled_position() {
    use lindhard::electron::transport::Fate;
    for max_events in [1, 100] {
        let mut config = TransportConfig::new(8500.0);
        config.max_events = max_events;
        let t = radiation_only(Stack::semi_infinite(silicon()), config);
        for index in 0..1024 {
            let mut seen = Recorder::default();
            let mut rng = lindhard::rng::stream(23, index);
            let fate = t
                .history(&mut seen, &mut rng, index, &Primary::normal(9000.0))
                .unwrap();
            assert_eq!(fate, Fate::Stopped, "history {index}");
            assert_eq!(seen.photons.len(), 1, "history {index}");
            let only = &seen.photons[0];
            assert_eq!(only.photon.position, only.end);
            assert!(only.after.energy_ev < 8500.0);
        }
    }
}

#[test]
fn a_collision_flight_stops_sampling_photons_at_the_threshold() {
    use lindhard::electron::transport::Fate;
    // Very long collision paths make a multiple-photon Poisson draw likely.
    // Even the softest photon leaves this electron below the threshold.
    let t = Transport::new(
        Stack::semi_infinite(aluminium(2700.0)),
        vec![synthetic_scattering(1.0, 1.0, 0.1)],
        TransportConfig::new(8500.0),
    )
    .unwrap();
    let t = with_brems(t, CUTOFF, &PhotonTable::standard());
    let mut emitted = 0;
    for index in 0..128 {
        let mut seen = Recorder::default();
        let mut rng = lindhard::rng::stream(23, index);
        let fate = t
            .history(&mut seen, &mut rng, index, &Primary::normal(9000.0))
            .unwrap();
        if let Some(first) = seen.photons.first() {
            assert_eq!(seen.photons.len(), 1, "history {index}");
            assert!(first.after.energy_ev < 8500.0);
            assert_eq!(fate, Fate::Stopped);
            emitted += 1;
        }
    }
    assert!(emitted > 0);
}

#[test]
fn radiation_alone_still_ends_the_flight_and_the_summary_books_it() {
    use lindhard::electron::transport::SummaryTally;
    let t = radiation_only(Stack::semi_infinite(silicon()), TransportConfig::new(50.0));
    let n = 32u64;
    let run = t
        .run(23, n, 16, &Primary::normal(9000.0), SummaryTally::default)
        .unwrap();
    let s = run.tally;
    assert!(s.radiated_ev > 0.0, "no photon was generated");
    assert!(s.path_m > 0.0);
    // Incident energy = radiated + what each electron kept when it ended.
    let balance = s.radiated_ev + s.rest_energy_ev + s.escaped_energy_ev;
    assert!(
        (balance - 9000.0 * n as f64).abs() < 1e-9 * 9000.0 * n as f64,
        "{balance}"
    );
}

#[test]
fn a_by_region_tally_is_refused_with_the_channel_on() {
    let on = with_brems(transport(slab(2699.0)), CUTOFF, &PhotonTable::standard());
    let err = FullElectronTally::by_region(&on, config()).unwrap_err();
    assert!(err.to_string().contains("not by region"), "{err}");
}

/// Forward elastic scattering at a mean free path of `lambda` m: it changes
/// neither the direction nor the energy of an electron.
fn forward_elastic(lambda: f64) -> lindhard::electron::transport::LayerTables {
    let mut t = empty_layer();
    t.elastic = common::synthetic_table(
        lindhard::electron::data::SamplingAxis::ElasticPolarAngle,
        1.0 / lambda,
        |_, _| 0.0,
    );
    t
}

/// Added events that change nothing must not move where photons are emitted or
/// where the electron stops (PR #1016 review).
#[test]
fn events_that_change_nothing_leave_the_emission_depth_alone() {
    let n = 4096u64;
    let depths = |tables| {
        let t = Transport::new(
            Stack::semi_infinite(silicon()),
            vec![tables],
            TransportConfig::new(8500.0),
        )
        .unwrap();
        let t = with_brems(t, CUTOFF, &PhotonTable::standard());
        let seen = t
            .run(23, n, 64, &Primary::normal(9000.0), Recorder::default)
            .unwrap()
            .tally;
        // Every first emission stops its primary, where it is emitted.
        assert_eq!(seen.photons.len() as u64, n);
        for s in &seen.photons {
            assert_eq!(s.photon.position, s.end);
        }
        seen.photons
            .iter()
            .map(|s| s.photon.position[0])
            .sum::<f64>()
            / n as f64
    };
    let alone = depths(empty_layer());
    let padded = depths(forward_elastic(0.5));
    // Exponential depths: the standard error of each mean is 1.6 % of it.
    assert!(common::rel(padded, alone) < 0.1, "{padded} against {alone}");
}

/// A photon emitted on an exterior face starts in the emitting layer: it
/// leaves through that face if it points outward and stays in the target's
/// transport if it points inward.
#[test]
fn a_photon_emitted_on_the_back_face_is_not_missed() {
    use lindhard::geometry::Face;
    let first = |stack, index| {
        let t = radiation_only(stack, TransportConfig::new(8500.0));
        let mut seen = Recorder::default();
        let mut rng = lindhard::rng::stream(23, index);
        t.history(&mut seen, &mut rng, index, &Primary::normal(9000.0))
            .unwrap();
        seen.photons.pop().expect("one photon")
    };
    let (mut outward, mut inward) = (0, 0);
    for index in 0..32 {
        let free = first(Stack::semi_infinite(silicon()), index)
            .photon
            .position[0];
        let slab = Stack::new(vec![(silicon(), free)], None).unwrap();
        let seen = first(slab, index);
        assert_eq!(seen.photon.position[0], free);
        if seen.photon.direction[0] > 0.0 {
            match seen.photon.outcome {
                PhotonOutcome::Escaped {
                    face, energy_ev, ..
                } => {
                    assert_eq!(face, Face::Back);
                    assert_eq!(energy_ev, seen.photon.energy_ev);
                }
                ref other => panic!("outward photon {index}: {other:?}"),
            }
            outward += 1;
        } else {
            assert_ne!(seen.photon.outcome, PhotonOutcome::Missed, "{index}");
            inward += 1;
        }
    }
    assert!(outward > 0 && inward > 0);
}

/// Every collision is chosen from rates the coverage hook saw at the energy
/// the electron has, including after an emission lowered it.
#[test]
fn the_coverage_hook_sees_the_energy_each_collision_is_chosen_at() {
    use lindhard::electron::transport::{GridCoverage, TableChannel};
    #[derive(Default)]
    struct Lookups {
        energy_ev: f64,
        collisions_after_emission: u64,
        emitted: bool,
    }
    impl ElectronTally for Lookups {
        fn table_lookup(&mut self, st: &ElectronState, _: TableChannel, _: GridCoverage) {
            self.energy_ev = st.energy_ev;
        }
        fn bremsstrahlung(&mut self, _: &ElectronState, _: &BremsPhoton) {
            self.emitted = true;
        }
        fn elastic(&mut self, after: &ElectronState, _: f64) {
            assert_eq!(after.energy_ev, self.energy_ev);
            self.collisions_after_emission += u64::from(self.emitted);
        }
        fn end_history(&mut self, _: u64, _: lindhard::electron::transport::Fate) {
            self.emitted = false;
        }
        fn merge(&mut self, other: Self) {
            self.collisions_after_emission += other.collisions_after_emission;
        }
    }
    let on = with_brems(transport(slab(2699.0e3)), CUTOFF, &PhotonTable::standard());
    let seen = on
        .run(11, HISTORIES, 16, &Primary::normal(E0), Lookups::default)
        .unwrap()
        .tally;
    assert!(seen.collisions_after_emission > 0);
}

#[test]
fn a_restricted_photon_table_sets_the_interval_photons_are_followed_in() {
    let mut si = PhotonTable::standard().atom(14).unwrap().clone();
    let x = vec![1.0e4, 1.5e4, 2.0e4, 2.5e4];
    for curve in [&mut si.photoelectric, &mut si.incoherent, &mut si.coherent] {
        let y = x.iter().map(|&e| curve.eval(e)).collect();
        *curve = Curve::new(x.clone(), y).unwrap();
    }
    let table = PhotonTable::new("silicon, 10 to 25 keV", vec![si]).unwrap();
    let bare = || {
        Transport::new(
            Stack::semi_infinite(silicon()),
            vec![empty_layer()],
            TransportConfig::new(50.0),
        )
        .unwrap()
    };
    let refused = bare().with_bremsstrahlung(KramersBrems::new(1000.0).unwrap(), &table);
    match refused {
        Err(TransportError::Invalid { what, why }) => {
            assert_eq!(what, "bremsstrahlung cutoff");
            assert!(why.contains("10000 eV"), "{why}");
        }
        other => panic!("expected a refused cutoff, got {other:?}"),
    }
    let t = with_brems(bare(), 1.0e4, &table);
    assert_eq!(t.bremsstrahlung().unwrap().photon_table_min_ev, 1.0e4);
    let mut seen = Recorder::default();
    let mut rng = lindhard::rng::stream(1, 0);
    assert!(t
        .history(&mut seen, &mut rng, 0, &Primary::normal(3.0e4))
        .is_err());
}

#[test]
fn a_photon_above_the_table_after_an_energy_gain_is_refused_before_booking() {
    let metal = |fermi_ev, work_function_ev| {
        BandStructure::new(
            BandModel::Metal {
                fermi_ev,
                work_function_ev,
            },
            "synthetic",
        )
        .unwrap()
    };
    let mut config = TransportConfig::new(50.0);
    config.boundary = BoundaryModel::StepBarrier {
        quantum_transmission: false,
        refraction: false,
    };
    // Inner potentials of 9 and 17 eV: the primary is 999 999 eV in the film
    // and 1 000 007 eV in the substrate.
    let t = Transport::with_band_structures(
        Stack::new(vec![(silicon(), 1.0e-9)], Some(silicon())).unwrap(),
        vec![empty_layer(), empty_layer()],
        vec![metal(5.0, 4.0), metal(10.0, 7.0)],
        config,
    )
    .unwrap();
    let t = with_brems(t, 1.0e6, &PhotonTable::standard());
    let mut seen = Recorder::default();
    let mut rng = lindhard::rng::stream(1, 0);
    match t.history(&mut seen, &mut rng, 0, &Primary::normal(999_990.0)) {
        Err(TransportError::Invalid { what, .. }) => {
            assert_eq!(what, "bremsstrahlung photon energy");
        }
        other => panic!("expected a refused photon, got {other:?}"),
    }
    assert!(seen.photons.is_empty());
}

#[test]
fn a_rolled_back_history_leaves_the_earlier_results_alone() {
    let si = PhotonTable::standard().atom(14).unwrap().clone();
    let mut short = si.clone();
    let x = vec![1.0e3, 5.0e3, 1.0e4, 2.5e4];
    for curve in [
        &mut short.photoelectric,
        &mut short.incoherent,
        &mut short.coherent,
    ] {
        let y = x.iter().map(|&e| curve.eval(e)).collect();
        *curve = Curve::new(x.clone(), y).unwrap();
    }
    let table = PhotonTable::new("silicon, up to 25 keV", vec![short]).unwrap();
    let metal = |fermi_ev, work_function_ev| {
        BandStructure::new(
            BandModel::Metal {
                fermi_ev,
                work_function_ev,
            },
            "synthetic",
        )
        .unwrap()
    };
    let mut transport_config = TransportConfig::new(50.0);
    transport_config.boundary = BoundaryModel::StepBarrier {
        quantum_transmission: false,
        refraction: false,
    };
    let t = Transport::with_band_structures(
        Stack::new(vec![(silicon(), 1.0e-9)], Some(silicon())).unwrap(),
        vec![empty_layer(), empty_layer()],
        vec![metal(5.0, 4.0), metal(10.0, 7.0)],
        transport_config,
    )
    .unwrap();
    // A cutoff just under the table maximum: nearly every photon of the
    // electron below is above the table, and slower electrons emit none.
    let t = with_brems(t, 24_999.0, &table);
    let empty = FullElectronTally::new(&t, config()).unwrap();
    let go = |tally: &mut FullElectronTally, index: u64, energy: f64| {
        let mut rng = lindhard::rng::stream(1, index);
        t.history_or_rollback(
            tally,
            || empty.clone(),
            &mut rng,
            index,
            &Primary::normal(energy),
            &Default::default(),
        )
    };
    // 24 990 eV passes the entry check in the film and gains 8 eV at the
    // substrate, where a photon it emits can exceed the table.
    let rejected = (2..100)
        .find(|&i| go(&mut empty.clone(), i, 24_990.0).is_err())
        .expect("a history that emits above the table");

    let mut all = empty.clone();
    go(&mut all, 0, 5.0e3).unwrap();
    assert!(go(&mut all, rejected, 24_990.0).is_err());
    go(&mut all, 1, 5.0e3).unwrap();

    let mut two = empty.clone();
    go(&mut two, 0, 5.0e3).unwrap();
    go(&mut two, 1, 5.0e3).unwrap();
    assert_eq!(all, two);
    assert_eq!(all.report().histories, 2);

    // A tally holding shared counters keeps nothing of the failed history:
    // it goes to an independent tally that is never merged.
    let mut shared = SharedCounts::default();
    for (index, energy) in [(0, 5.0e3), (rejected, 24_990.0), (1, 5.0e3)] {
        let mut rng = lindhard::rng::stream(1, index);
        let result = t.history_or_rollback(
            &mut shared,
            SharedCounts::default,
            &mut rng,
            index,
            &Primary::normal(energy),
            &Default::default(),
        );
        assert_eq!(result.is_err(), index == rejected);
    }
    assert_eq!(*shared.0.lock().unwrap(), (1.0e4, 2));
}

#[test]
fn a_material_no_voxel_uses_changes_no_photon() {
    let mut al = PhotonTable::standard().atom(13).unwrap().clone();
    let x = vec![1.0e4, 2.5e4];
    for curve in [&mut al.photoelectric, &mut al.incoherent, &mut al.coherent] {
        let y = x.iter().map(|&e| curve.eval(e)).collect();
        *curve = Curve::new(x.clone(), y).unwrap();
    }
    let si = PhotonTable::standard().atom(14).unwrap().clone();
    let table = PhotonTable::new("Si, and Al from 10 to 25 keV", vec![al, si]).unwrap();
    let aluminium = Material::from_atom_fractions(&[(13, 1.0)], Some(2699.0)).unwrap();
    let run = |palette: Vec<Material>, energy_ev: f64| {
        let grid =
            VoxelGrid::new(palette, [1; 3], [1.0e-3; 3], vec![0], [Boundary::Vacuum; 3]).unwrap();
        PhotonTransport::new(&grid, &table)
            .unwrap()
            .run(&PhotonSource::beam(energy_ev), 1, 1000, 100)
            .unwrap()
    };
    // Below the unused material's curves, and just inside them, where
    // scattered photons fall below.
    for energy_ev in [8.0e3, 10_001.0] {
        assert_eq!(
            run(vec![silicon(), aluminium.clone()], energy_ev),
            run(vec![silicon()], energy_ev)
        );
    }
}

#[test]
fn an_unused_material_keeps_its_cross_sections() {
    let table = PhotonTable::standard();
    let aluminium = Material::from_atom_fractions(&[(13, 1.0)], Some(2699.0)).unwrap();
    let query = |cell: u32, table: &PhotonTable| {
        let palette = vec![silicon(), aluminium.clone()];
        let faces = [Boundary::Vacuum; 3];
        let grid = VoxelGrid::new(palette, [1; 3], [1.0e-3; 3], vec![cell], faces).unwrap();
        let tr = PhotonTransport::new(&grid, table).unwrap();
        (
            tr.attenuation_coefficient(1, 1.0e4),
            tr.macroscopic_cross_sections(1, 1.0e4),
        )
    };
    let used = query(1, &table);
    assert!(used.0 > 0.0 && used.1.iter().all(|&v| v > 0.0));
    assert_eq!(query(0, &table), used);
    // Without data for the unused material, transport is set up but a query of
    // that material panics instead of returning a partial sum.
    let si_only = PhotonTable::new("Si", vec![table.atom(14).unwrap().clone()]).unwrap();
    let message = std::panic::catch_unwind(|| query(0, &si_only)).unwrap_err();
    assert!(message
        .downcast_ref::<String>()
        .is_some_and(|m| m.contains("no data for element Z = 13")));
}

#[test]
fn an_element_of_zero_fraction_changes_no_photon() {
    let mut al = PhotonTable::standard().atom(13).unwrap().clone();
    let x = vec![1.0e4, 2.5e4];
    for curve in [&mut al.photoelectric, &mut al.incoherent, &mut al.coherent] {
        let y = x.iter().map(|&e| curve.eval(e)).collect();
        *curve = Curve::new(x.clone(), y).unwrap();
    }
    let si = PhotonTable::standard().atom(14).unwrap().clone();
    let table = PhotonTable::new("Si, and Al from 10 to 25 keV", vec![al, si]).unwrap();
    let diluted = Material::from_atom_fractions(&[(14, 1.0), (13, 0.0)], Some(2329.0)).unwrap();
    let run = |material: Material| {
        let stack = Stack::new(vec![(material, 1.0e-3)], None).unwrap();
        PhotonTransport::new(&stack, &table)
            .unwrap()
            .run(&PhotonSource::beam(8.0e3), 1, 1000, 100)
            .unwrap()
    };
    assert_eq!(run(diluted), run(silicon()));
}

/// The Elwert option: its name in the metadata, a closed energy balance with
/// null collisions in the run, more radiated energy than the Born spectrum,
/// and reports that do not depend on the thread count.
#[test]
fn elwert_runs_close_the_energy_balance_at_any_thread_count() {
    let table = PhotonTable::standard();
    let born = with_brems(transport(slab(2699.0e3)), CUTOFF, &table);
    let elwert = transport(slab(2699.0e3))
        .with_bremsstrahlung(KramersBrems::new(CUTOFF).unwrap().with_elwert(), &table)
        .unwrap();
    assert_eq!(elwert.bremsstrahlung().unwrap().model, "elwert-born");
    let one = run(&elwert, E0, 1);
    assert_eq!(run(&elwert, E0, 8), one);
    assert!(one.budget.relative_imbalance < 1e-9);
    let born = run(&born, E0, 2);
    assert!(one.budget.bremsstrahlung_ev > born.budget.bremsstrahlung_ev);
}

/// The Elwert integral against ESTAR (code output: a consistency check).
#[test]
fn elwert_energy_integral_against_estar() {
    let fixture: Fixture =
        toml::from_str(include_str!("data/estar_radiative_stopping.toml")).unwrap();
    let model = KramersBrems::new(1000.0).unwrap().with_elwert();
    for element in &fixture.element {
        let weight = lindhard::elements::element(element.z)
            .unwrap()
            .atomic_weight;
        let atoms_per_g = lindhard::constants::AVOGADRO / weight;
        for row in &element.rows {
            let ours = model.energy_cross_section_at(element.z, row.energy_ev)
                * 1.0e-24
                * atoms_per_g
                * 1.0e-6;
            let ratio = ours / row.radiative_stopping_mev_cm2_g;
            println!(
                "{} {} keV: {ratio:.3}",
                element.symbol,
                row.energy_ev / 1.0e3
            );
            assert!(ratio > 0.9 && ratio < 2.5, "{ratio}");
        }
    }
}

/// An azimuth grid only splits the joint spectrum: summed over azimuth it is
/// the spectrum without the grid, everything else is unchanged, and the split
/// report does not depend on the thread count.
#[test]
fn an_azimuth_grid_splits_the_joint_spectrum_and_changes_nothing_else() {
    let t = with_brems(transport(slab(2699.0e3)), CUTOFF, &PhotonTable::standard());
    let pi = std::f64::consts::PI;
    let split_run = |threads: usize| {
        let mut c = config();
        c.photon.as_mut().unwrap().azimuth = Some(Binning::new(-pi, pi, 8).unwrap());
        let proto = FullElectronTally::new(&t, c).unwrap();
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        pool.install(|| {
            t.run(11, HISTORIES, 16, &Primary::normal(E0), || proto.clone())
                .unwrap()
                .tally
                .report()
        })
    };
    let split = split_run(1);
    let json = serde_json::to_string(&split).unwrap();
    for threads in [2, 8] {
        assert_eq!(
            serde_json::to_string(&split_run(threads)).unwrap(),
            json,
            "{threads} threads"
        );
    }

    let plain = run(&t, E0, 2);
    let front = |r: &ElectronReport| r.photons.as_ref().unwrap().front.clone().unwrap();
    let (a, b) = (front(&split), front(&plain));
    assert!(b.joint_spectrum.iter().all(|c| c.azimuth_deg.is_none()));
    let azimuths: std::collections::BTreeSet<i64> = a
        .joint_spectrum
        .iter()
        .map(|c| c.azimuth_deg.expect("split")[0].round() as i64)
        .collect();
    assert!(azimuths.len() > 1, "{azimuths:?}");
    assert!(a.joint_spectrum.len() >= b.joint_spectrum.len());
    for cell in &b.joint_spectrum {
        let parts = a
            .joint_spectrum
            .iter()
            .filter(|c| c.polar_deg == cell.polar_deg && c.energy_ev == cell.energy_ev);
        let (count, sum) = parts.fold((0, 0.0), |(n, s), c| (n + c.count, s + c.sum_ev));
        assert_eq!(count, cell.count);
        assert!((sum - cell.sum_ev).abs() <= 1e-9 * cell.sum_ev);
    }
    let mut merged = split.clone();
    // The echoed configuration is the one intended difference.
    merged.metadata.config.photon.as_mut().unwrap().azimuth = None;
    let (m, q) = (
        merged.photons.as_mut().unwrap(),
        plain.photons.as_ref().unwrap(),
    );
    for (face, other) in [
        (&mut m.front, &q.front),
        (&mut m.back, &q.back),
        (&mut m.side, &q.side),
    ] {
        if let (Some(face), Some(other)) = (face, other) {
            face.joint_spectrum = other.joint_spectrum.clone();
        }
    }
    assert_eq!(merged, plain);
}
