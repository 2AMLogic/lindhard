//! Integration tests for `lindhard::tally`: moments, merging, Pearson fits and
//! the ion tally wired to the BCA engine.

use std::f64::consts::PI;

use lindhard::geometry::Stack;
use lindhard::ion::bca::{Bca, BcaConfig, Beam, SummaryTally};
use lindhard::ion::stopping::lindhard_scharff::LindhardScharff;
use lindhard::ion::stopping::Ion;
use lindhard::rng::{run_particles, stream, uniform, ParticleRng};
use lindhard::tally::{
    Binning, DualPearson, Histogram, IonReport, IonTally, IonTallyConfig, Moments, PearsonError,
    PearsonIv,
};

const NM: f64 = 1e-9;

/// Box-Muller standard normal.
fn normal(rng: &mut ParticleRng) -> f64 {
    let u1 = 1.0 - uniform(rng);
    let u2 = uniform(rng);
    (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
}

#[test]
fn gaussian_moments_are_recovered() {
    let (mu, sigma) = (120.0 * NM, 35.0 * NM);
    let m = run_particles(
        2024,
        1_000_000,
        4096,
        Moments::new,
        |m, rng, _| m.push(mu + sigma * normal(rng)),
        |a, b| a.merge(&b),
    );
    let s = m.summary().unwrap();
    assert_eq!(s.n, 1_000_000);
    assert!((s.mean - mu).abs() < 4.0 * s.mean_std_err, "{s:?}");
    assert!((s.std_dev - sigma).abs() < 4.0 * s.std_dev_std_err, "{s:?}");
    assert!(s.skewness.abs() < 4.0 * s.skewness_std_err, "{s:?}");
    assert!((s.kurtosis - 3.0).abs() < 4.0 * s.kurtosis_std_err, "{s:?}");
    // Standard errors are close to the normal-theory values.
    let n = 1e6f64;
    assert!((s.skewness_std_err / (6.0 / n).sqrt() - 1.0).abs() < 0.05);
    assert!((s.kurtosis_std_err / (24.0 / n).sqrt() - 1.0).abs() < 0.1);
}

/// A skewed sample (exponential plus a constant).
fn skewed_sample(n: u64) -> Vec<f64> {
    (0..n)
        .map(|i| {
            let mut rng = stream(7, i);
            5.0 - (1.0 - uniform(&mut rng)).ln() * 2.0
        })
        .collect()
}

fn chunked(xs: &[f64], sizes: &[usize]) -> Moments {
    let mut total = Moments::new();
    let mut at = 0;
    for &s in sizes {
        let mut c = Moments::new();
        for &x in &xs[at..at + s] {
            c.push(x);
        }
        total.merge(&c);
        at += s;
    }
    assert_eq!(at, xs.len());
    total
}

#[test]
fn merging_is_split_independent_and_deterministic() {
    let xs = skewed_sample(10_000);
    let single = chunked(&xs, &[10_000]);
    let s0 = single.summary().unwrap();
    for sizes in [
        vec![5_000, 5_000],
        vec![1, 9_998, 1],
        vec![3_333, 3_333, 3_334],
        vec![64; 156].into_iter().chain([16]).collect::<Vec<_>>(),
        (0..100).map(|_| 100).collect(),
    ] {
        let m = chunked(&xs, &sizes);
        let s = m.summary().unwrap();
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-11 * b.abs().max(1.0);
        assert_eq!(s.n, s0.n);
        assert!(close(s.mean, s0.mean), "{sizes:?}");
        assert!(close(s.std_dev, s0.std_dev));
        assert!(close(s.skewness, s0.skewness));
        assert!(close(s.kurtosis, s0.kurtosis));
        assert!(close(s.kurtosis_std_err, s0.kurtosis_std_err));
        // The same chunking gives the same bits.
        assert_eq!(chunked(&xs, &sizes), m);
    }
}

#[test]
fn moments_and_histograms_are_bit_identical_across_thread_counts() {
    let binning = Binning::new(0.0, 20.0, 40).unwrap();
    let run = || {
        run_particles(
            11,
            50_000,
            256,
            || (Moments::new(), Histogram::new(binning)),
            |(m, h), rng, _| {
                let x = 5.0 - (1.0 - uniform(rng)).ln() * 2.0;
                m.push(x);
                h.fill(x);
            },
            |a, b| {
                a.0.merge(&b.0);
                a.1.merge(&b.1);
            },
        )
    };
    let r1 = with_threads(1, run);
    for n in [2, 8] {
        let r = with_threads(n, run);
        assert_eq!(r1.0.mean.to_bits(), r.0.mean.to_bits());
        for (a, b) in r1.0.power_sums.iter().zip(&r.0.power_sums) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
        assert_eq!(r1.1, r.1);
    }
}

/// `∫ x^p f(x) dx` for `p = 0..=4` by the substitution `x = λ + a tan θ`
/// and composite Simpson in `θ` over `(-π/2, π/2)`.
fn numerical_raw_moments(p: &PearsonIv) -> [f64; 5] {
    let n = 200_000;
    let h = PI / n as f64;
    let mut out = [0.0; 5];
    for i in 1..n {
        let th = -0.5 * PI + i as f64 * h;
        let x = p.lambda + p.a * th.tan();
        let jac = p.a / (th.cos() * th.cos());
        let w = if i % 2 == 1 { 4.0 } else { 2.0 } * h / 3.0;
        let f = p.pdf(x) * jac * w;
        let mut xp = 1.0;
        for o in out.iter_mut() {
            *o += f * xp;
            xp *= x;
        }
    }
    out // the end points contribute zero
}

#[test]
fn pearson_iv_round_trips_its_moments() {
    for &(mean, sd, g, b) in &[
        (100.0, 30.0, -0.5, 3.8),
        (50.0, 10.0, 0.8, 4.5),
        (0.0, 1.0, 0.0, 4.0),
        (200.0, 40.0, -1.2, 6.0),
        (10.0, 2.0, 0.3, 3.4),
    ] {
        let p = PearsonIv::from_moments(mean, sd, g, b).unwrap();
        let r = numerical_raw_moments(&p);
        assert!((r[0] - 1.0).abs() < 1e-6, "norm {}", r[0]);
        let m = r[1] / r[0];
        let c2 = r[2] / r[0] - m * m;
        let c3 = r[3] / r[0] - 3.0 * m * r[2] / r[0] + 2.0 * m.powi(3);
        let c4 = r[4] / r[0] - 4.0 * m * r[3] / r[0] + 6.0 * m * m * r[2] / r[0] - 3.0 * m.powi(4);
        let (s, gg, bb) = (c2.sqrt(), c3 / c2.powf(1.5), c4 / (c2 * c2));
        let rel = |a: f64, b: f64, scale: f64| (a - b).abs() / scale;
        assert!(rel(m, mean, sd) < 1e-6, "mean {m} vs {mean}");
        assert!(rel(s, sd, sd) < 1e-6, "sd {s} vs {sd}");
        assert!(rel(gg, g, 1.0) < 1e-6, "skew {gg} vs {g}");
        assert!(rel(bb, b, b) < 1e-6, "kurt {bb} vs {b}");
    }
}

#[test]
fn moments_outside_type_iv_are_errors() {
    // Below the type IV / VI boundary for gamma = 1 (about 4.97).
    assert!(matches!(
        PearsonIv::from_moments(0.0, 1.0, 1.0, 4.5),
        Err(PearsonError::OutsideTypeIv {
            min_kurtosis: Some(_),
            ..
        })
    ));
    // Platykurtic (type II region) and the Gaussian point.
    assert!(PearsonIv::from_moments(0.0, 1.0, 0.0, 2.5).is_err());
    assert!(PearsonIv::from_moments(0.0, 1.0, 0.0, 3.0).is_err());
    // Skewness no type IV can reach.
    assert!(matches!(
        PearsonIv::from_moments(0.0, 1.0, 6.0, 100.0),
        Err(PearsonError::OutsideTypeIv {
            min_kurtosis: None,
            ..
        })
    ));
    assert!(matches!(
        PearsonIv::from_moments(0.0, -1.0, 0.0, 4.0),
        Err(PearsonError::InvalidMoments { .. })
    ));
    assert!(PearsonIv::from_moments(f64::NAN, 1.0, 0.0, 4.0).is_err());
}

/// Expected (rounded) counts of `n` samples of `pdf` over `binning`.
fn expected_histogram(binning: Binning, n: f64, pdf: impl Fn(f64) -> f64) -> Histogram {
    let mut h = Histogram::new(binning);
    let mut inside = 0;
    for (i, count) in h.counts.iter_mut().enumerate().take(binning.bins) {
        // Fine midpoint rule per bin.
        let (lo, hi) = (binning.edge(i), binning.edge(i + 1));
        let k = 64;
        let mass: f64 = (0..k)
            .map(|j| pdf(lo + (j as f64 + 0.5) * (hi - lo) / k as f64))
            .sum::<f64>()
            * (hi - lo)
            / k as f64;
        *count = (n * mass).round() as u64;
        inside += *count;
    }
    h.overflow = (n as u64).saturating_sub(inside);
    h
}

#[test]
fn dual_pearson_fit_describes_a_two_component_profile() {
    let head = PearsonIv::from_moments(100.0, 25.0, -0.2, 3.5).unwrap();
    let tail = PearsonIv::from_moments(190.0, 45.0, 0.4, 4.5).unwrap();
    let truth = DualPearson {
        head_fraction: 0.8,
        head,
        tail,
    };
    let binning = Binning::new(0.0, 400.0, 100).unwrap();
    let hist = expected_histogram(binning, 1e6, |x| truth.pdf(x));
    let fit = DualPearson::fit(&hist).unwrap();
    let again = DualPearson::fit(&hist).unwrap();
    assert_eq!(fit, again, "the fit is deterministic");
    // A bimodal mixture's overall moments may lie outside the type IV
    // region; when they do not, the dual fit must beat the single Pearson.
    if let Some(single) = fit.single_chi_square {
        assert!(
            fit.chi_square < 0.1 * single,
            "{} vs single {single}",
            fit.chi_square
        );
    }
    // Expected counts, so the optimum is the truth up to rounding.
    assert!(fit.chi_square < 1.0, "{fit:?}");
    assert!((fit.profile.head_fraction - 0.8).abs() < 0.02, "{fit:?}");
    // The fitted density matches the true one bin by bin.
    let peak = (0..binning.bins)
        .map(|i| truth.pdf(binning.center(i)))
        .fold(0.0, f64::max);
    for i in 0..binning.bins {
        let x = binning.center(i);
        let d = (fit.profile.pdf(x) - truth.pdf(x)).abs();
        assert!(
            d < 0.01 * peak,
            "x = {x}: {} vs {}",
            fit.profile.pdf(x),
            truth.pdf(x)
        );
    }
    // Its moments are those of the profile.
    let (m, s, _, _) = fit.profile.moments();
    let (mt, st, _, _) = truth.moments();
    assert!((m - mt).abs() < 0.01 * st && (s / st - 1.0).abs() < 0.02);
}

#[test]
fn dual_pearson_rejects_thin_histograms() {
    let mut h = Histogram::new(Binning::new(0.0, 1.0, 50).unwrap());
    for _ in 0..30 {
        h.fill(0.5);
    }
    assert!(matches!(
        DualPearson::fit(&h),
        Err(PearsonError::BadHistogram(_))
    ));
}

// ---- The ion tally on the BCA engine ----

mod common;
use common::si;
use common::with_threads;
use common::zbl_si_table as table;

fn config() -> IonTallyConfig {
    IonTallyConfig {
        depth: Binning::new(0.0, 60.0 * NM, 60).unwrap(),
        lateral: Binning::new(-30.0 * NM, 30.0 * NM, 60).unwrap(),
        radial: Binning::new(0.0, 30.0 * NM, 30).unwrap(),
        escape_energy: Binning::new(0.0, 3000.0, 30).unwrap(),
        escape_polar: Binning::new(0.0, 0.5 * PI, 18).unwrap(),
    }
}

fn run_ion(
    stack: &Stack,
    z1: u8,
    e_ev: f64,
    n: u64,
    recoil_cutoff: f64,
    threads: usize,
) -> (IonReport, SummaryTally) {
    let ls = LindhardScharff::new();
    let bca = Bca::new(
        Beam::normal(Ion::new(z1).unwrap(), e_ev, n),
        stack,
        BcaConfig::new(5.0, recoil_cutoff),
        &ls,
        table(),
    )
    .unwrap();
    let proto = IonTally::new(stack, &bca.species_z(), config()).unwrap();
    with_threads(threads, || {
        let t = bca.run(|| proto.clone()).unwrap();
        let s = bca.run(|| SummaryTally::new(NM, 60)).unwrap();
        (t.report(false), s)
    })
}

#[test]
fn ion_tally_is_bit_identical_across_thread_counts() {
    let stack = Stack::new(vec![(si(), 8.0 * NM)], Some(si())).unwrap();
    let (r1, _) = run_ion(&stack, 5, 3e3, 300, 2.0, 1);
    for n in [2, 8] {
        let (r, _) = run_ion(&stack, 5, 3e3, 300, 2.0, n);
        assert_eq!(r1, r, "report differs on {n} threads");
        let a = serde_json::to_string(&r1).unwrap();
        assert_eq!(a, serde_json::to_string(&r).unwrap());
    }
}

#[test]
fn ion_tally_agrees_with_the_engine_bookkeeping() {
    // B into a 20 nm Si film: backscattering, transmission and sputtering
    // all occur, and the beam (Z = 5) can never replace a Si atom.
    let stack = Stack::new(vec![(si(), 20.0 * NM)], None).unwrap();
    let (r, s) = run_ion(&stack, 5, 5e3, 400, 2.0, 4);
    assert_eq!(r.histories, 400);
    assert_eq!(r.range.stopped, s.primaries_stopped);
    let beam = &r.escapes.species[0];
    assert!(beam.beam && beam.z == 5);
    assert_eq!(beam.front.count, s.backscattered);
    assert_eq!(beam.back.count, s.transmitted);
    assert_eq!(r.range.stopped + beam.front.count + beam.back.count, 400);
    let si_esc = &r.escapes.species[1];
    assert_eq!(si_esc.front.count, s.sputtered);
    assert_eq!(si_esc.back.count, s.recoils_transmitted);
    assert!(s.sputtered > 0 && s.transmitted > 0);
    assert!((r.escapes.sputter_yield - s.sputtered as f64 / 400.0).abs() < 1e-15);
    assert!((r.escapes.backscatter_coefficient - s.backscattered as f64 / 400.0).abs() < 1e-15);

    // Cascade bookkeeping: every displaced atom stopped (interstitial or
    // replacement) or left the target.
    let c = r.damage.cascade;
    assert_eq!(c.displacements, s.recoils);
    assert_eq!(c.vacancies, c.displacements - c.replacements);
    assert_eq!(
        c.displacements,
        c.interstitials + c.replacements + s.sputtered + s.recoils_transmitted
    );
    assert_eq!(r.damage.vacancy_histogram.total(), c.vacancies);
    assert_eq!(r.damage.interstitial_histogram.total(), c.interstitials);

    // NRT: one PKA per primary-target displacement, damage energy below T.
    let nrt = r.damage.nrt;
    assert!(nrt.pka_count > 0 && nrt.pka_count <= c.displacements);
    assert!(nrt.damage_energy_ev < nrt.pka_energy_ev);
    assert!(
        nrt.nrt_displacements > 0.0 && nrt.kinchin_pease_displacements >= nrt.nrt_displacements
    );

    // Range moments and the depth histogram.
    let d = r.range.depth.unwrap();
    assert!((d.mean - s.mean_depth()).abs() < 1e-12 * d.mean);
    assert_eq!(r.range.depth_histogram.total(), r.range.stopped);
    assert_eq!(r.range.layers.len(), 1);
    assert_eq!(r.range.layers[0].stopped, r.range.stopped);
    // Normal incidence: lateral distributions centred on the axis.
    let y = r.range.lateral_y.unwrap();
    assert!(y.mean.abs() < 4.0 * y.mean_std_err);
    // Polar angles of escapes lie in [0, pi/2].
    assert_eq!(si_esc.front.polar_histogram.overflow, 0);
}

/// Each energy profile, with its underflow and overflow, sums to the matching
/// budget total: per ion (the run is a single history) and over the run.
fn assert_energy_profiles_close(r: &IonReport) {
    let b = &r.budget;
    let tol = |x: f64| 1e-9 * b.incident.max(x.abs());
    let e = &r.energy;
    let electronic = b.electronic_nonlocal + b.electronic_local;
    assert!((e.electronic.total() - electronic).abs() < tol(electronic));
    assert!((e.lattice.total() - (b.lattice + b.rest)).abs() < tol(b.lattice + b.rest));
    let pka = r.damage.nrt.pka_energy_ev;
    assert!((e.recoil.total() - pka).abs() < tol(pka));
    assert!(b.residual().abs() < 1e-9 * b.incident);
    assert_eq!(e.electronic.binning, r.range.depth_histogram.binning);
    // Nothing is deposited above the surface, and the profiles are not
    // empty in range.
    assert_eq!(e.electronic.underflow, 0.0);
    assert_eq!(e.lattice.underflow, 0.0);
    assert!(e.electronic.sums.iter().sum::<f64>() > 0.0);
}

#[test]
fn energy_profiles_close_against_the_budget() {
    // Film with backscattering and transmission: escaped energy is in no
    // profile, so the profiles total less than the incident energy.
    let film = Stack::new(vec![(si(), 20.0 * NM)], None).unwrap();
    let (r, _) = run_ion(&film, 5, 5e3, 400, 2.0, 2);
    assert_energy_profiles_close(&r);
    assert!(r.budget.backscattered > 0.0 && r.budget.transmitted > 0.0);
    let inside = r.energy.electronic.total() + r.energy.lattice.total();
    assert!(inside < r.budget.incident);
    // Per ion: one history at a time.
    for n in [1, 3] {
        let (one, _) = run_ion(&film, 5, 5e3, n, 2.0, 1);
        assert_energy_profiles_close(&one);
    }
    // Two layers: stopping in layer 2.
    let two = Stack::new(vec![(si(), 8.0 * NM), (si(), 40.0 * NM)], None).unwrap();
    let (r2, _) = run_ion(&two, 5, 3e3, 200, 2.0, 2);
    assert_energy_profiles_close(&r2);
    assert!(r2.range.layers[1].stopped > 0);
    // Deep implant: primaries and flight segments reach the overflow bin.
    let deep = Stack::semi_infinite(si());
    let (r3, _) = run_ion(&deep, 5, 4e4, 100, 2.0, 2);
    assert_energy_profiles_close(&r3);
    assert!(r3.range.depth_histogram.overflow > 0);
    assert!(r3.energy.electronic.overflow > 0.0 && r3.energy.lattice.overflow > 0.0);
}

/// In every bin, and in the underflow and overflow, the ion part plus the
/// recoil part of each profile is the all-particle profile.
fn assert_energy_split_sums(r: &IonReport) {
    let e = &r.energy;
    let s = e.split.as_ref().unwrap();
    let tol = 1e-9 * r.budget.incident;
    for ((ion, recoil), all) in [
        (&s.electronic_by_ions, &s.electronic_by_recoils),
        (&s.lattice_by_ions, &s.lattice_by_recoils),
    ]
    .into_iter()
    .zip([&e.electronic, &e.lattice])
    {
        assert_eq!((ion.binning, recoil.binning), (all.binning, all.binning));
        assert_eq!(ion.sums.len(), all.sums.len());
        for i in 0..all.sums.len() {
            assert!(
                (ion.sums[i] + recoil.sums[i] - all.sums[i]).abs() <= tol,
                "bin {i}"
            );
        }
        assert!((ion.underflow + recoil.underflow - all.underflow).abs() <= tol);
        assert!((ion.overflow + recoil.overflow - all.overflow).abs() <= tol);
    }
}

#[test]
fn saved_ion_reports_without_an_energy_split_are_readable() {
    let (report, _) = run_ion(&Stack::semi_infinite(si()), 5, 3e3, 3, 2.0, 1);
    let mut legacy = serde_json::to_value(&report).unwrap();
    assert!(legacy["energy"]
        .as_object_mut()
        .unwrap()
        .remove("split")
        .is_some());
    let restored: IonReport = serde_json::from_value(legacy.clone()).unwrap();
    assert!(restored.energy.split.is_none());
    assert_eq!(serde_json::to_value(restored).unwrap(), legacy);
}

#[test]
fn energy_profiles_split_into_ion_and_recoil_parts() {
    // A self-ion cascade: both the beam particle and the recoils lose energy
    // to the electrons and leave energy in the lattice.
    let stack = Stack::semi_infinite(si());
    let (r, _) = run_ion(&stack, 14, 5e3, 400, 2.0, 2);
    let s = r.energy.split.as_ref().unwrap();
    assert_energy_split_sums(&r);
    assert!(s.electronic_by_ions.total() > 0.0 && s.electronic_by_recoils.total() > 0.0);
    assert!(s.lattice_by_ions.total() > 0.0 && s.lattice_by_recoils.total() > 0.0);
    // The split of the profiles that escape, span two layers and overflow
    // the grid sums the same way.
    let film = Stack::new(vec![(si(), 20.0 * NM)], None).unwrap();
    let (r1, _) = run_ion(&film, 5, 5e3, 400, 2.0, 2);
    assert_energy_split_sums(&r1);
    let two = Stack::new(vec![(si(), 8.0 * NM), (si(), 40.0 * NM)], None).unwrap();
    let (r2, _) = run_ion(&two, 5, 3e3, 200, 2.0, 2);
    assert_energy_split_sums(&r2);
    let (r3, _) = run_ion(&stack, 5, 4e4, 100, 2.0, 2);
    assert_energy_split_sums(&r3);
    let split = r3.energy.split.as_ref().unwrap();
    assert!(split.electronic_by_ions.overflow > 0.0);
    assert!(split.lattice_by_recoils.overflow > 0.0);
}

#[test]
fn without_followed_recoils_the_recoil_part_of_the_ionization_is_empty() {
    let r = run_pka_only(1);
    let s = r.energy.split.as_ref().unwrap();
    assert_energy_split_sums(&r);
    assert_eq!(s.electronic_by_recoils.sums.iter().sum::<f64>(), 0.0);
    assert_eq!(
        (
            s.electronic_by_recoils.underflow,
            s.electronic_by_recoils.overflow
        ),
        (0.0, 0.0)
    );
    // No recoil moves, so the ionization is all the beam particles'.
    assert!(s.electronic_by_ions.total() > 0.0);
    assert!(
        (s.electronic_by_ions.total() - r.energy.electronic.total()).abs()
            < 1e-9 * r.budget.incident
    );
    // Every recoil stops where it was created with all of its energy
    // (`E_b` is 0 here), and that energy is left there by a recoil.
    let pka = r.damage.nrt.pka_energy_ev;
    assert!((s.lattice_by_recoils.total() - pka).abs() <= 1e-9 * r.budget.incident);
}

#[test]
fn energy_split_is_bit_identical_across_threads() {
    let stack = Stack::semi_infinite(si());
    let (r1, _) = run_ion(&stack, 14, 5e3, 400, 2.0, 1);
    for t in [2, 4] {
        let (r, _) = run_ion(&stack, 14, 5e3, 400, 2.0, t);
        assert_eq!(r1.energy.split, r.energy.split, "{t} threads");
    }
    let r1 = run_pka_only(1);
    for t in [2, 4] {
        assert_eq!(r1.energy.split, run_pka_only(t).energy.split, "{t} threads");
    }
}

#[test]
fn replacements_are_counted_for_self_ions() {
    // Si into Si with the recoil cutoff at E_d: moving Si atoms that stop
    // where they displaced a Si atom fill the site.
    let stack = Stack::semi_infinite(si());
    let (r, _) = run_ion(&stack, 14, 2e3, 100, 15.0, 2);
    let c = r.damage.cascade;
    assert!(c.replacements > 0, "{c:?}");
    assert!(c.replacements < c.displacements);
    assert_eq!(c.vacancies + c.replacements, c.displacements);
}

#[test]
fn report_carries_a_pearson_fit_or_its_reason() {
    let stack = Stack::semi_infinite(si());
    let ls = LindhardScharff::new();
    let bca = Bca::new(
        Beam::normal(Ion::new(5).unwrap(), 3e3, 1000),
        &stack,
        BcaConfig::new(5.0, 2.0),
        &ls,
        table(),
    )
    .unwrap();
    let proto = IonTally::new(&stack, &bca.species_z(), config()).unwrap();
    let r = bca.run(|| proto.clone()).unwrap().report(true);
    assert!(r.range.pearson_iv.is_some() != r.range.pearson_iv_error.is_some());
    assert!(r.range.dual_pearson.is_some() != r.range.dual_pearson_error.is_some());
    if let Some(p) = r.range.pearson_iv {
        let d = r.range.depth.unwrap();
        assert_eq!((p.mean, p.std_dev), (d.mean, d.std_dev));
    }
}

#[test]
fn dual_pearson_is_never_worse_than_the_single_pearson() {
    let p = PearsonIv::from_moments(80.0, 20.0, 0.6, 4.2).unwrap();
    let binning = Binning::new(0.0, 250.0, 80).unwrap();
    let hist = expected_histogram(binning, 2e5, |x| p.pdf(x));
    let fit = DualPearson::fit(&hist).unwrap();
    let single = fit.single_chi_square.expect("type IV moments");
    assert!(fit.chi_square <= single);
}

/// `follow_recoils = false` run with a depth grid shorter than the target, so
/// some PKAs land in the overflow bin.
fn run_pka_only(threads: usize) -> IonReport {
    let stack = Stack::new(vec![(si(), 10.0 * NM), (si(), 40.0 * NM)], Some(si())).unwrap();
    let ls = LindhardScharff::new();
    let mut cfg = BcaConfig::new(5.0, 2.0);
    cfg.follow_recoils = false;
    let bca = Bca::new(
        Beam::normal(Ion::new(5).unwrap(), 20e3, 200),
        &stack,
        cfg,
        &ls,
        table(),
    )
    .unwrap();
    let mut c = config();
    c.depth = Binning::new(0.0, 30.0 * NM, 30).unwrap();
    let proto = IonTally::new(&stack, &bca.species_z(), c).unwrap();
    with_threads(threads, || bca.run(|| proto.clone()).unwrap().report(false))
}

#[test]
fn nrt_depth_profile_sums_to_the_totals() {
    let r = run_pka_only(1);
    let (h, k) = (&r.damage.nrt_histogram, &r.damage.kinchin_pease_histogram);
    let n = r.damage.nrt;
    assert!(n.pka_count > 0 && n.nrt_displacements > 0.0);
    let close = |a: f64, b: f64| (a - b).abs() <= 1e-9 * b.abs();
    assert!(close(h.total(), n.nrt_displacements));
    assert!(close(k.total(), n.kinchin_pease_displacements));
    // The grid ends inside the substrate layer: PKAs beyond it overflow, and
    // nothing is shallower than the surface.
    assert!(h.overflow > 0.0 && k.overflow > 0.0);
    assert_eq!(h.underflow, 0.0);
    // Both layers contribute, and the profile reaches into the second layer.
    assert!(r.damage.layers.iter().all(|l| l.nrt.pka_count > 0));
    assert!(h.sums[15..].iter().any(|&v| v > 0.0));
    // Kinchin-Pease never lies below NRT, bin by bin.
    for (a, b) in h.sums.iter().zip(&k.sums) {
        assert!(b >= a);
    }
    // No cascades: the cascade count histograms hold only the PKAs.
    assert_eq!(r.damage.cascade.replacements, 0);
    assert_eq!(r.damage.vacancy_histogram.total(), n.pka_count);
}

#[test]
fn nrt_depth_profile_is_bit_identical_across_threads() {
    let r1 = run_pka_only(1);
    for t in [2, 4] {
        let r = run_pka_only(t);
        assert_eq!(
            r1.damage.nrt_histogram, r.damage.nrt_histogram,
            "{t} threads"
        );
        assert_eq!(
            r1.damage.kinchin_pease_histogram, r.damage.kinchin_pease_histogram,
            "{t} threads"
        );
    }
}
