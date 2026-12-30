//! Source and collision contributions to the finite detector of An et al.
//! (Data in Brief 17, 744, 2018). For each real event, score the probability
//! of leaving the target toward the detector without another collision.
//! This is the next-event estimator (Kulesza et al., MCNP 6.3 Theory & User
//! Manual, LA-UR-22-30006, §2.5.6 "Flux at a Detector"). The ordinary photon walk continues.
//! Sampling a uniform point on the detector disk integrates its solid angle.
//! A separate stream per primary keeps the transport draws unchanged.

use std::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use lindhard::constants::{ELECTRON_REST_ENERGY, ELEMENTARY_CHARGE, PLANCK, SPEED_OF_LIGHT};
use lindhard::electron::transport::{
    BremsPhoton, ElectronState, ElectronTally, Fate, RelaxationProduct,
};
use lindhard::photon::{AtomPhotonData, Curve};
use lindhard::rng::{stream, uniform};
use serde::Serialize;

use super::{Acceptance, GAUSS};

pub(crate) const SOLID_ANGLE_SR: f64 = 0.00335;
pub(crate) const RADIUS_M: f64 = 0.002;
const AXIS: [f64; 3] = [-FRAC_1_SQRT_2, FRAC_1_SQRT_2, 0.0];

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// An area-uniform point on the face-on disk, centred on the specular ray.
/// Its distance follows from the published solid angle and active radius.
fn disk_point(radial: f64, azimuth: f64) -> [f64; 3] {
    let cos_half = 1.0 - SOLID_ANGLE_SR / TAU;
    let distance = RADIUS_M * cos_half / (1.0 - cos_half * cos_half).sqrt();
    let r = RADIUS_M * radial.sqrt();
    let (s, c) = (TAU * azimuth).sin_cos();
    [
        AXIS[0] * distance + FRAC_1_SQRT_2 * r * c,
        AXIS[1] * distance + FRAC_1_SQRT_2 * r * c,
        r * s,
    ]
}

/// Direction to the sampled disk point and the solid angle it represents
/// divided by the nominal detector solid angle: A cos(incidence) / (r² Ω).
fn detector_ray(pos: [f64; 3], point: [f64; 3]) -> ([f64; 3], f64) {
    let ray = std::array::from_fn(|i| point[i] - pos[i]);
    let r2 = dot(ray, ray);
    let dir = ray.map(|x| x / r2.sqrt());
    (
        dir,
        PI * RADIUS_M.powi(2) * dot(dir, AXIS).max(0.0) / (r2 * SOLID_ANGLE_SR),
    )
}

/// The same angular laws as photon::sample: Thomson × F² for Rayleigh
/// and Klein–Nishina × S for Compton. The XCOM partial cross sections set
/// the probabilities of these channels; normalize each angular law separately.
struct PhaseFunction<'a> {
    curve: &'a Curve,
    coherent: bool,
    alpha: f64,
    xmax: f64,
    z: f64,
}

impl PhaseFunction<'_> {
    // t = (1 − cos θ)/2; dΩ = 4π dt. Also return E'/E.
    fn value(&self, t: f64) -> (f64, f64) {
        let cos = 1.0 - 2.0 * t;
        let x = self.xmax * t.sqrt();
        if self.coherent {
            // CoherentSampler holds F fixed below its first knot.
            let f = self.curve.eval(x.max(self.curve.x()[0]));
            ((1.0 + cos * cos) * f * f, 1.0)
        } else {
            let eps = 1.0 / (1.0 + 2.0 * self.alpha * t);
            let s = self.curve.eval(x.max(f64::MIN_POSITIVE)).min(self.z);
            (eps * eps * (eps + eps.recip() - 1.0 + cos * cos) * s, eps)
        }
    }

    fn density(&self, cos: f64) -> (f64, f64) {
        // Integrate separately between interpolation knots of F or S. A
        // whole-sphere grid can miss the narrow forward peak.
        let mut left = 0.0;
        let mut integral = 0.0;
        for right in self
            .curve
            .x()
            .iter()
            .take_while(|&&x| x < self.xmax)
            .map(|x| (x / self.xmax).powi(2))
            .chain(std::iter::once(1.0))
        {
            let half = (right - left) * 0.5;
            for (node, weight) in GAUSS {
                integral += half * weight * self.value(left + half * (node + 1.0)).0;
            }
            left = right;
        }
        let (value, eps) = self.value(0.5 * (1.0 - cos.clamp(-1.0, 1.0)));
        (value / (4.0 * PI * integral), eps)
    }
}

#[derive(Default, Serialize)]
pub(crate) struct Scores {
    pub(crate) histories: u64,
    #[serde(skip)]
    pub(crate) vacancies: u64,
    pub(crate) emitted: u64,
    pub(crate) collisions: u64,
    #[serde(rename = "direct_ev_per_sr")]
    pub(crate) direct: f64,
    #[serde(rename = "scattered_ev_per_sr")]
    pub(crate) scattered: f64,
    /// Sum of squared total per-primary scores, (eV/sr)².
    pub(crate) history_score_squared: f64,
}

pub(crate) struct Aperture<'a> {
    count_photons: bool,
    acceptance: &'a Acceptance,
    atom: &'a AtomPhotonData,
    mu: &'a (dyn Fn(f64) -> f64 + Sync),
    seed: u64,
    history: u64,
    history_score: f64,
    pub(crate) sums: Scores,
}

impl<'a> Aperture<'a> {
    pub(crate) fn new(
        acceptance: &'a Acceptance,
        atom: &'a AtomPhotonData,
        mu: &'a (dyn Fn(f64) -> f64 + Sync),
        seed: u64,
    ) -> Self {
        Self {
            count_photons: false,
            acceptance,
            atom,
            mu,
            seed,
            history: 0,
            history_score: 0.0,
            sums: Scores::default(),
        }
    }

    /// Count photons for the continuum-subtracted K-series measurement.
    pub(crate) fn line_counts(mut self) -> Self {
        self.count_photons = true;
        self
    }

    fn ray(&self, pos: [f64; 3]) -> ([f64; 3], f64) {
        // All contributions from a primary use the same sampled detector
        // point. Their covariance is retained in the per-history second moment.
        let mut rng = stream(!self.seed, self.history);
        detector_ray(pos, disk_point(uniform(&mut rng), uniform(&mut rng)))
    }

    fn escaped_score(&self, k: f64, depth: f64, dir: [f64; 3]) -> f64 {
        if !self.acceptance.accepts(k) || dir[0] >= 0.0 {
            return 0.0;
        }
        let score = if self.count_photons { 1.0 } else { k };
        score * (-(self.mu)(k) * depth.max(0.0) / -dir[0]).exp()
    }
}

impl ElectronTally for Aperture<'_> {
    fn begin_history(&mut self, index: u64, _: &ElectronState) {
        self.history = index;
        self.history_score = 0.0;
    }

    fn bremsstrahlung(&mut self, after: &ElectronState, photon: &BremsPhoton) {
        self.sums.emitted += 1;
        let (dir, weight) = self.ray(photon.position);
        let dipole = 3.0 / (16.0 * PI) * (1.0 + dot(after.dir, dir).powi(2));
        let score = weight * dipole * self.escaped_score(photon.energy_ev, photon.position[0], dir);
        self.sums.direct += score;
        self.history_score += score;
    }

    fn relaxed_shell(
        &mut self,
        _: &ElectronState,
        _: &lindhard::electron::inelastic::InnerShell,
        _: f64,
        product: &RelaxationProduct,
        _: Option<(
            &lindhard::electron::secondary::SecondaryEvent,
            Option<&ElectronState>,
        )>,
    ) {
        self.sums.vacancies += 1;
        if let RelaxationProduct::Photon(photon) = product {
            self.sums.emitted += 1;
            let (dir, weight) = self.ray(photon.position);
            let score =
                weight / (4.0 * PI) * self.escaped_score(photon.energy_ev, photon.position[0], dir);
            self.sums.direct += score;
            self.history_score += score;
        }
    }

    fn photon_collision(&mut self, _: usize, pos: [f64; 3], incoming: [f64; 3], k: f64) {
        self.sums.collisions += 1;
        let (dir, weight) = self.ray(pos);
        let total = self.atom.total_barns(k);
        let xmax = k * ELEMENTARY_CHARGE / (PLANCK * SPEED_OF_LIGHT * 1e10);
        let alpha = k * ELEMENTARY_CHARGE / ELECTRON_REST_ENERGY;
        for (coherent, curve, sigma) in [
            (true, &self.atom.form_factor, self.atom.coherent.eval(k)),
            (
                false,
                &self.atom.scattering_function,
                self.atom.incoherent.eval(k),
            ),
        ] {
            let phase = PhaseFunction {
                curve,
                coherent,
                alpha,
                xmax,
                z: f64::from(self.atom.z),
            };
            let (pdf, eps) = phase.density(dot(incoming, dir));
            let score = weight * (sigma / total) * pdf * self.escaped_score(k * eps, pos[0], dir);
            self.sums.scattered += score;
            self.history_score += score;
        }
    }

    fn end_history(&mut self, _: u64, _: Fate) {
        self.sums.histories += 1;
        self.sums.history_score_squared += self.history_score.powi(2);
    }

    fn merge(&mut self, other: Self) {
        self.sums.histories += other.sums.histories;
        self.sums.vacancies += other.sums.vacancies;
        self.sums.emitted += other.sums.emitted;
        self.sums.collisions += other.sums.collisions;
        self.sums.direct += other.sums.direct;
        self.sums.scattered += other.sums.scattered;
        self.sums.history_score_squared += other.sums.history_score_squared;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use lindhard::photon::PhotonTable;

    #[test]
    fn weighted_disk_samples_integrate_the_solid_angle_and_dipole() {
        let (mut weight, mut dipole) = (0.0, 0.0);
        let steps = 1000;
        for i in 0..steps {
            let (dir, w) = detector_ray(
                [0.0; 3],
                disk_point((f64::from(i) + 0.5) / f64::from(steps), 0.125),
            );
            weight += w;
            dipole += w * (1.0 + dot(dir, AXIS).powi(2));
        }
        let c = 1.0 - SOLID_ANGLE_SR / TAU;
        assert!((weight / f64::from(steps) - 1.0).abs() < 1e-11);
        assert!((dipole / f64::from(steps) - (1.0 + (1.0 + c + c * c) / 3.0)).abs() < 1e-11);
        let rim = disk_point(1.0, 0.25);
        assert!((rim[2] - RADIUS_M).abs() < 1e-14);
        assert!((dot(rim, AXIS) - 0.0612).abs() < 0.0001);
    }

    #[test]
    fn scatter_phase_integral_matches_independent_fine_grid() {
        let table = PhotonTable::standard();
        for z in [13, 22] {
            let atom = table.atom(z).unwrap();
            for k in [2000.0, 5500.0, 10_000.0, 15_000.0, 20_000.0, 25_000.0] {
                let xmax = k * ELEMENTARY_CHARGE / (PLANCK * SPEED_OF_LIGHT * 1e10);
                let alpha = k * ELEMENTARY_CHARGE / ELECTRON_REST_ENERGY;
                for (coherent, curve) in [
                    (true, &atom.form_factor),
                    (false, &atom.scattering_function),
                ] {
                    let phase = PhaseFunction {
                        curve,
                        coherent,
                        alpha,
                        xmax,
                        z: f64::from(z),
                    };
                    let steps = 100_000;
                    let mut integral = 0.0;
                    for i in 0..steps {
                        let cos = 2.0 * (f64::from(i) + 0.5) / f64::from(steps) - 1.0;
                        let x = xmax * ((1.0 - cos) / 2.0).sqrt();
                        let eps = 1.0 / (1.0 + alpha * (1.0 - cos));
                        integral += if coherent {
                            (1.0 + cos * cos) * curve.eval(x.max(curve.x()[0])).powi(2)
                        } else {
                            (eps + 1.0 / eps - (1.0 - cos * cos)) * eps.powi(2) * curve.eval(x)
                        };
                    }
                    let reference = integral * 4.0 * PI / f64::from(steps);
                    let (pdf, eps) = phase.density(0.0);
                    let integral = phase.value(0.5).0 / pdf;
                    assert!(
                        (integral / reference - 1.0).abs() < 2e-6,
                        "Z={z}, k={k}, coherent={coherent}"
                    );
                    assert_eq!(eps, if coherent { 1.0 } else { 1.0 / (1.0 + alpha) });
                }
            }
        }
    }

    #[test]
    fn collision_score_includes_the_scattering_probability_and_attenuation() {
        let table = PhotonTable::standard();
        let mut atom = table.atom(13).unwrap().clone();
        let flat = |y| Curve::new(vec![0.001, 30_000.0], vec![y, y]).unwrap();
        atom.photoelectric = flat(7.0);
        atom.incoherent = flat(2.0);
        atom.coherent = flat(1.0);
        atom.form_factor = flat(1.0);
        let a = Acceptance {
            window_ev: [7950.0, 8050.0],
            exclude_ev: vec![],
            detector_polar_deg: 45.0,
            detector_azimuth_deg: 0.0,
            ring_deg: [40.0, 50.0],
        };
        let mut tally = Aperture::new(&a, &atom, &|_| 1e5, 1);
        let pos = [2e-6, 0.0, 0.0];
        let incoming = AXIS.map(|x| -x);
        let (ray, weight) = tally.ray(pos);
        // A backscattered Compton photon is below 7950 eV. A constant
        // form factor gives Thomson scattering, here with probability 1/10.
        let thomson = 3.0 / (16.0 * PI) * (1.0 + dot(incoming, ray).powi(2));
        let want = weight * 8000.0 * thomson * 0.1 * (1e5 * pos[0] / ray[0]).exp();
        tally.photon_collision(0, pos, incoming, 8000.0);
        assert!((tally.sums.scattered / want - 1.0).abs() < 1e-12);
    }

    #[test]
    fn line_score_is_a_photon_count_per_steradian() {
        use lindhard::electron::data::Subshell;
        use lindhard::electron::inelastic::InnerShell;
        use lindhard::photon::PhotonOutcome;
        let table = PhotonTable::standard();
        let a = Acceptance {
            window_ev: [1300.0, 1700.0],
            exclude_ev: vec![],
            detector_polar_deg: 45.0,
            detector_azimuth_deg: 0.0,
            ring_deg: [40.0, 50.0],
        };
        let mut tally = Aperture::new(&a, table.atom(13).unwrap(), &|_| 0.0, 1).line_counts();
        let st = ElectronState {
            pos: [0.0; 3],
            dir: [1., 0., 0.],
            energy_ev: 3000.,
            layer: 0,
            region: 0,
        };
        let line = RelaxationProduct::Photon(BremsPhoton {
            energy_ev: 1487.,
            direction: st.dir,
            position: st.pos,
            outcome: PhotonOutcome::Missed,
        });
        let shell = InnerShell {
            z: 13,
            subshell: Subshell::K,
            binding_energy_ev: 1564.,
        };
        tally.relaxed_shell(&st, &shell, 1800., &line, None);
        let (_, weight) = tally.ray(st.pos);
        assert_eq!(tally.sums.vacancies, 1);
        assert_eq!(tally.sums.direct, weight / (4.0 * PI));
    }

    #[test]
    fn compton_contribution_uses_energy_after_scattering() {
        let table = PhotonTable::standard();
        let a = Acceptance {
            window_ev: [2000.0, 25000.0],
            exclude_ev: vec![[7000.0, 9000.0]],
            detector_polar_deg: 45.0,
            detector_azimuth_deg: 0.0,
            ring_deg: [40.0, 50.0],
        };
        let mut tally = Aperture::new(&a, table.atom(13).unwrap(), &|_| 0.0, 1);
        let away = AXIS.map(|x| -x);
        // 7.5 keV, even backscattered, is still inside the excluded window.
        tally.photon_collision(0, [0.0; 3], away, 7500.0);
        assert_eq!(tally.sums.scattered, 0.0);
        // A 7.1 keV photon can enter the accepted band by backscattering.
        tally.photon_collision(0, [0.0; 3], away, 7100.0);
        assert!(tally.sums.scattered > 0.0);
        tally.end_history(0, Fate::Stopped);
        assert_eq!(
            tally.sums.history_score_squared,
            tally.sums.scattered.powi(2)
        );
    }
}
