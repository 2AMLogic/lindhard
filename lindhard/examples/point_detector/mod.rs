//! A point-detector (next-event) estimate of the bremsstrahlung leaving the
//! front face of a flat, single-material, semi-infinite target toward one
//! direction (issue #566). Shared by the `brems_point_detector` example and
//! `tests/brems_point_detector.rs`.
//!
//! Every photon the transport emits is scored, whether or not it went toward
//! the detector. A photon of energy `k`, emitted at depth `x` by an electron
//! moving along the unit vector `u`, adds to the yield per steradian toward
//! the outward direction `n`, at the angle `θ` from the outward normal,
//!
//! ```text
//! k (3/16π) (1 + (n·u)²) exp(−μ(k) x / cos θ)
//! ```
//!
//! The first factor is the dipole emission pattern the engine samples
//! (`photon::brems`, "Direction"), normalised over the sphere. The exponential
//! is the chance of leaving without an interaction. The photon histories are
//! not changed, so this is a score on the same run, not a change of its
//! physics. It counts uncollided photons only. The same tally counts the
//! photons the run itself sent into the polar ring, split into uncollided and
//! scattered, which measures the scattered part and checks the estimate.

pub(crate) mod aperture;

use lindhard::electron::transport::{
    BremsPhoton, ElectronState, ElectronTally, Face, Fate, PhotonOutcome,
};
use lindhard::input::electron::ResolvedElectron;
use serde::Serialize;

/// Gauss-Legendre nodes and weights on `[-1, 1]`, 4 points.
const GAUSS: [(f64, f64); 4] = [
    (-0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
    (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
];

/// Check the geometry assumed by attenuation and the beam used by `Transport::run`.
pub(crate) fn validate_setup(run: &ResolvedElectron) -> Result<(), &'static str> {
    if !run
        .target
        .stack()
        .is_some_and(|stack| stack.layers().len() == 1 && stack.back_face_m().is_none())
    {
        return Err("the target must be a single semi-infinite material");
    }
    if !run.beam.is_point() {
        return Err("the beam must be a point beam at the origin without divergence");
    }
    Ok(())
}

/// What is scored: the photon energy window and the two acceptances.
#[derive(Debug, Clone)]
pub(crate) struct Acceptance {
    /// Photon energy window `[lo, hi)`, eV.
    pub(crate) window_ev: [f64; 2],
    /// Intervals `[a, b)` left out of the window, eV.
    pub(crate) exclude_ev: Vec<[f64; 2]>,
    /// Polar angle of the detector from the outward normal, degrees.
    pub(crate) detector_polar_deg: f64,
    /// Azimuth of the detector about the depth axis, `atan2(z, y)`, degrees.
    pub(crate) detector_azimuth_deg: f64,
    /// The polar ring (all azimuths) about the detector, degrees.
    pub(crate) ring_deg: [f64; 2],
}

impl Acceptance {
    /// A scored window must be covered by the emitted spectrum. A photon
    /// can lose energy by scattering, but it cannot move up into the window.
    pub(crate) fn validate_window(&self, cutoff_ev: f64) -> Result<(), &'static str> {
        let [lo, hi] = self.window_ev;
        if !(lo.is_finite() && hi.is_finite() && cutoff_ev <= lo && lo < hi) {
            return Err("the finite scoring window must start at or above the generation cutoff");
        }
        if self
            .exclude_ev
            .iter()
            .any(|&[a, b]| !(lo <= a && a < b && b <= hi))
        {
            return Err(
                "excluded intervals must have positive width and lie within the scoring window",
            );
        }
        Ok(())
    }

    fn accepts(&self, k_ev: f64) -> bool {
        k_ev >= self.window_ev[0]
            && k_ev < self.window_ev[1]
            && !self.exclude_ev.iter().any(|&[a, b]| k_ev >= a && k_ev < b)
    }

    /// Unit vector from the front face (outward normal `-x`) to the detector.
    pub(crate) fn detector(&self) -> [f64; 3] {
        let (s, c) = self.detector_polar_deg.to_radians().sin_cos();
        let (sa, ca) = self.detector_azimuth_deg.to_radians().sin_cos();
        [-c, s * ca, s * sa]
    }

    /// Solid angle of the ring, sr.
    pub(crate) fn ring_solid_angle_sr(&self) -> f64 {
        std::f64::consts::TAU
            * (self.ring_deg[0].to_radians().cos() - self.ring_deg[1].to_radians().cos())
    }
}

/// Sums over the histories of one chunk.
#[derive(Debug, Clone, Default, Serialize)]
pub(crate) struct Batch {
    /// Histories of the chunk.
    pub(crate) histories: u64,
    /// Emitted photons inside the window.
    pub(crate) emitted: u64,
    /// Point-detector score, eV/sr, uncollided.
    pub(crate) detector_ev_per_sr: f64,
    /// The same score averaged over the solid angle of the ring, eV/sr.
    pub(crate) ring_ev_per_sr: f64,
    /// Energy the run sent out of the front face into the ring without an
    /// interaction, eV.
    pub(crate) ring_uncollided_ev: f64,
    /// Energy the run sent into the ring after scattering, eV (exit energy).
    pub(crate) ring_scattered_ev: f64,
    /// Photons counted in `ring_uncollided_ev`.
    pub(crate) ring_uncollided: u64,
    /// Photons counted in `ring_scattered_ev`.
    pub(crate) ring_scattered: u64,
}

/// The tally. `mu` is the total linear attenuation coefficient of the target,
/// 1/m, at a photon energy in eV; its front face is the plane `x = 0`.
pub(crate) struct PointDetector<'a> {
    acceptance: &'a Acceptance,
    mu: &'a (dyn Fn(f64) -> f64 + Sync),
    current: Batch,
    done: Vec<Batch>,
}

impl<'a> PointDetector<'a> {
    pub(crate) fn new(acceptance: &'a Acceptance, mu: &'a (dyn Fn(f64) -> f64 + Sync)) -> Self {
        Self {
            acceptance,
            mu,
            current: Batch::default(),
            done: Vec::new(),
        }
    }

    /// The chunks of the run in history order, empty ones left out.
    pub(crate) fn into_batches(self) -> Vec<Batch> {
        std::iter::once(self.current)
            .chain(self.done)
            .filter(|b| b.histories > 0)
            .collect()
    }

    fn score(&mut self, u: [f64; 3], photon: &BremsPhoton) {
        let k = photon.energy_ev;
        if !self.acceptance.accepts(k) {
            return;
        }
        let depth = photon.position[0].max(0.0);
        let mu = (self.mu)(k);
        let norm = 3.0 / (16.0 * std::f64::consts::PI);
        let n = self.acceptance.detector();
        let cos_u = n[0] * u[0] + n[1] * u[1] + n[2] * u[2];
        let cos_n = self.acceptance.detector_polar_deg.to_radians().cos();
        self.current.emitted += 1;
        self.current.detector_ev_per_sr +=
            k * norm * (1.0 + cos_u * cos_u) * (-mu * depth / cos_n).exp();

        // Ring average: the azimuth average of (n·u)² is exact, and the
        // polar one is a quadrature in cos θ (uniform in solid angle).
        let [lo, hi] = self.acceptance.ring_deg;
        let (a, b) = (hi.to_radians().cos(), lo.to_radians().cos());
        let mut ring = 0.0;
        for (node, weight) in GAUSS {
            let c = 0.5 * (a + b) + 0.5 * (b - a) * node;
            let mean_sq = c * c * u[0] * u[0] + 0.5 * (1.0 - c * c) * (u[1] * u[1] + u[2] * u[2]);
            ring += 0.5 * weight * (1.0 + mean_sq) * (-mu * depth / c).exp();
        }
        self.current.ring_ev_per_sr += k * norm * ring;
    }

    fn count_escape(&mut self, photon: &BremsPhoton) {
        let PhotonOutcome::Escaped {
            face: Face::Front,
            energy_ev,
            cos_exit,
            uncollided,
            ..
        } = &photon.outcome
        else {
            return;
        };
        let polar = cos_exit.clamp(0.0, 1.0).acos().to_degrees();
        let [lo, hi] = self.acceptance.ring_deg;
        if !(polar >= lo && polar < hi && self.acceptance.accepts(*energy_ev)) {
            return;
        }
        // The transport's own collision state: it normalises the emission
        // direction, so an exit direction need not equal it bit for bit.
        if *uncollided {
            self.current.ring_uncollided += 1;
            self.current.ring_uncollided_ev += energy_ev;
        } else {
            self.current.ring_scattered += 1;
            self.current.ring_scattered_ev += energy_ev;
        }
    }
}

impl ElectronTally for PointDetector<'_> {
    fn bremsstrahlung(&mut self, after: &ElectronState, photon: &BremsPhoton) {
        // The emission leaves the electron's direction unchanged, so the
        // state after it carries the direction the photon was emitted about.
        self.score(after.dir, photon);
        self.count_escape(photon);
    }

    fn end_history(&mut self, _index: u64, _fate: Fate) {
        self.current.histories += 1;
    }

    fn merge(&mut self, other: Self) {
        self.done.push(other.current);
        self.done.extend(other.done);
    }
}
