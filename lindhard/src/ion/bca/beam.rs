//! The incident beam and its two opt-in samplers, the primary-energy spectrum
//! and the angular divergence about the nominal direction, with the run
//! metadata each reports.
//!
//! A private submodule of `ion::bca`: its public items are re-exported at
//! `lindhard::ion::bca`.

use rand_core::Rng;

use crate::ion::crystal::Divergence;
use crate::ion::stopping::Ion;
use crate::rng::uniform;

use super::HistoryError;

/// The incident beam.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Beam {
    /// Projectile species (atomic number and mass).
    pub ion: Ion,
    /// Incident kinetic energy, eV.
    pub energy_ev: f64,
    /// Polar angle of incidence from the surface normal, radians, in `[0, pi/2)`.
    pub polar_rad: f64,
    /// Azimuth of incidence about the normal, radians.
    pub azimuth_rad: f64,
    /// Number of primary histories.
    pub count: u64,
}

impl Beam {
    /// Normal incidence.
    pub fn normal(ion: Ion, energy_ev: f64, count: u64) -> Self {
        Self {
            ion,
            energy_ev,
            polar_rad: 0.0,
            azimuth_rad: 0.0,
            count,
        }
    }

    /// Unit direction `[x, y, z]` of incidence.
    pub fn direction(&self) -> [f64; 3] {
        let (s, c) = self.polar_rad.sin_cos();
        let (sa, ca) = self.azimuth_rad.sin_cos();
        [c, s * ca, s * sa]
    }
}

/// Word position (in the 32-bit words of the ChaCha stream) of the segment
/// of a history's random stream that beam-divergence draws come from:
/// `2^65`. The transport draws start at word 0 and never reach it, and it is
/// disjoint from the thermal-displacement segment (`2^66`) and the
/// crystal-shift segment (`2^67`) (each is far shorter than the gap to the
/// next), so enabling divergence leaves every other draw of the history
/// unchanged.
pub const DIVERGENCE_STREAM_WORD: u128 = 1u128 << 65;

/// Word position of the segment of a history's random stream that the
/// primary-energy draw of a [`EnergySpectrum`] comes from: `2^64`.
///
/// The transport draws start at word 0 and never reach it; it is disjoint
/// from the divergence (`2^65`), thermal (`2^66`) and crystal-shift (`2^67`)
/// segments (each is far shorter than the gap to the next). `2^68` words is
/// the ChaCha period, so the segments cannot go higher than `2^67`; `2^64`
/// is the free slot below them. A run without a spectrum never touches it.
pub const ENERGY_STREAM_WORD: u128 = 1u128 << 64;

/// A discrete, weighted spectrum of primary energies (a recoil, or PKA,
/// spectrum). Each history selects one line with probability proportional to
/// its weight, from a copy of its own stream at [`ENERGY_STREAM_WORD`], so the
/// choice is independent of the thread count and changes no other draw.
///
/// Lines are discrete: there is no interpolation and no continuous spectrum.
/// Selection is by inversion of the cumulative normalised weights with one
/// [`uniform`] draw.
#[derive(Debug, Clone, PartialEq)]
pub struct EnergySpectrum {
    /// `(energy_ev, normalised weight)` in input order.
    lines: Vec<(f64, f64)>,
    /// Running sum of the normalised weights, last entry forced to 1.
    cumulative: Vec<f64>,
}

impl EnergySpectrum {
    /// Build from `(energy_ev, weight)` lines. Needs at least one line;
    /// energies and weights must be finite and positive. Weights are
    /// normalised to sum to 1.
    pub fn new(lines: &[(f64, f64)]) -> Result<Self, String> {
        if lines.is_empty() {
            return Err("needs at least one line".to_string());
        }
        for (i, &(e, w)) in lines.iter().enumerate() {
            if !(e.is_finite() && e > 0.0) {
                return Err(format!(
                    "line {i}: energy {e} eV must be finite and positive"
                ));
            }
            if !(w.is_finite() && w > 0.0) {
                return Err(format!("line {i}: weight {w} must be finite and positive"));
            }
        }
        let total: f64 = lines.iter().map(|l| l.1).sum();
        if !(total.is_finite() && total > 0.0) {
            return Err("the weights do not sum to a finite positive number".to_string());
        }
        let norm: Vec<(f64, f64)> = lines.iter().map(|&(e, w)| (e, w / total)).collect();
        let mut acc = 0.0;
        let mut cumulative: Vec<f64> = norm
            .iter()
            .map(|l| {
                acc += l.1;
                acc
            })
            .collect();
        if let Some(last) = cumulative.last_mut() {
            *last = 1.0;
        }
        Ok(Self {
            lines: norm,
            cumulative,
        })
    }

    /// `(energy_ev, normalised weight)` of each line, in input order.
    pub fn lines(&self) -> &[(f64, f64)] {
        &self.lines
    }

    /// Smallest line energy, eV.
    pub fn min_energy_ev(&self) -> f64 {
        self.lines.iter().map(|l| l.0).fold(f64::INFINITY, f64::min)
    }

    /// Largest line energy, eV.
    pub fn max_energy_ev(&self) -> f64 {
        self.lines.iter().map(|l| l.0).fold(0.0, f64::max)
    }

    /// Draw a line index with one uniform variate from `rng`.
    pub fn sample_index<R: Rng + ?Sized>(&self, rng: &mut R) -> usize {
        let u = uniform(rng);
        self.cumulative
            .iter()
            .position(|&c| u < c)
            .unwrap_or(self.lines.len() - 1)
    }

    /// Draw a primary energy, eV.
    pub fn sample<R: Rng + ?Sized>(&self, rng: &mut R) -> f64 {
        self.lines[self.sample_index(rng)].0
    }
}

/// One line of [`EnergySpectrumMetadata`].
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub struct SpectrumLineMetadata {
    /// Line energy, eV.
    pub energy_ev: f64,
    /// Normalised weight (the lines sum to 1).
    pub weight: f64,
}

/// Run metadata of a primary-energy spectrum
/// ([`Bca::spectrum_metadata`](super::Bca::spectrum_metadata)).
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub struct EnergySpectrumMetadata {
    /// The lines with normalised weights, in input order.
    pub lines: Vec<SpectrumLineMetadata>,
    /// Word position of the random-stream segment the draw comes from.
    pub stream_word: &'static str,
}

impl EnergySpectrumMetadata {
    /// Metadata of `spectrum`.
    pub fn new(spectrum: &EnergySpectrum) -> Self {
        Self {
            lines: spectrum
                .lines()
                .iter()
                .map(|&(energy_ev, weight)| SpectrumLineMetadata { energy_ev, weight })
                .collect(),
            stream_word: "2^64",
        }
    }
}

/// Most deflected directions drawn for one primary before
/// [`Bca::with_divergence`](super::Bca::with_divergence)'s inward conditioning
/// gives up with [`BcaError::BeamDivergence`](super::BcaError::BeamDivergence).
/// For the small-angle spreads the input front end accepts, one draw is inward
/// with probability about one half or more, so exhausting 1000 attempts has
/// probability below `2^-1000`; the bound only guarantees that a pathological
/// setting cannot hang a run.
pub const MAX_DIVERGENCE_ATTEMPTS: u32 = 1000;

/// Run metadata of a beam divergence
/// ([`Bca::divergence_metadata`](super::Bca::divergence_metadata)): the
/// distribution, its width and the incidence policy, so a result states the
/// spread it was run with.
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub struct DivergenceMetadata {
    /// `"gaussian"` or `"uniform-cone"`.
    pub model: &'static str,
    /// Which angle `width_rad` is: `"sigma_per_plane"` (Gaussian standard
    /// deviation of each of two orthogonal plane angles) or
    /// `"cone_half_angle"` (uniform in solid angle).
    pub width_kind: &'static str,
    /// The width, radians.
    pub width_rad: f64,
    /// The width, degrees (the unit the input uses).
    pub width_deg: f64,
    /// Incidence policy: `"inward-conditioned"`, i.e. the distribution
    /// conditioned on directions into the target by rejection sampling.
    pub incidence: &'static str,
    /// Rejection-sampling attempt bound per primary.
    pub max_attempts: u32,
    /// Word position of the random-stream segment the draws come from.
    pub stream_word: &'static str,
}

impl DivergenceMetadata {
    /// Metadata of `divergence`; `None` for [`Divergence::None`].
    pub fn new(divergence: &Divergence) -> Option<Self> {
        let (model, width_kind, width_rad) = match *divergence {
            Divergence::None => return None,
            Divergence::Gaussian { sigma_rad } => ("gaussian", "sigma_per_plane", sigma_rad),
            Divergence::UniformCone { half_angle_rad } => {
                ("uniform-cone", "cone_half_angle", half_angle_rad)
            }
        };
        Some(Self {
            model,
            width_kind,
            width_rad,
            width_deg: width_rad.to_degrees(),
            incidence: "inward-conditioned",
            max_attempts: MAX_DIVERGENCE_ATTEMPTS,
            stream_word: "2^65",
        })
    }
}

/// Draw `divergence` about `central` until the direction points into the
/// target (`dir[0] > 0`), at most [`MAX_DIVERGENCE_ATTEMPTS`] times. The
/// result is the divergence law conditioned on inward incidence.
pub(super) fn sample_inward<R: Rng + ?Sized>(
    divergence: &Divergence,
    central: [f64; 3],
    rng: &mut R,
) -> Result<[f64; 3], HistoryError> {
    for _ in 0..MAX_DIVERGENCE_ATTEMPTS {
        let d = divergence.sample_direction(central, rng);
        if d[0] > 0.0 {
            return Ok(d);
        }
    }
    Err(HistoryError::BeamDivergence {
        attempts: MAX_DIVERGENCE_ATTEMPTS,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inward_sampling_is_bounded_and_cannot_hang() {
        use crate::ion::crystal::Divergence;
        // A zero-width spread about an outward direction never yields an
        // inward sample: the bound turns the loop into an error.
        let mut rng = crate::rng::stream(1, 0);
        let r = sample_inward(
            &Divergence::Gaussian { sigma_rad: 0.0 },
            [-1.0, 0.0, 0.0],
            &mut rng,
        );
        assert_eq!(
            r,
            Err(HistoryError::BeamDivergence {
                attempts: MAX_DIVERGENCE_ATTEMPTS
            })
        );
    }

    #[test]
    fn beam_direction_is_unit_and_inward() {
        let b = Beam {
            ion: Ion::new(5).unwrap(),
            energy_ev: 1e3,
            polar_rad: 0.7,
            azimuth_rad: 2.0,
            count: 1,
        };
        let d = b.direction();
        assert!((d[0] * d[0] + d[1] * d[1] + d[2] * d[2] - 1.0).abs() < 1e-15);
        assert!((d[0] - 0.7f64.cos()).abs() < 1e-15);
    }
}
