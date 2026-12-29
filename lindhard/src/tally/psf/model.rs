//! The fitted forms: the double- and triple-Gaussian proximity functions
//! ([`PsfModel`]) and the parameter set [`GaussianPsf`] scaled to an energy,
//! with the closed-form annulus integral of one Gaussian term and its
//! derivative, which the fit ([`super::fit`]) uses. A private submodule of
//! `tally::psf`; its public items are re-exported at `lindhard::tally::psf`.
//! See [the module docs](super#the-fitted-forms).

use std::f64::consts::PI;

use serde::{Deserialize, Serialize};

use super::PsfError;

/// Which proximity function is fitted.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum PsfModel {
    /// `(α, β, η)`: Mao et al. (2025) eq. (1), after Chang (1975).
    DoubleGaussian,
    /// `(α, β, η, γ, ν)`: Rosa Figueiro (2015) eq. (72) with two backscatter
    /// terms.
    TripleGaussian,
}

impl PsfModel {
    /// Number of Gaussian terms.
    pub fn terms(&self) -> usize {
        match self {
            PsfModel::DoubleGaussian => 2,
            PsfModel::TripleGaussian => 3,
        }
    }

    /// Number of free parameters, `E` included.
    pub fn parameters(&self) -> usize {
        2 * self.terms()
    }

    /// The name of the model in the CSV exports (`double_gaussian` or
    /// `triple_gaussian`).
    pub fn tag(&self) -> &'static str {
        match self {
            PsfModel::DoubleGaussian => "double_gaussian",
            PsfModel::TripleGaussian => "triple_gaussian",
        }
    }

    /// Parameter names in [`PsfFit::values`](super::PsfFit::values) order.
    pub fn parameter_names(&self) -> Vec<&'static str> {
        match self {
            PsfModel::DoubleGaussian => vec!["total_ev", "alpha_m", "beta_m", "eta"],
            PsfModel::TripleGaussian => {
                vec!["total_ev", "alpha_m", "beta_m", "eta", "gamma_m", "nu"]
            }
        }
    }

    /// Source of the normalised form, as recorded in a [`PsfFit`](super::PsfFit).
    pub fn source(&self) -> &'static str {
        match self {
            PsfModel::DoubleGaussian => {
                "f(r) = [exp(-r^2/alpha^2)/alpha^2 + eta exp(-r^2/beta^2)/beta^2] / (pi (1 + eta)): \
                 Mao, Zhu, Cheng and Wang, Discover Nano 20, 84 (2025), doi:10.1186/s11671-025-04264-0, \
                 eq. (1), after Chang, J. Vac. Sci. Technol. 12, 1271 (1975), doi:10.1116/1.568515"
            }
            PsfModel::TripleGaussian => {
                "f(r) = [exp(-r^2/alpha^2)/alpha^2 + eta exp(-r^2/beta^2)/beta^2 + nu exp(-r^2/gamma^2)/gamma^2] \
                 / (pi (1 + eta + nu)): Rosa Figueiro, PhD thesis, Univ. Grenoble Alpes (2015), \
                 HAL tel-01206934, eq. (72) with two backscatter terms (beta_1 = beta, eta_1 = eta, \
                 beta_2 = gamma, eta_2 = nu)"
            }
        }
    }
}

/// A double- or triple-Gaussian PSF scaled to the energy `total_ev`:
/// `E f(r)`, eV/m² (see [the module docs](super#the-fitted-forms)). The
/// triple form has `gamma_m` and `nu`; the double form has neither.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct GaussianPsf {
    /// The energy `E` the PSF integrates to, eV.
    pub total_ev: f64,
    /// Forward-scattering width `α`, m.
    pub alpha_m: f64,
    /// Backscattering width `β`, m.
    pub beta_m: f64,
    /// Ratio `η` of the `β` term to the `α` term.
    pub eta: f64,
    /// Third width `γ`, m (triple Gaussian only).
    pub gamma_m: Option<f64>,
    /// Ratio `ν` of the `γ` term to the `α` term (triple Gaussian only).
    pub nu: Option<f64>,
}

impl GaussianPsf {
    /// Double Gaussian `(E, α, β, η)`.
    pub fn double(total_ev: f64, alpha_m: f64, beta_m: f64, eta: f64) -> Result<Self, PsfError> {
        let p = Self {
            total_ev,
            alpha_m,
            beta_m,
            eta,
            gamma_m: None,
            nu: None,
        };
        p.validate()?;
        Ok(p)
    }

    /// Triple Gaussian `(E, α, β, η, γ, ν)`.
    pub fn triple(
        total_ev: f64,
        alpha_m: f64,
        beta_m: f64,
        eta: f64,
        gamma_m: f64,
        nu: f64,
    ) -> Result<Self, PsfError> {
        let p = Self {
            total_ev,
            alpha_m,
            beta_m,
            eta,
            gamma_m: Some(gamma_m),
            nu: Some(nu),
        };
        p.validate()?;
        Ok(p)
    }

    /// The model: triple if `gamma_m` is set.
    pub fn model(&self) -> PsfModel {
        if self.gamma_m.is_some() {
            PsfModel::TripleGaussian
        } else {
            PsfModel::DoubleGaussian
        }
    }

    /// Checks that every parameter is positive and finite and that `gamma_m`
    /// and `nu` are both set or both unset.
    pub fn validate(&self) -> Result<(), PsfError> {
        if self.gamma_m.is_some() != self.nu.is_some() {
            return Err(PsfError::Parameters(
                "gamma_m and nu must both be set or both unset".into(),
            ));
        }
        if self.values().iter().all(|v| v.is_finite() && *v > 0.0) {
            Ok(())
        } else {
            Err(PsfError::Parameters(format!(
                "every parameter must be positive and finite, got {:?}",
                self.values()
            )))
        }
    }

    /// Parameters in [`PsfModel::parameter_names`] order.
    pub fn values(&self) -> Vec<f64> {
        let mut v = vec![self.total_ev, self.alpha_m, self.beta_m, self.eta];
        if let (Some(g), Some(n)) = (self.gamma_m, self.nu) {
            v.extend([g, n]);
        }
        v
    }

    pub(super) fn from_values(model: PsfModel, v: &[f64]) -> Self {
        Self {
            total_ev: v[0],
            alpha_m: v[1],
            beta_m: v[2],
            eta: v[3],
            gamma_m: (model == PsfModel::TripleGaussian).then(|| v[4]),
            nu: (model == PsfModel::TripleGaussian).then(|| v[5]),
        }
    }

    /// `(widths, weights)` with the `α` term's weight 1.
    fn terms(&self) -> (Vec<f64>, Vec<f64>) {
        let mut w = vec![self.alpha_m, self.beta_m];
        let mut c = vec![1.0, self.eta];
        if let (Some(g), Some(n)) = (self.gamma_m, self.nu) {
            w.push(g);
            c.push(n);
        }
        (w, c)
    }

    /// The normalised PSF `f(r)`, 1/m².
    pub fn normalized_per_m2(&self, r_m: f64) -> f64 {
        let (w, c) = self.terms();
        let sum_c: f64 = c.iter().sum();
        let s: f64 = w
            .iter()
            .zip(&c)
            .map(|(w, c)| c / (w * w) * (-(r_m * r_m) / (w * w)).exp())
            .sum();
        s / (PI * sum_c)
    }

    /// The areal energy density `E f(r)`, eV/m².
    pub fn density_ev_per_m2(&self, r_m: f64) -> f64 {
        self.total_ev * self.normalized_per_m2(r_m)
    }

    /// Energy in the annulus `[a, b)`, eV, by the closed-form integral of
    /// [the module docs](super#how-the-fit-is-done).
    pub fn annulus_energy_ev(&self, a_m: f64, b_m: f64) -> f64 {
        let (w, c) = self.terms();
        let sum_c: f64 = c.iter().sum();
        let s: f64 = w
            .iter()
            .zip(&c)
            .map(|(w, c)| c * gauss_annulus(a_m, b_m, *w))
            .sum();
        self.total_ev * s / sum_c
    }
}

/// `exp(-a²/w²) - exp(-b²/w²)`, the fraction of a normalised 2D Gaussian
/// term of width `w` in the annulus `[a, b)`, without cancellation for thin
/// annuli.
pub(super) fn gauss_annulus(a: f64, b: f64, w: f64) -> f64 {
    let w2 = w * w;
    -(-(a * a) / w2).exp() * (-(b * b - a * a) / w2).exp_m1()
}

/// `d/dw` of [`gauss_annulus`]: `(2/w³)(a² e^(-a²/w²) - b² e^(-b²/w²))`.
pub(super) fn gauss_annulus_dw(a: f64, b: f64, w: f64) -> f64 {
    let w2 = w * w;
    2.0 / (w2 * w) * (a * a * (-(a * a) / w2).exp() - b * b * (-(b * b) / w2).exp())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn annulus_integral_matches_quadrature() {
        let p = GaussianPsf::triple(7.0, 3e-9, 2e-7, 0.7, 4e-6, 0.2).unwrap();
        for (a, b) in [(0.0, 1e-9), (2e-9, 9e-9), (1e-7, 5e-7), (3e-6, 1e-5)] {
            // Simpson's rule on E f(r) 2πr dr.
            let n = 20_000;
            let h = (b - a) / n as f64;
            let f = |r: f64| p.density_ev_per_m2(r) * 2.0 * PI * r;
            let mut s = f(a) + f(b);
            for i in 1..n {
                s += f(a + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
            }
            let q = s * h / 3.0;
            let c = p.annulus_energy_ev(a, b);
            assert!(
                (q - c).abs() <= 1e-9 * c.abs().max(1e-300),
                "[{a}, {b}): {q} vs {c}"
            );
        }
        // Normalised: the whole plane holds E.
        assert!((p.annulus_energy_ev(0.0, 1.0) - 7.0).abs() < 1e-12);
        let d = GaussianPsf::double(1.0, 1e-9, 1e-7, 0.5).unwrap();
        assert!((d.annulus_energy_ev(0.0, 1.0) - 1.0).abs() < 1e-15);
        // f(0) = (1/α² + η/β²) / (π (1 + η)).
        let f0 = (1.0 / 1e-18 + 0.5 / 1e-14) / (PI * 1.5);
        assert!((d.normalized_per_m2(0.0) - f0).abs() < 1e-12 * f0);
    }
}
