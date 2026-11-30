//! The weighted least-squares fit of a Gaussian-sum PSF to a radial profile:
//! the settings, the result with its covariance and per-bin residuals, and
//! the grid start and Levenberg-Marquardt iterations. A private submodule of
//! `tally::psf`; its public items are re-exported at `lindhard::tally::psf`.
//! See [the module docs](super#how-the-fit-is-done).

use serde::{Deserialize, Serialize};

use super::model::{gauss_annulus, gauss_annulus_dw};
use super::{GaussianPsf, PsfError, PsfModel, RadialProfile};

/// How the energy scale `E` of the fitted PSF is set.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum PsfNormalization {
    /// `E` is fixed to the energy deposited in the slab,
    /// [`RadialProfile::total_ev`] (beyond `r_max` included), and only the
    /// shape `(α, β, η[, γ, ν])` is fitted. The fitted function then
    /// integrates to the slab energy. This is the default: the forms are
    /// normalised PSFs, and their scale is the deposited energy.
    #[default]
    SlabTotal,
    /// `E` is a free parameter. Only a form that describes the profile
    /// (reduced `χ²` near 1) then integrates to the slab energy; on a
    /// profile it does not describe, the weighted fit follows the
    /// best-measured bins and `E` can be far off (by a third for the double
    /// Gaussian on the transport profile of `lindhard/tests/psf.rs`).
    Free,
}

/// Settings of [`fit_psf`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct PsfFitOptions {
    /// How `E` is set.
    pub normalization: PsfNormalization,
    /// Start of the Levenberg-Marquardt iterations; `None` runs the grid
    /// search. Its model must match the fitted one; its `total_ev` is
    /// replaced by the slab energy under [`PsfNormalization::SlabTotal`].
    pub start: Option<GaussianPsf>,
    /// Points of the log-spaced width grid of the start search, from the
    /// first log edge to half the outer edge.
    pub grid_points: usize,
    /// Maximum Levenberg-Marquardt iterations.
    pub max_iterations: usize,
}

impl Default for PsfFitOptions {
    fn default() -> Self {
        Self {
            normalization: PsfNormalization::SlabTotal,
            start: None,
            grid_points: 40,
            max_iterations: 500,
        }
    }
}

/// One bin of a fit: data, model and normalised residual.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct PsfResidual {
    /// Inner edge, m.
    pub r_lo_m: f64,
    /// Outer edge, m.
    pub r_hi_m: f64,
    /// Bin energy, eV.
    pub observed_ev: f64,
    /// Fitted model energy in the bin, eV.
    pub model_ev: f64,
    /// Standard error of the bin energy, eV.
    pub std_err_ev: f64,
    /// `(observed - model) / std_err`; `None` for a bin left out of the fit
    /// (zero error).
    pub normalized: Option<f64>,
}

/// The result of [`fit_psf`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PsfFit {
    /// The fitted form.
    pub model: PsfModel,
    /// Where the normalised form comes from.
    pub source: String,
    /// How the fit was done.
    pub method: String,
    /// How `E` was set.
    pub normalization: PsfNormalization,
    /// The fitted PSF.
    pub psf: GaussianPsf,
    /// Parameter names, in the order of `values`, `std_errors` and
    /// `covariance`.
    pub parameter_names: Vec<String>,
    /// Fitted values (`E` first, fixed or fitted).
    pub values: Vec<f64>,
    /// Standard errors, the square roots of the covariance diagonal.
    pub std_errors: Vec<f64>,
    /// Covariance matrix, row-major, not scaled by the reduced `χ²`: `(Jᵀ W
    /// J)⁻¹` over the fitted parameters. Under
    /// [`PsfNormalization::SlabTotal`] the `E` row and column hold only the
    /// variance of the slab energy ([`RadialProfile::total_std_err_ev`]
    /// squared); its covariances with the shape are not estimated and are 0.
    pub covariance: Vec<Vec<f64>>,
    /// `χ²` at the minimum.
    pub chi2: f64,
    /// Degrees of freedom: bins used minus fitted parameters.
    pub dof: usize,
    /// `χ² / dof`.
    pub reduced_chi2: f64,
    /// Bins used (positive error).
    pub bins_used: usize,
    /// Levenberg-Marquardt iterations.
    pub iterations: usize,
    /// Whether the iterations stopped on a converged step rather than the
    /// iteration cap.
    pub converged: bool,
    /// Per-bin data, model and residuals (every bin of the profile).
    pub residuals: Vec<PsfResidual>,
}

impl PsfFit {
    /// Standard error of the named parameter.
    pub fn std_error(&self, name: &str) -> Option<f64> {
        self.parameter_names
            .iter()
            .position(|n| n == name)
            .map(|i| self.std_errors[i])
    }
}

/// How the fit is done, as recorded in a [`PsfFit`].
pub const PSF_FIT_METHOD: &str = "weighted least squares on the bin energies (not their logarithm), \
     model = exact annulus integral of E f(r), weights 1/sigma_i^2 from per-history errors, bins with \
     sigma_i = 0 left out; start from a log grid over the widths with linear least squares for the \
     amplitudes; Levenberg-Marquardt on the logarithms of the parameters with the analytic Jacobian; \
     covariance (J^T W J)^-1 over the fitted parameters in their natural units, not scaled by the \
     reduced chi^2; E fixed to the slab energy (default) or fitted, see normalization";

/// The data a fit uses: bins with a positive error.
struct FitData {
    a: Vec<f64>,
    b: Vec<f64>,
    y: Vec<f64>,
    sigma: Vec<f64>,
}

impl FitData {
    fn chi2(&self, model: PsfModel, p: &[f64]) -> f64 {
        let psf = GaussianPsf::from_values(model, p);
        (0..self.y.len())
            .map(|i| {
                let r = (self.y[i] - psf.annulus_energy_ev(self.a[i], self.b[i])) / self.sigma[i];
                r * r
            })
            .sum()
    }

    /// Weighted residuals `(y - μ)/σ` and the Jacobian `(∂μ/∂p)/σ`, row-major
    /// (one row per bin), in the natural parameters.
    fn residuals_and_jacobian(&self, model: PsfModel, p: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let k = model.terms();
        let np = model.parameters();
        let e = p[0];
        let mut w = vec![p[1]];
        let mut c = vec![1.0];
        for t in 1..k {
            w.push(p[2 * t]);
            c.push(p[2 * t + 1]);
        }
        let sum_c: f64 = c.iter().sum();
        let n = self.y.len();
        let mut r = vec![0.0; n];
        let mut jac = vec![0.0; n * np];
        for i in 0..n {
            let g: Vec<f64> = w
                .iter()
                .map(|w| gauss_annulus(self.a[i], self.b[i], *w))
                .collect();
            let m: f64 = g.iter().zip(&c).map(|(g, c)| g * c).sum::<f64>() / sum_c;
            let s = self.sigma[i];
            r[i] = (self.y[i] - e * m) / s;
            let row = &mut jac[i * np..(i + 1) * np];
            row[0] = m / s;
            for t in 0..k {
                let dw = gauss_annulus_dw(self.a[i], self.b[i], w[t]);
                let iw = if t == 0 { 1 } else { 2 * t };
                row[iw] = e * c[t] * dw / sum_c / s;
                if t > 0 {
                    row[2 * t + 1] = e * (g[t] - m) / sum_c / s;
                }
            }
        }
        (r, jac)
    }
}

/// Fits the double- or triple-Gaussian PSF to a radial profile. See
/// [the module docs](super#how-the-fit-is-done).
pub fn fit_psf(
    profile: &RadialProfile,
    model: PsfModel,
    options: &PsfFitOptions,
) -> Result<PsfFit, PsfError> {
    profile.validate()?;
    let np = model.parameters();
    // Indices of the fitted parameters; `E` (index 0) only if free.
    let free: Vec<usize> = match options.normalization {
        PsfNormalization::Free => (0..np).collect(),
        PsfNormalization::SlabTotal => (1..np).collect(),
    };
    let nf = free.len();
    let used: Vec<usize> = (0..profile.len())
        .filter(|&i| profile.std_err_ev[i] > 0.0)
        .collect();
    if used.len() < nf + 1 {
        return Err(PsfError::TooFewBins {
            used: used.len(),
            parameters: nf,
        });
    }
    if options.normalization == PsfNormalization::SlabTotal && profile.total_ev <= 0.0 {
        return Err(PsfError::Profile(
            "no energy in the slab to normalise the PSF to".into(),
        ));
    }
    let data = FitData {
        a: used.iter().map(|&i| profile.edges_m[i]).collect(),
        b: used.iter().map(|&i| profile.edges_m[i + 1]).collect(),
        y: used.iter().map(|&i| profile.energy_ev[i]).collect(),
        sigma: used.iter().map(|&i| profile.std_err_ev[i]).collect(),
    };
    let mut start = match options.start {
        Some(s) => {
            s.validate()?;
            if s.model() != model {
                return Err(PsfError::Parameters(
                    "the start's model differs from the fitted model".into(),
                ));
            }
            s.values()
        }
        None => grid_start(profile, &data, model, options.grid_points.max(2))?,
    };
    if options.normalization == PsfNormalization::SlabTotal {
        start[0] = profile.total_ev;
    }

    // Levenberg-Marquardt on θ = ln p over the fitted parameters.
    let mut p = start;
    let mut chi2 = data.chi2(model, &p);
    let mut lambda = 1e-3;
    let mut iterations = 0;
    let mut converged = false;
    while iterations < options.max_iterations {
        iterations += 1;
        let (r, jac) = data.residuals_and_jacobian(model, &p);
        // Chain rule to θ: ∂μ/∂θ_j = p_j ∂μ/∂p_j.
        let mut a = vec![0.0; nf * nf];
        let mut g = vec![0.0; nf];
        for (i, ri) in r.iter().enumerate() {
            let row = &jac[i * np..(i + 1) * np];
            for (j, &fj) in free.iter().enumerate() {
                let jj = row[fj] * p[fj];
                g[j] += jj * ri;
                for (k, &fk) in free.iter().enumerate().take(j + 1) {
                    a[j * nf + k] += jj * row[fk] * p[fk];
                }
            }
        }
        for j in 0..nf {
            for k in 0..j {
                a[k * nf + j] = a[j * nf + k];
            }
        }
        let mut improved = false;
        while lambda <= 1e16 {
            let mut m = a.clone();
            for j in 0..nf {
                m[j * nf + j] += lambda * a[j * nf + j].max(f64::MIN_POSITIVE);
            }
            let Some(delta) = crate::linalg::solve(m, g.clone(), nf) else {
                lambda *= 10.0;
                continue;
            };
            let mut pt = p.clone();
            for (d, &fj) in delta.iter().zip(&free) {
                pt[fj] = (p[fj].ln() + d).exp();
            }
            let c2 = data.chi2(model, &pt);
            if pt.iter().all(|v| v.is_finite() && *v > 0.0) && c2.is_finite() && c2 < chi2 {
                let step = delta.iter().fold(0.0f64, |m, d| m.max(d.abs()));
                let rel = (chi2 - c2) / c2.max(f64::MIN_POSITIVE);
                p = pt;
                chi2 = c2;
                lambda = (lambda * 0.1).max(1e-12);
                improved = true;
                if step < 1e-10 || rel < 1e-13 {
                    converged = true;
                }
                break;
            }
            lambda *= 10.0;
        }
        if !improved {
            // No step lowers χ²: a minimum to working precision.
            converged = true;
        }
        if converged {
            break;
        }
    }

    // Covariance over the fitted parameters, in their natural units.
    let (_, jac) = data.residuals_and_jacobian(model, &p);
    let n = data.y.len();
    let mut a = vec![0.0; nf * nf];
    for i in 0..n {
        let row = &jac[i * np..(i + 1) * np];
        for (j, &fj) in free.iter().enumerate() {
            for (k, &fk) in free.iter().enumerate() {
                a[j * nf + k] += row[fj] * row[fk];
            }
        }
    }
    let inv = crate::linalg::invert(a, nf).ok_or(PsfError::Singular)?;
    let mut covariance = vec![vec![0.0; np]; np];
    for (j, &fj) in free.iter().enumerate() {
        for (k, &fk) in free.iter().enumerate() {
            covariance[fj][fk] = inv[j * nf + k];
        }
    }
    if options.normalization == PsfNormalization::SlabTotal {
        covariance[0][0] = profile.total_std_err_ev * profile.total_std_err_ev;
    }
    // Every variance finite; those of the fitted parameters also positive
    // (the fixed `E` of `SlabTotal` carries the slab total's variance, which
    // is 0 for fewer than two histories).
    if !(0..np).all(|j| covariance[j][j].is_finite())
        || !free.iter().all(|&j| covariance[j][j] > 0.0)
    {
        return Err(PsfError::Singular);
    }
    let std_errors = (0..np).map(|j| covariance[j][j].sqrt()).collect();
    let psf = GaussianPsf::from_values(model, &p);
    let residuals = (0..profile.len())
        .map(|i| {
            let (lo, hi) = (profile.edges_m[i], profile.edges_m[i + 1]);
            let model_ev = psf.annulus_energy_ev(lo, hi);
            let s = profile.std_err_ev[i];
            PsfResidual {
                r_lo_m: lo,
                r_hi_m: hi,
                observed_ev: profile.energy_ev[i],
                model_ev,
                std_err_ev: s,
                normalized: (s > 0.0).then(|| (profile.energy_ev[i] - model_ev) / s),
            }
        })
        .collect();
    let dof = n - nf;
    Ok(PsfFit {
        model,
        source: model.source().to_string(),
        method: PSF_FIT_METHOD.to_string(),
        normalization: options.normalization,
        psf,
        parameter_names: model
            .parameter_names()
            .into_iter()
            .map(String::from)
            .collect(),
        values: p,
        std_errors,
        covariance,
        chi2,
        dof,
        reduced_chi2: chi2 / dof as f64,
        bins_used: n,
        iterations,
        converged,
        residuals,
    })
}

/// The start: the best `χ²` over a log grid of ordered widths, with the
/// amplitudes of each grid point from weighted linear least squares.
fn grid_start(
    profile: &RadialProfile,
    data: &FitData,
    model: PsfModel,
    points: usize,
) -> Result<Vec<f64>, PsfError> {
    let k = model.terms();
    // First positive edge to half the outer edge.
    let lo = profile.edges_m[1];
    let hi = (0.5 * profile.edges_m[profile.len()]).max(lo * 1.0001);
    let widths: Vec<f64> = (0..points)
        .map(|i| lo * (hi / lo).powf(i as f64 / (points - 1) as f64))
        .collect();
    let n = data.y.len();
    // Weighted basis columns g_i(w)/σ_i and data y_i/σ_i.
    let cols: Vec<Vec<f64>> = widths
        .iter()
        .map(|&w| {
            (0..n)
                .map(|i| gauss_annulus(data.a[i], data.b[i], w) / data.sigma[i])
                .collect()
        })
        .collect();
    let yw: Vec<f64> = (0..n).map(|i| data.y[i] / data.sigma[i]).collect();
    let mut best: Option<(f64, Vec<usize>, Vec<f64>)> = None;
    let mut idx = vec![0usize; k];
    let mut consider = |idx: &[usize]| {
        let mut m = vec![0.0; k * k];
        let mut rhs = vec![0.0; k];
        for i in 0..n {
            for j in 0..k {
                let cj = cols[idx[j]][i];
                rhs[j] += cj * yw[i];
                for l in 0..k {
                    m[j * k + l] += cj * cols[idx[l]][i];
                }
            }
        }
        let Some(amp) = crate::linalg::solve(m, rhs, k) else {
            return;
        };
        if !amp.iter().all(|a| a.is_finite() && *a > 0.0) {
            return;
        }
        let chi2: f64 = (0..n)
            .map(|i| {
                let mu: f64 = (0..k).map(|j| amp[j] * cols[idx[j]][i]).sum();
                (yw[i] - mu).powi(2)
            })
            .sum();
        if best.as_ref().is_none_or(|b| chi2 < b.0) {
            best = Some((chi2, idx.to_vec(), amp));
        }
    };
    // Every strictly increasing index tuple, in lexicographic order.
    fn next(idx: &mut [usize], points: usize) -> bool {
        let k = idx.len();
        let mut j = k;
        while j > 0 {
            j -= 1;
            if idx[j] < points - (k - j) {
                idx[j] += 1;
                for l in j + 1..k {
                    idx[l] = idx[l - 1] + 1;
                }
                return true;
            }
        }
        false
    }
    if points < k {
        return Err(PsfError::NoStart);
    }
    for (j, v) in idx.iter_mut().enumerate() {
        *v = j;
    }
    loop {
        consider(&idx);
        if !next(&mut idx, points) {
            break;
        }
    }
    let (_, idx, amp) = best.ok_or(PsfError::NoStart)?;
    // μ = Σ_t A_t g(w_t) with A_t = E c_t / Σc and c_0 = 1.
    let e: f64 = amp.iter().sum();
    let mut v = vec![e, widths[idx[0]]];
    for t in 1..k {
        v.push(widths[idx[t]]);
        v.push(amp[t] / amp[0]);
    }
    Ok(v)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tally::psf::LogRadialBinning;

    #[test]
    fn analytic_jacobian_matches_finite_differences() {
        for model in [PsfModel::DoubleGaussian, PsfModel::TripleGaussian] {
            let p: Vec<f64> = match model {
                PsfModel::DoubleGaussian => vec![100.0, 5e-9, 3e-7, 0.6],
                PsfModel::TripleGaussian => vec![100.0, 5e-9, 3e-7, 0.6, 4e-6, 0.3],
            };
            let b = LogRadialBinning::new(1e-10, 1e-4, 30).unwrap();
            let e = b.edges();
            let data = FitData {
                a: e[..e.len() - 1].to_vec(),
                b: e[1..].to_vec(),
                // y = 0, so the residuals are -μ without cancellation.
                y: vec![0.0; e.len() - 1],
                sigma: vec![1.0; e.len() - 1],
            };
            let np = model.parameters();
            let (r0, jac) = data.residuals_and_jacobian(model, &p);
            for j in 0..np {
                let col_max = (0..r0.len()).fold(0.0f64, |m, i| m.max(jac[i * np + j].abs()));
                let h = 1e-6 * p[j];
                let mut pp = p.clone();
                pp[j] += h;
                let mut pm = p.clone();
                pm[j] -= h;
                let (rp, _) = data.residuals_and_jacobian(model, &pp);
                let (rm, _) = data.residuals_and_jacobian(model, &pm);
                for i in 0..r0.len() {
                    let fd = -(rp[i] - rm[i]) / (2.0 * h);
                    let an = jac[i * np + j];
                    assert!(
                        (fd - an).abs() <= 1e-6 * an.abs() + 1e-8 * col_max,
                        "{model:?} p{j} bin {i}: {fd} vs {an}"
                    );
                }
            }
        }
    }
}
