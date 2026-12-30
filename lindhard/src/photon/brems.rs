//! Bremsstrahlung generation by electrons: the spectral cross section per
//! element above a photon-energy cutoff, and the sampler the electron
//! transport uses along a free flight.
//!
//! # Model
//!
//! The spectrum is the nonrelativistic Born approximation for an unscreened
//! nucleus (Sommerfeld 1931; Kramers 1923), per atom:
//!
//! ```text
//! dσ/dk = (8/3) α Z² r_e² (mc² / (T k)) ln[(1 + √(1 − y)) / (1 − √(1 − y))]
//!       = (16/3) α Z² r_e² (mc² / (T k)) artanh √(1 − y),  y = k/T
//! ```
//!
//! with `T` the electron kinetic energy, `k` the photon energy and `r_e` the
//! classical electron radius. In Gaunt-factor form it is the Kramers cross
//! section times the Born Gaunt factor
//! `g_B(y) = (√3/π) ln[(1 + √(1 − y)) / (1 − √(1 − y))] = (2√3/π) artanh √(1 − y)`. Its soft-photon limit is
//! the classical one (Low's theorem): the spectrum of a sudden velocity
//! change, `dW/dω = (2e²/3πc³)|Δv|²`, integrated over Rutherford scattering,
//! gives `dσ/dk → (8/3) α Z² r_e² (mc²/Tk) ln(4T/k)` (test
//! `soft_limit_is_the_classical_spectrum`). Its energy integral is
//! `∫₀ᵀ k dσ/dk dk = (16/3) α Z² r_e² mc²`, independent of `T` (test
//! `first_moment_is_independent_of_the_electron_energy`).
//!
//! Sources, each stated read or unread as in the `docs/data-provenance.md`
//! row:
//!
//! * S. Nozawa, N. Itoh and Y. Kohyama, "Relativistic thermal bremsstrahlung
//!   Gaunt factor for the intracluster plasma", Astrophys. J. Suppl. Ser.
//!   **117**, 677 (1998), arXiv:astro-ph/9802096v2 (**read**): eq. (34)
//!   writes the nonrelativistic Born Gaunt factor with the Elwert factor
//!   `f_E = (η_f/η_i) [1 − exp(−2πη_i)] / [1 − exp(−2πη_f)]`, `η² = Z² Ry/ε`
//!   (eq. 26).
//! * The Elwert factor is applied only on request
//!   ([`KramersBrems::with_elwert`], "Elwert factor" below); the default is
//!   the Born spectrum. It raises the energy integral
//!   of the spectrum by 12 to 39 % at 10 to 50 keV (least for C at
//!   50 keV, most for W at 10 keV): it enhances the tip, where the final
//!   electron is slow. Against the radiative stopping power of NIST ESTAR
//!   (the Seltzer-Berger spectrum, electron-nucleus and electron-electron,
//!   integrated over photon energy) the Kramers integral is 0.80 to 1.03 for
//!   C to Cu and 0.84 to 1.51 for Zr to Pb over 10 to 50 keV, the excess
//!   being at 10 keV (`lindhard/tests/electron_bremsstrahlung.rs`, with the
//!   ESTAR values of `lindhard/tests/data/estar_radiative_stopping.toml`;
//!   ESTAR is code output, so that comparison is a consistency check, not a
//!   validation).
//! * G. Elwert, Ann. Phys. **434**, 178 (1939); A. Sommerfeld, Ann. Phys.
//!   **403**, 665 (1931); H. A. Kramers, Phil. Mag. **46**, 836 (1923);
//!   H. A. Koch and J. W. Motz, Rev. Mod. Phys. **31**, 920 (1959), eq. 3BN:
//!   the origins of the formula, **not read**. The form above was derived
//!   here from the Born approximation and checked against its classical
//!   limit.
//! * The partial-wave tables that replace the Born approximation at these
//!   energies (R. H. Pratt, H. K. Tseng, C. M. Lee, L. Kissel and
//!   C. MacCallum, At. Data Nucl. Data Tables **20**, 175 (1977);
//!   S. M. Seltzer and M. J. Berger, At. Data Nucl. Data Tables **35**, 345
//!   (1986)) are **not read and not used**.
//!
//! # Elwert factor
//!
//! [`KramersBrems::with_elwert`] multiplies the spectrum of element `Z` by
//! the Elwert factor (Nozawa et al. 1998, eqs. (26) and (34), **read**),
//!
//! ```text
//! f_E = h(2πη_f) / h(2πη_i),   h(x) = x / (1 − e^−x),
//! η_i = Z √(Ry/T),   η_f = Z √(Ry/(T − k))
//! ```
//!
//! It is off by default. With it, the Al thick-target yields along the central
//! ray at the five energies from 5 to 25 keV are 0.76 to 0.97 of the measured
//! yields. Reproduction over the detector aperture remains unresolved at all
//! five energies (`docs/validation.md`). The factor gives a finite cross
//! section at the tip `k → T`. Nothing in it is fitted. The paper's accuracy
//! estimate at `γ² = Z² Ry/(k_B T_plasma) ≤ 0.1` (eq. (32), §§3–4) is for
//! thermally averaged hydrogen and helium at photon energies near
//! `k_B T_plasma`. In Al, `η_i²` and `η_f²` depend on the electron energies
//! before and after each emission. The accuracy of the monoenergetic Al
//! spectrum remains open.
//!
//! `h` increases and `h(x)/x` decreases, so with `s = √(1 − k/T)` and
//! `η_f = η_i/s` the factor lies in `[1, 1/s]` for every `Z`. The sampler uses
//! that bound: its rate is that of the majorant
//! `M(T) = artanh(s_c)/s_c ≥ f_E artanh(s)` on `[cutoff, T)`
//! (`s_c = √(1 − cutoff/T)`), and a proposed event is kept with probability
//! `f_E artanh(s) / M(T)`. A rejected event is a null collision: no photon,
//! no energy loss. Thinning a Poisson process this way is exact and needs no
//! per-element table.
//!
//! # What is left out
//!
//! * Screening: the nucleus is bare, so the cross section scales as `Z²`.
//! * Relativity: valid for `T ≪ mc²`.
//! * Electron-electron bremsstrahlung (about `1/Z` of the nuclear part).
//! * The Coulomb (partial-wave) correction: for slow electrons on heavy
//!   elements (`η = Z √(Ry/T) ≳ 1`, tungsten below 50 keV) the Born
//!   approximation overestimates (the ESTAR numbers above).
//! * Photons below the cutoff are not generated and their energy is not
//!   taken from the electron: it stays with the electron and is deposited by
//!   collisions instead.
//!
//! # Direction
//!
//! The photon is emitted about the electron's instantaneous direction with
//! the classical dipole pattern `(1 + cos²θ)/2`: the nonrelativistic pattern
//! for the dominant small-momentum-transfer collisions, in which the
//! acceleration is transverse to the velocity and the scattering plane is
//! averaged over. The shape-function fits of Kissel, Quarles and Pratt (At.
//! Data Nucl. Data Tables **28**, 381 (1983); **not read**) are quoted in
//! D. Gonzales, B. Cavness and S. Williams, Phys. Rev. A **84**, 052726
//! (2011), arXiv:1302.4920 (**read**) as
//! `S ∝ (1 − β₁ cos θ)^−m Σᵢ Aᵢ Pᵢ(cos θ)` with `m = 4.5`: they tilt the
//! pattern forward for faster electrons, most for photon energies near the
//! electron energy. That tilt is not modelled. The thick-target measurements
//! of the same group (D. Gonzales and S. Williams, AIP Conf. Proc. **1525**,
//! 114 (2013), arXiv:1304.1853; D. Gonzales, B. Cavness and S. Williams,
//! arXiv:1302.4920; both **read**) find the emitted radiation isotropic for
//! `k/E₀ < 0.7` at 10 to 20 keV on Ag and Au, where most of the radiated
//! energy is.

use std::sync::OnceLock;

use rand_core::Rng;

use crate::constants::{ELECTRON_MASS, FINE_STRUCTURE, SPEED_OF_LIGHT};
use crate::rng::uniform;
use crate::vec3::V3;

use super::sample::{rotate, MC2_EV};

/// 1 barn in m².
const BARN_M2: f64 = 1.0e-28;

/// Classical electron radius `r_e = e²/(4π ε₀ m_e c²)`, m, from the CODATA
/// constants of [`crate::constants`].
const R_E_M2: f64 =
    crate::constants::COULOMB_E2 / (ELECTRON_MASS * SPEED_OF_LIGHT * SPEED_OF_LIGHT);

/// `(16/3) α r_e² mc²`, m²·eV: the spectrum is this times
/// `Z² artanh √(1 − y) / (T k)`.
const KRAMERS_M2_EV: f64 = (16.0 / 3.0) * FINE_STRUCTURE * R_E_M2 * R_E_M2 * MC2_EV;

/// Number of cells of the integral table.
const TABLE_CELLS: usize = 461;

/// Spacing of that table in `u = ln(T / cutoff)`.
const TABLE_DU: f64 = 0.05;

/// `ln(T / cutoff)` up to which the integral of the spectrum is tabulated
/// (`T / cutoff ≈ 10¹⁰`); beyond it the integral continues on its asymptote.
const LN_RATIO_MAX: f64 = TABLE_CELLS as f64 * TABLE_DU;

/// `ln 4`.
/// `k/T` below which the log factor is evaluated as `ln(1 + s) − ½ ln y`.
const SMALL_RATIO: f64 = 1.0e-6;
const LN_4: f64 = 2.0 * std::f64::consts::LN_2;

/// Errors from building the bremsstrahlung model or its samplers.
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
pub enum BremsError {
    /// The photon-energy cutoff is not finite and strictly positive.
    #[error("invalid bremsstrahlung cutoff {cutoff_ev} eV: must be finite and positive")]
    Cutoff {
        /// The offending cutoff, eV.
        cutoff_ev: f64,
    },
    /// A material has no element with a positive `Σ n Z²`.
    #[error("the bremsstrahlung sampler of a material needs at least one element")]
    NoElements,
}

/// The Kramers bremsstrahlung spectrum with the photon-energy cutoff below
/// which no photon is generated. See the [module docs](self).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KramersBrems {
    cutoff_ev: f64,
    elwert: bool,
}

impl KramersBrems {
    /// The spectrum with its photon-energy cutoff at `cutoff_ev` (finite,
    /// positive).
    pub fn new(cutoff_ev: f64) -> Result<Self, BremsError> {
        if cutoff_ev.is_finite() && cutoff_ev > 0.0 {
            Ok(Self {
                cutoff_ev,
                elwert: false,
            })
        } else {
            Err(BremsError::Cutoff { cutoff_ev })
        }
    }

    /// The same spectrum multiplied by the Elwert factor (module docs,
    /// "Elwert factor").
    pub fn with_elwert(mut self) -> Self {
        self.elwert = true;
        self
    }

    /// The model's name in run metadata: `"kramers-born"` or `"elwert-born"`.
    pub fn name(&self) -> &'static str {
        if self.elwert {
            "elwert-born"
        } else {
            "kramers-born"
        }
    }

    /// The photon-energy cutoff, eV.
    pub fn cutoff_ev(&self) -> f64 {
        self.cutoff_ev
    }

    /// The spectral cross section `dσ/dk` of element `z` for an electron of
    /// kinetic energy `t_ev` and a photon of energy `k_ev`, barns per eV:
    /// the model's value for every `0 < k < t` (the cutoff bounds what is
    /// generated, not the formula), and 0 outside that range.
    pub fn differential_cross_section(&self, z: u8, t_ev: f64, k_ev: f64) -> f64 {
        if !(t_ev.is_finite() && k_ev.is_finite() && k_ev > 0.0 && k_ev < t_ev) {
            return 0.0;
        }
        let y = k_ev / t_ev;
        let log = if self.elwert {
            elwert_log(z, t_ev, y)
        } else {
            kramers_log(y)
        };
        KRAMERS_M2_EV * f64::from(z).powi(2) * log / (t_ev * k_ev) / BARN_M2
    }

    /// `∫_{cutoff}^{t} dσ/dk dk` of element `z`: the cross section for
    /// generating a photon at all, barns (0 when `t_ev <= cutoff`).
    pub fn total_cross_section(&self, z: u8, t_ev: f64) -> f64 {
        if !(t_ev.is_finite() && t_ev > self.cutoff_ev) {
            return 0.0;
        }
        let u = (t_ev / self.cutoff_ev).ln();
        let shape = if self.elwert {
            // In `ln y = −v²`, which removes the square root at the tip.
            simpson(
                |v| 2.0 * v * elwert_log(z, t_ev, (-v * v).exp()),
                0.0,
                u.sqrt(),
                QUADRATURE_STEPS,
            )
        } else {
            shape_integral(u)
        };
        KRAMERS_M2_EV * f64::from(z).powi(2) * shape / t_ev / BARN_M2
    }

    /// `∫₀^{t} k dσ/dk dk` of element `z` at electron energy `t_ev` over the
    /// whole spectrum, barns·eV: [`Self::energy_cross_section`] for the Born
    /// spectrum, a quadrature with the Elwert factor (0 for a `t_ev` that is
    /// not finite and positive).
    pub fn energy_cross_section_at(&self, z: u8, t_ev: f64) -> f64 {
        if !(t_ev.is_finite() && t_ev > 0.0) {
            return 0.0;
        }
        if !self.elwert {
            return self.energy_cross_section(z);
        }
        // `∫₀¹ f_E artanh √(1 − y) dy` with `y = sin² θ`.
        let integral = simpson(
            |theta| {
                let (sin, cos) = theta.sin_cos();
                if sin <= 0.0 {
                    0.0
                } else {
                    2.0 * sin * cos * elwert_log(z, t_ev, sin * sin)
                }
            },
            0.0,
            std::f64::consts::FRAC_PI_2,
            QUADRATURE_STEPS,
        );
        KRAMERS_M2_EV * f64::from(z).powi(2) * integral / BARN_M2
    }

    /// `∫₀^{t} k dσ/dk dk` of element `z` over the whole **Born** spectrum
    /// (below the cutoff included; the Elwert factor is not in it, see
    /// [`Self::energy_cross_section_at`]), barns·eV: `k` times it, summed over the elements of
    /// a material, is the radiative stopping power per atom density.
    pub fn energy_cross_section(&self, z: u8) -> f64 {
        KRAMERS_M2_EV * f64::from(z).powi(2) / BARN_M2
    }
}

/// The log factor `artanh(√(1 − y)) = ½ ln[(1 + √(1 − y))/(1 − √(1 − y))] = ln[(1 + √(1 − y))/√y]` of the
/// Kramers spectrum, `0 < y <= 1`: logarithmically infinite as `y → 0`, 0 at
/// `y = 1`.
fn kramers_log(y: f64) -> f64 {
    let s = (1.0 - y).sqrt();
    if y > SMALL_RATIO {
        s.atanh()
    } else {
        // `s` rounds to 1 for tiny `y`, where `atanh(s)` is infinite.
        s.ln_1p() - 0.5 * y.ln()
    }
}

/// Panels of the Elwert quadratures (even).
const QUADRATURE_STEPS: usize = 2000;

fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let mut sum = f(a) + f(b);
    for i in 1..n {
        sum += f(a + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

/// Rydberg energy `α² m_e c² / 2`, eV.
const RYDBERG_EV: f64 = 0.5 * FINE_STRUCTURE * FINE_STRUCTURE * MC2_EV;

/// `f_E artanh √(1 − y)`: the log factor with the Elwert factor of element
/// `z`, `0 < y <= 1`. At `y = 1` it is the finite limit `1 − e^{−2πη_i}`.
fn elwert_log(z: u8, t_ev: f64, y: f64) -> f64 {
    // `h(x) = x / (1 − e^−x)`.
    let h = |x: f64| x / -(-x).exp_m1();
    let a = std::f64::consts::TAU * f64::from(z) * (RYDBERG_EV / t_ev).sqrt();
    let s = (1.0 - y).sqrt();
    if s <= 0.0 {
        -(-a).exp_m1()
    } else {
        kramers_log(y) * h(a / s) / h(a)
    }
}

/// `F(u) = ∫_{e^-u}^1 kramers_log(y) dy / y` with `e^-u = cutoff / T`: the
/// integral of the spectrum in `y = k/T`, `u >= 0`, so that the total cross
/// section is `(16/3) α Z² r_e² mc² F(u) / T`.
///
/// With `s = √(1 − e^-u)`, `F(u) = 2 artanh(s) − 2s + G(u)`: the first two
/// terms are the closed-form integral of `s(t) = √(1 − e^-t)` over `0..u`, and
/// `G` integrates `artanh(s) − s`, which vanishes like `t^{3/2}` at 0 and
/// grows smoothly beyond, so `G(u)/u^{5/2}` is nearly linear in `u`.
fn shape_integral(u: f64) -> f64 {
    let s = (-(-u).exp_m1()).sqrt();
    // `artanh(s) = ln(1 + s) + u/2`, finite when `s` rounds to 1.
    let artanh_s = if (-u).exp() > SMALL_RATIO {
        s.atanh()
    } else {
        s.ln_1p() + 0.5 * u
    };
    2.0 * artanh_s - 2.0 * s + residual_integral(u)
}

/// `G(u) = ∫₀^u [artanh(√(1 − e^-t)) − √(1 − e^-t)] dt`, interpolated from
/// [`residual_table`] up to [`LN_RATIO_MAX`] and continued on its asymptote
/// `G' = (u + ln 4)/2 − 1` beyond.
fn residual_integral(u: f64) -> f64 {
    let table = residual_table();
    let x = u / TABLE_DU;
    let last = table.len() - 1;
    if x >= last as f64 {
        let u0 = LN_RATIO_MAX;
        return table[last] * u0.powf(2.5)
            + 0.25 * (u * u - u0 * u0)
            + (0.5 * LN_4 - 1.0) * (u - u0);
    }
    let i = x.floor() as usize;
    let w = x - i as f64;
    (table[i] + w * (table[i + 1] - table[i])) * u.powf(2.5)
}

/// `G(u)/u^{5/2}` ([`residual_integral`]) at `u = 0, TABLE_DU, …,
/// LN_RATIO_MAX`, by the composite Simpson rule, built once per process
/// (`G(u)/u^{5/2} → 2/15` as `u → 0`).
fn residual_table() -> &'static [f64] {
    static TABLE: OnceLock<Vec<f64>> = OnceLock::new();
    TABLE.get_or_init(|| {
        let n = (LN_RATIO_MAX / TABLE_DU).round() as usize;
        let g = |t: f64| {
            let s = (-(-t).exp_m1()).sqrt();
            s.atanh() - s
        };
        let simpson = |f: &dyn Fn(f64) -> f64, a: f64, b: f64, steps: usize| {
            let h = (b - a) / steps as f64;
            let mut sum = f(a) + f(b);
            for k in 1..steps {
                sum += f(a + k as f64 * h) * if k % 2 == 1 { 4.0 } else { 2.0 };
            }
            sum * h / 3.0
        };
        let mut table = Vec::with_capacity(n + 1);
        table.push(2.0 / 15.0);
        // The first cell in `t = v²`: the integrand behaves as `v⁴` at 0.
        let mut acc = simpson(&|v| g(v * v) * 2.0 * v, 0.0, TABLE_DU.sqrt(), 2000);
        table.push(acc / TABLE_DU.powf(2.5));
        for i in 1..n {
            let base = i as f64 * TABLE_DU;
            acc += simpson(&g, base, base + TABLE_DU, 200);
            table.push(acc / (base + TABLE_DU).powf(2.5));
        }
        table
    })
}

/// `artanh(s_c)/s_c` with `s_c = √(1 − y_c)`, `0 < y_c < 1`: the largest
/// `artanh(√(1 − y)) / √(1 − y)` on `y >= y_c`.
fn majorant(y_c: f64) -> f64 {
    kramers_log(y_c) / (1.0 - y_c).sqrt()
}

/// A sampled bremsstrahlung photon: its energy and its direction of flight.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BremsPhotonSample {
    /// Photon energy, eV, in `[cutoff, t)`.
    pub energy_ev: f64,
    /// Direction of flight, a unit vector.
    pub direction: V3,
}

/// The bremsstrahlung channel of one material: the [`KramersBrems`] spectrum
/// summed over its elements, and the sampler of the photon.
///
/// In the Born spectrum every element has the same shape in `y = k/T` (the
/// cross sections differ only by `Z²`), so the material's rate is `Σ nᵢ Zᵢ²`
/// times one function of `T`, and a sampled photon energy needs no element.
/// With the Elwert factor the majorant is still element-independent, and the
/// element is drawn (by `nᵢ Zᵢ²`) to accept or reject the event.
#[derive(Debug, Clone, PartialEq)]
pub struct BremsSampler {
    model: KramersBrems,
    /// `Σ nᵢ Zᵢ²` over the elements, m⁻³.
    z2_density: f64,
    /// `(nᵢ Zᵢ², Zᵢ)` per element.
    elements: Vec<(f64, u8)>,
}

impl BremsSampler {
    /// The channel of a material whose elements are `(number density in
    /// m⁻³, Z)`.
    pub fn new(model: KramersBrems, elements: &[(f64, u8)]) -> Result<Self, BremsError> {
        let elements: Vec<(f64, u8)> = elements
            .iter()
            .map(|&(n, z)| (n * f64::from(z).powi(2), z))
            .collect();
        let z2_density = elements.iter().map(|e| e.0).sum::<f64>();
        if z2_density.is_finite() && z2_density > 0.0 {
            Ok(Self {
                model,
                z2_density,
                elements,
            })
        } else {
            Err(BremsError::NoElements)
        }
    }

    /// The spectrum and its cutoff.
    pub fn model(&self) -> &KramersBrems {
        &self.model
    }

    /// Inverse mean free path for generating a photon above the cutoff, 1/m
    /// (0 at or below the cutoff energy, where nothing is generated). With
    /// the Elwert factor it is the rate of the majorant, which includes the
    /// null collisions [`Self::sample`] rejects.
    pub fn rate_per_m(&self, t_ev: f64) -> f64 {
        if !(t_ev.is_finite() && t_ev > self.model.cutoff_ev) {
            return 0.0;
        }
        let u = (t_ev / self.model.cutoff_ev).ln();
        let shape = if self.model.elwert {
            majorant(self.model.cutoff_ev / t_ev) * u
        } else {
            shape_integral(u)
        };
        KRAMERS_M2_EV * shape / t_ev * self.z2_density
    }

    /// A photon of an electron of kinetic energy `t_ev` flying along
    /// `direction`: its energy from the spectrum on `[cutoff, t)` (inverse CDF
    /// in `ln y`, rejection on the log factor) and its direction from the
    /// dipole pattern about `direction`. `None` at or below the cutoff, and,
    /// with the Elwert factor, for a null collision.
    ///
    /// The polar cosine is the exact inverse CDF of `(1 + μ²)/2`:
    /// `μ³ + 3μ = 8U − 4`, i.e. `μ = 2 sinh(asinh(4U − 2)/3)`; the azimuth is
    /// uniform.
    pub fn sample<R: Rng + ?Sized>(
        &self,
        rng: &mut R,
        t_ev: f64,
        direction: V3,
    ) -> Option<BremsPhotonSample> {
        let cutoff = self.model.cutoff_ev;
        if !(t_ev.is_finite() && t_ev > cutoff) {
            return None;
        }
        let y = if self.model.elwert {
            let mut x = uniform(rng) * self.z2_density;
            let mut z = 0;
            for &(weight, element) in &self.elements {
                z = element;
                if x < weight {
                    break;
                }
                x -= weight;
            }
            let y = (uniform(rng) * (cutoff / t_ev).ln()).exp();
            if uniform(rng) * majorant(cutoff / t_ev) > elwert_log(z, t_ev, y) {
                return None;
            }
            y
        } else {
            let log_max = kramers_log(cutoff / t_ev);
            loop {
                let y = (uniform(rng) * (cutoff / t_ev).ln()).exp();
                if uniform(rng) * log_max <= kramers_log(y) {
                    break y;
                }
            }
        };
        let mu = 2.0 * ((4.0 * uniform(rng) - 2.0).asinh() / 3.0).sinh();
        let phi = std::f64::consts::TAU * uniform(rng);
        Some(BremsPhotonSample {
            // Two zero draws can accept y = 1, and roundoff can move the
            // product below the cutoff. Keep the sample in [cutoff, t_ev).
            energy_ev: (y * t_ev).clamp(cutoff, t_ev.next_down()),
            direction: rotate(direction, mu.clamp(-1.0, 1.0), phi),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Draws<'a>(&'a [u64]);

    impl rand_core::TryRng for Draws<'_> {
        type Error = std::convert::Infallible;

        fn try_next_u32(&mut self) -> Result<u32, Self::Error> {
            unreachable!("uniform draws use u64 words")
        }

        fn try_next_u64(&mut self) -> Result<u64, Self::Error> {
            let (&word, remaining) = self.0.split_first().expect("unexpected uniform draw");
            self.0 = remaining;
            Ok(word)
        }

        fn try_fill_bytes(&mut self, _: &mut [u8]) -> Result<(), Self::Error> {
            unreachable!("uniform draws use u64 words")
        }
    }

    #[test]
    fn rejects_a_bad_cutoff() {
        assert!(KramersBrems::new(0.0).is_err());
        assert!(KramersBrems::new(-1.0).is_err());
        assert!(KramersBrems::new(f64::NAN).is_err());
        assert!(KramersBrems::new(f64::INFINITY).is_err());
        assert_eq!(KramersBrems::new(1000.0).unwrap().cutoff_ev(), 1000.0);
        assert!(BremsSampler::new(KramersBrems::new(1.0).unwrap(), &[]).is_err());
    }

    #[test]
    fn absolute_scale_is_the_kramers_cross_section() {
        // (16/3) alpha Z^2 r_e^2 mc^2 in barns·eV for Z = 13, from CODATA
        // 2018 values typed here independently of `crate::constants`.
        let alpha = 7.297_352_569_3e-3;
        let r_e_m = 2.817_940_326_2e-15;
        let mc2_ev = 510_998.95;
        let expected = (16.0 / 3.0) * alpha * 169.0 * r_e_m * r_e_m * mc2_ev / BARN_M2;
        let m = KramersBrems::new(1000.0).unwrap();
        assert!((m.energy_cross_section(13) / expected - 1.0).abs() < 1e-7);
        let at_half = expected / (2.5e4 * 1.25e4) * (1.0 + 2.0_f64.sqrt()).ln();
        assert!((m.differential_cross_section(13, 2.5e4, 1.25e4) / at_half - 1.0).abs() < 1e-7);
    }

    #[test]
    fn soft_limit_is_the_classical_spectrum() {
        let m = KramersBrems::new(1.0).unwrap();
        for y in [1e-4, 1e-8, 1e-12] {
            let (t, k) = (1.0e5, 1.0e5 * y);
            let born = m.differential_cross_section(13, t, k);
            let classical = KRAMERS_M2_EV / BARN_M2 * 169.0 / (t * k) * 0.5 * (4.0 / y).ln();
            assert!((born / classical - 1.0).abs() < 1e-5, "y = {y}");
        }
        assert_eq!(m.differential_cross_section(13, 1.0e5, 1.0e5), 0.0);
        assert_eq!(m.differential_cross_section(13, 1.0e5, 0.0), 0.0);
    }

    #[test]
    fn first_moment_is_independent_of_the_electron_energy() {
        let m = KramersBrems::new(1.0).unwrap();
        for z in [1u8, 13, 74] {
            for t in [1.0e3, 2.5e4, 1.0e6] {
                let moment: f64 = simpson(
                    |y| y * t * t * m.differential_cross_section(z, t, y * t),
                    1e-9,
                    1.0,
                    100_000,
                );
                let expected = m.energy_cross_section(z);
                assert!(
                    (moment / expected - 1.0).abs() < 1e-4,
                    "Z = {z}, T = {t}: {moment} vs {expected}"
                );
            }
        }
    }

    #[test]
    fn total_cross_section_matches_the_integrated_spectrum() {
        let m = KramersBrems::new(1000.0).unwrap();
        let energies: [f64; 9] = [
            1_000.5, 1_050.0, 1_100.0, 2_000.0, 10_000.0, 5.0e4, 1.0e6, 1.0e9, 1.0e14,
        ];
        for t in energies {
            let u = (t / 1000.0).ln();
            let shape = simpson(
                |w| kramers_log((-w).exp()),
                0.0,
                u.min(LN_RATIO_MAX),
                20_000,
            );
            let tail = if u > LN_RATIO_MAX {
                0.25 * (u * u - LN_RATIO_MAX * LN_RATIO_MAX) + 0.5 * LN_4 * (u - LN_RATIO_MAX)
            } else {
                0.0
            };
            let direct = KRAMERS_M2_EV / BARN_M2 * 169.0 / t * (shape + tail);
            let table = m.total_cross_section(13, t);
            assert!(
                (table / direct - 1.0).abs() < 1e-4,
                "T = {t}: {table} vs {direct}"
            );
        }
        assert_eq!(m.total_cross_section(13, 1000.0), 0.0);
        assert_eq!(m.total_cross_section(13, 500.0), 0.0);
    }

    #[test]
    fn rate_sums_the_elements() {
        let m = KramersBrems::new(1000.0).unwrap();
        let mix = BremsSampler::new(m, &[(1.0e28, 13), (2.0e28, 8)]).unwrap();
        let al = BremsSampler::new(m, &[(1.0e28, 13)]).unwrap();
        let t = 2.0e4;
        let expected = al.rate_per_m(t) + 2.0e28 * m.total_cross_section(8, t) * BARN_M2;
        assert!((mix.rate_per_m(t) / expected - 1.0).abs() < 1e-12);
        assert_eq!(mix.rate_per_m(1000.0), 0.0);
        assert_eq!(mix.rate_per_m(10.0), 0.0);
        assert!(mix
            .sample(&mut crate::rng::stream(1, 1), 1000.0, [1.0, 0.0, 0.0])
            .is_none());
    }

    #[test]
    fn a_zero_draw_keeps_the_sample_below_the_electron_energy() {
        // Both the proposal and its rejection draw can be exactly zero.
        let model = KramersBrems::new(1000.0).unwrap();
        let sampler = BremsSampler::new(model, &[(1.0e28, 13)]).unwrap();
        for t in [model.cutoff_ev().next_up(), 25_000.0] {
            let photon = sampler
                .sample(&mut Draws(&[0; 4]), t, [1.0, 0.0, 0.0])
                .unwrap();
            assert!((model.cutoff_ev()..t).contains(&photon.energy_ev));
        }
    }

    #[test]
    fn sampler_reproduces_the_spectrum() {
        let m = KramersBrems::new(1000.0).unwrap();
        let s = BremsSampler::new(m, &[(1.0e28, 13)]).unwrap();
        let mut rng = crate::rng::stream(7, 1);
        let t = 2.5e4;
        let y_c = 1000.0 / t;
        let n = 200_000u64;
        let (mut sum_y, mut sum_inv_y, mut sum_mu2) = (0.0, 0.0, 0.0);
        for _ in 0..n {
            let p = s.sample(&mut rng, t, [1.0, 0.0, 0.0]).unwrap();
            assert!(p.energy_ev >= 1000.0 && p.energy_ev < t);
            assert!(
                (p.direction[0] * p.direction[0]
                    + p.direction[1] * p.direction[1]
                    + p.direction[2] * p.direction[2]
                    - 1.0)
                    .abs()
                    < 1e-12
            );
            let y = p.energy_ev / t;
            sum_y += y;
            sum_inv_y += 1.0 / y;
            sum_mu2 += p.direction[0] * p.direction[0];
        }
        let f = shape_integral((1.0 / y_c).ln());
        let moment =
            |power: i32| simpson(|y| kramers_log(y) * y.powi(power), y_c, 1.0, 100_000) / f;
        for (value, mean, second) in [
            (sum_y, moment(0), moment(1)),
            (sum_inv_y, moment(-2), moment(-3)),
        ] {
            let sigma = ((second - mean * mean) / n as f64).sqrt();
            assert!(
                (value / n as f64 - mean).abs() < 5.0 * sigma,
                "{} vs {mean} (sigma {sigma})",
                value / n as f64
            );
        }
        let sigma_mu2 = ((9.0 / 35.0 - 0.4 * 0.4) / n as f64).sqrt();
        assert!(
            (sum_mu2 / n as f64 - 0.4).abs() < 5.0 * sigma_mu2,
            "{} vs 0.4",
            sum_mu2 / n as f64
        );
    }

    #[test]
    fn a_tiny_cutoff_stays_finite() {
        let b = KramersBrems::new(1.0e-12).unwrap();
        let d = b.differential_cross_section(14, 2.5e4, 1.0e-12);
        let t = b.total_cross_section(14, 2.5e4);
        assert!(d.is_finite() && d > 0.0, "{d}");
        assert!(t.is_finite() && t > 0.0, "{t}");
    }

    #[test]
    fn elwert_factor_lies_in_its_bound_and_is_finite_at_the_tip() {
        for z in [1u8, 13, 74] {
            for t in [2.0e3, 1.0e4, 5.0e4] {
                for y in [1e-8, 0.1, 0.5, 0.9, 0.999_999] {
                    let f = elwert_log(z, t, y) / kramers_log(y);
                    let s = (1.0f64 - y).sqrt();
                    assert!(
                        f >= 1.0 - 1e-12 && f <= (1.0 + 1e-12) / s,
                        "{z} {t} {y}: {f}"
                    );
                }
                let (tip, near) = (elwert_log(z, t, 1.0), elwert_log(z, t, 1.0 - 1e-10));
                assert!((near / tip - 1.0).abs() < 1e-3, "{tip} vs {near}");
            }
        }
        // By hand for Al at 10 keV, k = 5 keV: eta = Z sqrt(Ry/E).
        let born = KramersBrems::new(1000.0).unwrap();
        let eta = |e: f64| 13.0 * (13.605_693 / e).sqrt();
        let (a, b) = (eta(1.0e4), eta(5.0e3));
        let tau = std::f64::consts::TAU;
        let f = b / a * (1.0 - (-tau * a).exp()) / (1.0 - (-tau * b).exp());
        let got = born
            .with_elwert()
            .differential_cross_section(13, 1.0e4, 5.0e3)
            / born.differential_cross_section(13, 1.0e4, 5.0e3);
        assert!((got / f - 1.0).abs() < 1e-6, "{got} vs {f}");
    }

    #[test]
    fn elwert_draw_order_for_null_collision_and_emission() {
        const QUARTER: u64 = 1 << 62;
        const HALF: u64 = 1 << 63;
        let cutoff = 1000.0;
        let t = 25_000.0;
        let model = KramersBrems::new(cutoff).unwrap().with_elwert();
        // Equal n Z² weights. For the energy proposed by QUARTER, the
        // acceptance probability is below 1/2 for H and above 1/2 for W.
        let sampler = BremsSampler::new(model, &[(74.0_f64.powi(2), 1), (1.0, 74)]).unwrap();
        let beam = [0.0, 0.0, 1.0];

        let mut rejected = Draws(&[QUARTER, QUARTER, HALF]);
        assert!(sampler.sample(&mut rejected, t, beam).is_none());
        assert!(rejected.0.is_empty());

        let mut accepted = Draws(&[3 * QUARTER, QUARTER, HALF, HALF, QUARTER]);
        let photon = sampler.sample(&mut accepted, t, beam).unwrap();
        assert!(accepted.0.is_empty());
        let expected_ev = t * (cutoff / t).sqrt().sqrt();
        assert!((photon.energy_ev / expected_ev - 1.0).abs() < 1e-12);
        for (component, expected) in photon.direction.into_iter().zip([0.0, 1.0, 0.0]) {
            assert!((component - expected).abs() < 1e-12);
        }
    }

    #[test]
    fn elwert_sampler_reproduces_rate_and_spectrum() {
        let m = KramersBrems::new(1000.0).unwrap().with_elwert();
        // Two elements, so the element draw is exercised.
        let elements = [(1.0e28, 13u8), (1.0e27, 74u8)];
        let s = BremsSampler::new(m, &elements).unwrap();
        let mut rng = crate::rng::stream(11, 1);
        let t = 2.5e4;
        let n = 400_000u64;
        let (mut kept, mut sum_k) = (0u64, 0.0);
        for _ in 0..n {
            if let Some(p) = s.sample(&mut rng, t, [1.0, 0.0, 0.0]) {
                assert!(p.energy_ev >= 1000.0 && p.energy_ev < t);
                kept += 1;
                sum_k += p.energy_ev;
            }
        }
        // The accepted rate is the integrated spectrum.
        let rate: f64 = elements
            .iter()
            .map(|&(d, z)| d * m.total_cross_section(z, t) * BARN_M2)
            .sum();
        let p = rate / s.rate_per_m(t);
        let fraction = kept as f64 / n as f64;
        let sigma = (p * (1.0 - p) / n as f64).sqrt();
        assert!((fraction - p).abs() < 5.0 * sigma, "{fraction} vs {p}");
        // And the mean photon energy is that of the spectrum.
        let moment = |power: i32| {
            elements
                .iter()
                .map(|&(d, z)| {
                    d * simpson(
                        |k| k.powi(power) * m.differential_cross_section(z, t, k.min(t - 1e-6)),
                        1000.0,
                        t,
                        200_000,
                    )
                })
                .sum::<f64>()
        };
        let norm = moment(0);
        let (mean, second) = (moment(1) / norm, moment(2) / norm);
        let sigma = ((second - mean * mean) / kept as f64).sqrt();
        let got = sum_k / kept as f64;
        assert!((got - mean).abs() < 5.0 * sigma, "{got} vs {mean}");
        let just_above = s.rate_per_m(1000.0_f64.next_up());
        assert!(just_above.is_finite() && just_above > 0.0);
    }
}
