//! Setup-time data of the engine: the validation of the inputs and the
//! per-species, per-material and per-pair tables precomputed once by
//! [`Setup::build`], the energy-dependent `p_max` grid, the straggling
//! accumulator of a flight and the hoisted straggling variance.
//!
//! A private submodule of `ion::bca`: nothing here is part of the public API.

use std::f64::consts::PI;

use crate::geometry::Geometry;
use crate::ion::potential::Potential;
use crate::ion::scattering::ScatteringTable;
use crate::ion::stopping::bethe::EffectiveCharge;
use crate::ion::stopping::mix::EquipartitionMix;
use crate::ion::stopping::straggling::{variance_per_atom, StragglingModel};
use crate::ion::stopping::{ElectronicStopping, Ion, StoppingError, ValidityRange};
use crate::units::J_PER_EV;

use super::{
    kinematics, BcaConfig, BcaError, Beam, ElectronicLoss, MeanFreePath, MAX_WEAK_COLLISIONS,
};

#[derive(Debug, Clone)]
pub(super) struct SpeciesData {
    pub(super) ion: Ion,
    pub(super) cutoff_ev: f64,
    /// `E_s` used when the exit material does not contain the element: that
    /// of the first material that does (the primary's own binding for the
    /// beam).
    pub(super) barrier_default_ev: f64,
}

#[derive(Debug, Clone, Copy)]
pub(super) struct PairData {
    /// Screening length, m.
    pub(super) a: f64,
    /// Reduced energy per eV of lab energy.
    pub(super) eps_per_ev: f64,
    pub(super) gamma: f64,
    /// M1 / M2.
    pub(super) mu: f64,
}

#[derive(Debug, Clone)]
pub(super) struct ElemData {
    pub(super) z: u8,
    pub(super) species: usize,
    pub(super) fraction: f64,
    pub(super) e_d_ev: f64,
    pub(super) e_b_ev: f64,
}

#[derive(Debug, Clone)]
pub(super) struct LayerData {
    /// Atom density, m^-3.
    pub(super) n: f64,
    /// Constant flight length N^(-1/3), m.
    pub(super) ell: f64,
    /// Constant-convention p_max, m.
    pub(super) p_const: f64,
    pub(super) elems: Vec<ElemData>,
    /// Per projectile species: `c` with `Σ_j x_j S_j(E) = c sqrt(E)` over the
    /// layer's elements for the configured nonlocal model, if every element's
    /// stopping has that form (see
    /// [`ElectronicStopping::sqrt_energy_coefficient`]). The fractional
    /// powers in the coefficient depend only on the ion and target, so they
    /// are evaluated here once instead of at every flight.
    pub(super) loss_coef: Vec<Option<f64>>,
    /// Per projectile species: the Bragg-added straggling variance
    /// `Σ_j x_j Ω_j²` over the layer's elements, when it cannot depend on
    /// energy — `StragglingModel::Bohr` with the `EffectiveCharge::Bare`
    /// charge the per-flight site passes (`electronic_nonlocal`; `charge`
    /// ignores its beta argument for `Bare`, and the `Bohr` arm never looks
    /// at beta). `None` otherwise — `BohrRelativistic` carries a real beta²
    /// factor and any non-`Bare` charge is beta-dependent — which keeps
    /// those on the per-flight path. Hoisted beside `loss_coef` for the
    /// same reason: the per-flight Bragg sum is a setup-time constant.
    pub(super) straggle_var: Vec<Option<f64>>,
}

/// `ln beta_max` on a grid uniform in `ln eps`, for the energy-dependent
/// free path.
#[derive(Debug, Clone)]
pub(super) struct BetaMaxGrid {
    ln_eps0: f64,
    d: f64,
    ln_beta: Vec<f64>,
}

impl BetaMaxGrid {
    const PER_DECADE: f64 = 16.0;

    pub(super) fn build(table: &ScatteringTable, theta_min: f64) -> Self {
        let spec = table.spec();
        let d = std::f64::consts::LN_10 / Self::PER_DECADE;
        let ln_eps0 = spec.eps_min.ln();
        let n = ((spec.eps_max.ln() - ln_eps0) / d).ceil() as usize + 1;
        let (lb0, lb1) = (spec.beta_min.ln(), spec.beta_max.ln());
        let ln_beta = (0..n)
            .map(|i| {
                let eps = (ln_eps0 + i as f64 * d).exp().min(spec.eps_max);
                let th = |lb: f64| table.theta(eps, lb.exp()).unwrap_or(0.0);
                if th(lb1) >= theta_min {
                    return lb1;
                }
                // theta decreases with beta; bisect in ln beta.
                let (mut lo, mut hi) = (lb0, lb1);
                for _ in 0..60 {
                    let mid = 0.5 * (lo + hi);
                    if th(mid) >= theta_min {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                0.5 * (lo + hi)
            })
            .collect();
        Self {
            ln_eps0,
            d,
            ln_beta,
        }
    }

    /// `beta_max(eps)`, linear in `ln eps`, clamped at the grid ends.
    pub(super) fn beta(&self, eps: f64) -> f64 {
        let f = ((eps.ln() - self.ln_eps0) / self.d).max(0.0);
        let last = self.ln_beta.len() - 1;
        let i = (f.floor() as usize).min(last.saturating_sub(1));
        let t = (f - i as f64).min(1.0);
        let j = (i + 1).min(last);
        ((1.0 - t) * self.ln_beta[i] + t * self.ln_beta[j]).exp()
    }
}

/// One particle's pending straggling segment: the mean nonlocal loss and the
/// Bohr variance accumulated since the last deviation was drawn
/// (`ion::stopping::straggling` module docs). Empty after every close.
#[derive(Default)]
pub(super) struct StraggleSegment {
    /// Mean nonlocal loss taken along the segment so far, eV.
    pub(super) mu: f64,
    /// Accumulated Bohr variance along the segment so far, eV².
    pub(super) sigma2: f64,
}

impl StraggleSegment {
    pub(super) fn is_empty(&self) -> bool {
        self.mu == 0.0 && self.sigma2 == 0.0
    }
}

/// A segment closes (and its one deviation is drawn) once the accumulated
/// mean loss reaches [`STRAGGLE_SEGMENT_K`] standard deviations. Bohr's
/// Gaussian describes a many-collision loss, so the draw is deferred until
/// the Gaussian sits `k` sigmas above zero and the `[0, E']` safety clamp is
/// essentially inactive: the probability of a standard normal draw below
/// `-k` is `Phi(-k)`, about 3.2e-5 at `k = 4` (Abramowitz & Stegun 26.2.17,
/// first term of the erfc asymptotic). Both accumulators grow linearly with
/// path length, so the criterion is reached after about
/// `(k sigma_1 / mu_1)^2` flights of one material.
pub(super) const STRAGGLE_SEGMENT_K: f64 = 4.0;

/// The nonlocal half of [`EquipartitionMix`] as an [`ElectronicStopping`]
/// model, so the Bragg sum can be reused.
pub(super) struct MixNonLocal(pub(super) EquipartitionMix);

impl ElectronicStopping for MixNonLocal {
    fn name(&self) -> &'static str {
        "equipartition-ls-or-nonlocal"
    }
    fn stopping(&self, ion: &Ion, target_z: u8, energy_ev: f64) -> Result<f64, StoppingError> {
        self.0.nonlocal_stopping(ion, target_z, energy_ev)
    }
    fn validity(&self, ion: &Ion) -> ValidityRange {
        self.0.validity(ion)
    }
    fn sqrt_energy_coefficient(&self, ion: &Ion, target_z: u8) -> Option<f64> {
        self.0.nonlocal_sqrt_energy_coefficient(ion, target_z)
    }
}

/// Bragg-added straggling variance `Σ_j x_j Ω_j²` over a layer's elements,
/// hoisted beside `loss_coef` when the variance cannot depend on energy
/// ([`StragglingModel::Bohr`] with [`EffectiveCharge::Bare`], the charge the
/// per-flight site passes). Sums over `elems` in order — the same order and
/// the same `z` and `fraction` values `variance_per_atom_material` sums
/// over — so the result is bit-identical to the per-flight call it replaces,
/// which is what keeps the determinism-across-thread-counts invariant.
fn hoisted_variance(
    elems: &[ElemData],
    ion: &Ion,
    charge: EffectiveCharge,
) -> Result<f64, StoppingError> {
    let mut sum = 0.0;
    // Same order as the Bragg sum.
    for e in elems {
        // The energy argument is arbitrary: for Bohr + Bare the variance of
        // `variance_per_atom` does not depend on it, so any finite positive
        // energy passes `check_energy` and yields identical bits.
        sum += e.fraction * variance_per_atom(StragglingModel::Bohr, charge, ion, e.z, 1.0)?;
    }
    Ok(sum)
}

fn finite_nonneg(v: f64) -> bool {
    v.is_finite() && v >= 0.0
}

/// What [`Setup::build`] returns: the entry point and region, and the
/// per-species, per-material and per-pair tables the engine holds.
pub(super) struct Setup {
    pub(super) entry_pos: [f64; 3],
    pub(super) entry_region: usize,
    pub(super) mix: MixNonLocal,
    /// Species 0 is the beam, then the target elements in order of first
    /// appearance in the target.
    pub(super) species: Vec<SpeciesData>,
    /// Per-material data (indexed by material index, not region).
    pub(super) layers: Vec<LayerData>,
    /// Surface barrier `E_s` by `material * n_species + species`.
    pub(super) barriers: Vec<f64>,
    /// `pairs[projectile species * n_species + target species]`.
    pub(super) pairs: Vec<PairData>,
    /// The energy-dependent free path's grid; `None` for the constant path.
    pub(super) beta_max: Option<BetaMaxGrid>,
}

impl Setup {
    /// Validate the inputs and precompute the tables: what
    /// [`Bca::new`](super::Bca::new) does before the engine's own fields are
    /// assembled (its docs list the validation rules). Every failure is a
    /// setup error, so a run never fails half way for a bad input.
    pub(super) fn build(
        beam: &Beam,
        geometry: &dyn Geometry,
        config: &BcaConfig,
        stopping: &(dyn ElectronicStopping + Sync),
        table: &ScatteringTable,
    ) -> Result<Self, BcaError> {
        if !(beam.energy_ev.is_finite() && beam.energy_ev > 0.0) {
            return Err(BcaError::InvalidBeam(format!(
                "energy {} eV must be finite and positive",
                beam.energy_ev
            )));
        }
        if !(beam.polar_rad >= 0.0 && beam.polar_rad < 0.5 * PI) {
            return Err(BcaError::InvalidBeam(format!(
                "polar angle {} rad must be in [0, pi/2)",
                beam.polar_rad
            )));
        }
        if !beam.azimuth_rad.is_finite() {
            return Err(BcaError::InvalidBeam("azimuth must be finite".into()));
        }
        for (name, v) in [
            ("primary_cutoff_ev", config.primary_cutoff_ev),
            ("recoil_cutoff_ev", config.recoil_cutoff_ev),
        ] {
            if !(v.is_finite() && v > 0.0) {
                return Err(BcaError::InvalidConfig(format!(
                    "{name} = {v} must be finite and positive"
                )));
            }
        }
        if !finite_nonneg(config.primary_surface_binding_ev) {
            return Err(BcaError::InvalidConfig(format!(
                "primary_surface_binding_ev = {} must be finite and non-negative",
                config.primary_surface_binding_ev
            )));
        }
        if let MeanFreePath::EnergyDependent { min_cm_angle_rad } = config.mean_free_path {
            if !(min_cm_angle_rad > 0.0 && min_cm_angle_rad < PI) {
                return Err(BcaError::InvalidConfig(format!(
                    "min_cm_angle_rad = {min_cm_angle_rad} must be in (0, pi)"
                )));
            }
            if config.weak_collisions > 0 {
                return Err(BcaError::InvalidConfig(
                    "weak_collisions requires the constant free path".into(),
                ));
            }
        }
        if config.weak_collisions > MAX_WEAK_COLLISIONS {
            return Err(BcaError::InvalidConfig(format!(
                "weak_collisions = {} must be at most {MAX_WEAK_COLLISIONS}",
                config.weak_collisions
            )));
        }
        let n_materials = geometry.n_materials();
        for layer in 0..n_materials {
            if let Some(&(z, kind)) = geometry.material(layer).unset_energies().first() {
                return Err(BcaError::EnergyNotSet { layer, z, kind });
            }
        }
        let entry_pos = geometry.entry_point();
        let entry_region = geometry.locate(entry_pos).ok_or_else(|| {
            BcaError::InvalidBeam(format!("entry point {entry_pos:?} is outside the target"))
        })?;

        // Species: the beam, then target elements in order of appearance.
        let mut species = vec![SpeciesData {
            ion: beam.ion,
            cutoff_ev: config.primary_cutoff_ev,
            barrier_default_ev: config.primary_surface_binding_ev,
        }];
        let mut species_z: Vec<u8> = vec![0];
        let mut layers = Vec::with_capacity(n_materials);
        for mi in 0..n_materials {
            let m = geometry.material(mi);
            let n = m.atom_number_density();
            let mut elems = Vec::with_capacity(m.components().len());
            for c in m.components() {
                let z = c.z();
                let s = match species_z.iter().skip(1).position(|&q| q == z) {
                    Some(i) => i + 1,
                    None => {
                        let e_s = m.surface_binding_energy_ev(z).expect("validated");
                        species.push(SpeciesData {
                            ion: Ion::new(z).expect("element in table"),
                            cutoff_ev: config.recoil_cutoff_ev,
                            barrier_default_ev: e_s,
                        });
                        species_z.push(z);
                        species.len() - 1
                    }
                };
                elems.push(ElemData {
                    z,
                    species: s,
                    fraction: c.atom_fraction(),
                    e_d_ev: m.displacement_energy_ev(z).expect("validated"),
                    e_b_ev: m.lattice_binding_energy_ev(z).expect("validated"),
                });
            }
            layers.push(LayerData {
                n,
                ell: n.powf(-1.0 / 3.0),
                p_const: 1.0 / (PI * n.powf(2.0 / 3.0)).sqrt(),
                elems,
                loss_coef: Vec::new(),
                straggle_var: Vec::new(),
            });
        }
        let mix = MixNonLocal(EquipartitionMix::new());
        {
            let model: &dyn ElectronicStopping = match config.electronic {
                ElectronicLoss::NonLocal => stopping,
                ElectronicLoss::EquipartitionLsOr => &mix,
            };
            for lay in &mut layers {
                lay.loss_coef = species
                    .iter()
                    .map(|sp| {
                        // Same order as the Bragg sum.
                        let mut sum = 0.0;
                        for e in &lay.elems {
                            sum += e.fraction * model.sqrt_energy_coefficient(&sp.ion, e.z)?;
                        }
                        Some(sum)
                    })
                    .collect();
            }
        }
        // Hoist the straggling variance beside `loss_coef` when it cannot
        // depend on energy. The per-flight site (`electronic_nonlocal`)
        // passes `EffectiveCharge::Bare`, for which `charge` ignores its
        // beta argument; with `StragglingModel::Bohr` the returned variance
        // is then energy-independent, so the Bragg-added value is a
        // per-layer constant and the per-flight `components()` loop the
        // sampling would otherwise pay disappears. `BohrRelativistic`
        // carries a real beta^2 factor and a non-`Bare` charge is
        // beta-dependent; the gate names both conditions rather than
        // assuming them, so if a configurable charge or model ever reaches
        // the per-flight site the hoist re-gates on the configured value
        // instead of silently freezing one that varies.
        let straggle_charge = EffectiveCharge::Bare;
        let straggle_hoist = matches!(config.straggling, Some(StragglingModel::Bohr))
            && straggle_charge == EffectiveCharge::Bare;
        for lay in &mut layers {
            lay.straggle_var = if straggle_hoist {
                species
                    .iter()
                    .map(|sp| {
                        // A target-table failure surfaces here, at
                        // construction, instead of collapsing into `None`
                        // and hiding until the first flight.
                        hoisted_variance(&lay.elems, &sp.ion, straggle_charge)
                            .map_err(|e| {
                                BcaError::InvalidConfig(format!(
                                    "straggling variance precompute: {e}"
                                ))
                            })
                            .map(Some)
                    })
                    .collect::<Result<Vec<_>, _>>()?
            } else {
                vec![None; species.len()]
            };
        }
        // Surface barriers by exit material; the beam always uses its own.
        let mut barriers = Vec::with_capacity(n_materials * species.len());
        for mi in 0..n_materials {
            let m = geometry.material(mi);
            for (si, &z) in species_z.iter().enumerate() {
                barriers.push(if si == 0 {
                    species[0].barrier_default_ev
                } else {
                    m.surface_binding_energy_ev(z)
                        .unwrap_or(species[si].barrier_default_ev)
                });
            }
        }

        let tp = table.potential();
        let ns = species.len();
        let mut pairs = Vec::with_capacity(ns * ns);
        for p in &species {
            for t in &species {
                let (z1, z2) = (f64::from(p.ion.z()), f64::from(t.ion.z()));
                let (m1, m2) = (p.ion.mass_amu(), t.ion.mass_amu());
                let pot = Potential::new(tp.screening, z1, z2).with_length(tp.length);
                pairs.push(PairData {
                    a: pot.screening_length(),
                    eps_per_ev: pot.reduced_energy(Potential::cm_energy(J_PER_EV, m1, m2)),
                    gamma: kinematics::gamma(m1, m2),
                    mu: m1 / m2,
                });
            }
        }
        let beta_max = match config.mean_free_path {
            MeanFreePath::Constant => None,
            MeanFreePath::EnergyDependent { min_cm_angle_rad } => {
                Some(BetaMaxGrid::build(table, min_cm_angle_rad))
            }
        };
        Ok(Self {
            entry_pos,
            entry_region,
            mix,
            species,
            layers,
            barriers,
            pairs,
            beta_max,
        })
    }
}

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;

    use crate::geometry::Stack;
    use crate::ion::bca::Bca;
    use crate::ion::potential::Screening;
    use crate::ion::scattering::TableSpec;
    use crate::ion::stopping::straggling::variance_per_atom_material;
    use crate::material::Material;

    use super::*;

    fn si() -> Material {
        let mut m = Material::from_atom_fractions(&[(14, 1.0)], None).unwrap();
        m.set_displacement_energy_ev(14, 15.0).unwrap();
        m
    }

    fn small_table() -> ScatteringTable {
        let pot = Potential::new(Screening::ZblUniversal, 14.0, 14.0);
        ScatteringTable::build(
            &pot,
            &TableSpec {
                eps_min: 1e-6,
                eps_max: 1e3,
                beta_min: 1e-5,
                beta_max: 1e2,
                per_decade: 8,
            },
        )
    }

    #[test]
    fn constant_convention_sweeps_one_atom_per_flight() {
        let stack = Stack::semi_infinite(si());
        let table = small_table();
        let ls = crate::ion::stopping::lindhard_scharff::LindhardScharff::new();
        let bca = Bca::new(
            Beam::normal(Ion::new(5).unwrap(), 1e3, 1),
            &stack,
            BcaConfig::new(5.0, 2.0),
            &ls,
            &table,
        )
        .unwrap();
        let l = &bca.layers[0];
        assert!((l.n * PI * l.p_const * l.p_const * l.ell - 1.0).abs() < 1e-14);
    }

    #[test]
    fn beta_max_grid_inverts_the_table() {
        let table = small_table();
        let th = 0.02;
        let g = BetaMaxGrid::build(&table, th);
        for &eps in &[1e-3, 0.1, 10.0, 300.0] {
            let b = g.beta(eps);
            let got = table.theta(eps, b).unwrap();
            assert!((got / th - 1.0).abs() < 0.05, "eps={eps}: {got}");
        }
    }

    #[test]
    fn rejects_bad_setup() {
        let table = small_table();
        let ls = crate::ion::stopping::lindhard_scharff::LindhardScharff::new();
        let si = Stack::semi_infinite(si());
        let ion = Ion::new(5).unwrap();
        let ok = BcaConfig::new(5.0, 2.0);
        let mk = |beam: Beam, cfg: BcaConfig| Bca::new(beam, &si, cfg, &ls, &table).map(|_| ());
        assert!(matches!(
            mk(Beam::normal(ion, 0.0, 1), ok),
            Err(BcaError::InvalidBeam(_))
        ));
        let mut b = Beam::normal(ion, 1e3, 1);
        b.polar_rad = 0.5 * PI;
        assert!(matches!(mk(b, ok), Err(BcaError::InvalidBeam(_))));
        assert!(matches!(
            mk(Beam::normal(ion, 1e3, 1), BcaConfig::new(0.0, 2.0)),
            Err(BcaError::InvalidConfig(_))
        ));
        let mut c = ok;
        c.mean_free_path = MeanFreePath::EnergyDependent {
            min_cm_angle_rad: 0.0,
        };
        assert!(matches!(
            mk(Beam::normal(ion, 1e3, 1), c),
            Err(BcaError::InvalidConfig(_))
        ));
        assert!(mk(Beam::normal(ion, 1e3, 1), ok).is_ok());
        let mut c = ok;
        c.weak_collisions = MAX_WEAK_COLLISIONS;
        assert!(mk(Beam::normal(ion, 1e3, 1), c).is_ok());
        c.weak_collisions = MAX_WEAK_COLLISIONS + 1;
        assert!(matches!(
            mk(Beam::normal(ion, 1e3, 1), c),
            Err(BcaError::InvalidConfig(_))
        ));
        c.weak_collisions = 1;
        c.mean_free_path = MeanFreePath::EnergyDependent {
            min_cm_angle_rad: 0.01,
        };
        assert!(matches!(
            mk(Beam::normal(ion, 1e3, 1), c),
            Err(BcaError::InvalidConfig(_))
        ));
    }

    /// Quartz-like two-element target with unequal atom fractions, so the
    /// Bragg sum has more than one term. A multi-element material has no
    /// tabulated density or surface binding energy, so both are given.
    fn sio2() -> Material {
        let mut m = Material::from_atom_fractions(&[(14, 1.0), (8, 2.0)], Some(2650.0)).unwrap();
        m.set_displacement_energy_ev(14, 15.0).unwrap();
        m.set_displacement_energy_ev(8, 20.0).unwrap();
        m.set_surface_binding_energy_ev(14, 4.7).unwrap();
        m.set_surface_binding_energy_ev(8, 3.0).unwrap();
        m
    }

    fn straggling_bca<'a>(
        model: Option<StragglingModel>,
        stack: &'a Stack,
        table: &'a ScatteringTable,
        stopping: &'a (dyn ElectronicStopping + Sync),
    ) -> Bca<'a> {
        let mut cfg = BcaConfig::new(5.0, 2.0);
        cfg.straggling = model;
        Bca::new(
            Beam::normal(Ion::proton(), 1e6, 1),
            stack,
            cfg,
            stopping,
            table,
        )
        .unwrap()
    }

    #[test]
    fn hoisted_straggling_variance_equals_the_per_flight_bragg_sum() {
        let table = small_table();
        let ls = crate::ion::stopping::lindhard_scharff::LindhardScharff::new();
        for (m, label) in [
            (si(), "single element"),
            (sio2(), "Bragg sum over two elements"),
        ] {
            let stack = Stack::semi_infinite(m);
            let bca = straggling_bca(Some(StragglingModel::Bohr), &stack, &table, &ls);
            // Species 0 is the beam proton; species 1 the first target
            // element as a recoil species. The hoisted entry is per species.
            for (si, ion) in [(0, Ion::proton()), (1, Ion::new(14).unwrap())] {
                let hoisted = bca.layers[0].straggle_var[si]
                    .expect("Bohr + Bare is hoisted, one entry per species");
                let material = bca.geometry.material(0);
                assert_eq!(
                    hoisted,
                    variance_per_atom_material(
                        StragglingModel::Bohr,
                        EffectiveCharge::Bare,
                        &ion,
                        material,
                        5e5,
                    )
                    .unwrap(),
                    "{label}, species {si}"
                );
            }
        }
    }

    #[test]
    fn hoisted_straggling_variance_is_energy_invariant() {
        let table = small_table();
        let ls = crate::ion::stopping::lindhard_scharff::LindhardScharff::new();
        for (m, label) in [(si(), "single element"), (sio2(), "Bragg (SiO2)")] {
            let stack = Stack::semi_infinite(m);
            let bca = straggling_bca(Some(StragglingModel::Bohr), &stack, &table, &ls);
            let hoisted = bca.layers[0].straggle_var[0].unwrap();
            let material = bca.geometry.material(0);
            let ion = Ion::proton();
            for &energy_ev in &[1e3, 1e7] {
                assert_eq!(
                    hoisted,
                    variance_per_atom_material(
                        StragglingModel::Bohr,
                        EffectiveCharge::Bare,
                        &ion,
                        material,
                        energy_ev,
                    )
                    .unwrap(),
                    "{label} at {energy_ev} eV"
                );
            }
        }
    }

    #[test]
    fn bohr_relativistic_is_not_hoisted_and_still_varies_with_energy() {
        let table = small_table();
        let ls = crate::ion::stopping::lindhard_scharff::LindhardScharff::new();
        let m = si();
        let stack = Stack::semi_infinite(m);
        let bca = straggling_bca(Some(StragglingModel::BohrRelativistic), &stack, &table, &ls);
        assert!(
            bca.layers[0].straggle_var.iter().all(|v| v.is_none()),
            "BohrRelativistic carries a real beta^2 dependence and must stay per-flight"
        );
        // The fall-through value it will be evaluated at per flight still
        // varies with energy.
        let material = bca.geometry.material(0);
        let ion = Ion::proton();
        assert_ne!(
            variance_per_atom_material(
                StragglingModel::BohrRelativistic,
                EffectiveCharge::Bare,
                &ion,
                material,
                1e3,
            )
            .unwrap(),
            variance_per_atom_material(
                StragglingModel::BohrRelativistic,
                EffectiveCharge::Bare,
                &ion,
                material,
                1e7,
            )
            .unwrap()
        );
    }

    #[test]
    fn straggling_disabled_is_not_hoisted() {
        let table = small_table();
        let ls = crate::ion::stopping::lindhard_scharff::LindhardScharff::new();
        let m = si();
        let stack = Stack::semi_infinite(m);
        let bca = straggling_bca(None, &stack, &table, &ls);
        assert!(bca.layers[0].straggle_var.iter().all(|v| v.is_none()));
    }
}
