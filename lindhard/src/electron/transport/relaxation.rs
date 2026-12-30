//! Single transitions of singly ionised atoms, EPICS2017 MF 28 MT 533.
//! The radiative FTR sum is the fluorescence yield. Select a line in the
//! chosen branch in proportion to its tabulated FTR (ENDF-102 §28.2).
use super::InnerShell;
use crate::rng::uniform;
use rand_core::Rng;

#[path = "eadl2017_relaxation.rs"]
mod eadl;

struct Vacancy {
    binding_ev: f64,
    radiative: &'static [(f64, f64)],
    auger: &'static [(f64, f64)],
}

pub(super) enum Emission {
    Photon(f64),
    Auger(f64),
}

impl Vacancy {
    fn sample(&self, branch: f64, line: f64) -> Emission {
        let fluorescence: f64 = self.radiative.iter().map(|&(_, p)| p).sum();
        if branch < fluorescence {
            Emission::Photon(sample_energy(self.radiative, line))
        } else {
            Emission::Auger(sample_energy(self.auger, line))
        }
    }
}

// FTRs are printed to finite precision. Preserve the radiative sum, assign
// its complement to Auger, and normalize the line weights within each branch.
fn sample_energy(lines: &[(f64, f64)], u: f64) -> f64 {
    let mut draw = u * lines.iter().map(|&(_, p)| p).sum::<f64>();
    for &(energy, probability) in lines {
        if draw < probability {
            return energy;
        }
        draw -= probability;
    }
    lines.last().expect("selected branch has lines").0
}

pub(super) fn sample(shell: InnerShell, rng: &mut impl Rng) -> Option<Emission> {
    let vacancy = eadl::vacancy(shell.z, shell.subshell.designator())?;
    // A caller can supply a different binding table. Use the paired EADL
    // threshold only; the ordinary local vacancy deposit is the fallback.
    (shell.binding_energy_ev == vacancy.binding_ev)
        .then(|| vacancy.sample(uniform(rng), uniform(rng)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn branch_boundary_is_the_eadl_radiative_sum() {
        let al = eadl::vacancy(13, 1).unwrap();
        let yield_k = 0.0123699 + 0.0245528 + 0.0000755854 + 0.000150039;
        assert!(matches!(
            al.sample(yield_k - 1e-12, 0.0),
            Emission::Photon(1487.0)
        ));
        assert!(matches!(
            al.sample(yield_k - 1e-12, 0.9999),
            Emission::Photon(1558.01)
        ));
        assert!(matches!(al.sample(yield_k, 0.0), Emission::Auger(1322.0)));
    }

    #[test]
    fn zero_fluorescence_always_selects_an_allowed_auger_line() {
        let vacancy = Vacancy {
            binding_ev: 80.0,
            radiative: &[],
            auger: &[(10.0, 0.25), (20.0, 0.75)],
        };
        assert!(matches!(vacancy.sample(0.0, 0.0), Emission::Auger(10.0)));
        assert!(matches!(vacancy.sample(0.999, 0.25), Emission::Auger(20.0)));
    }
}
