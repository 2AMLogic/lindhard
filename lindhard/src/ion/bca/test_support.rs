//! Fixtures shared by the BCA test modules.

use super::{Bca, BcaConfig, Beam, StragglingModel};
use crate::geometry::Stack;
use crate::ion::potential::{Potential, Screening};
use crate::ion::scattering::{ScatteringTable, TableSpec};
use crate::ion::stopping::{ElectronicStopping, Ion};
use crate::material::Material;

pub(super) fn si() -> Material {
    let mut m = Material::from_atom_fractions(&[(14, 1.0)], None).unwrap();
    m.set_displacement_energy_ev(14, 15.0).unwrap();
    m
}

pub(super) fn small_table() -> ScatteringTable {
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

pub(super) fn straggling_bca<'a>(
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
