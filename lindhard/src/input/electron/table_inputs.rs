//! Resolved inputs that determine the contents of an electron cross-section table.

use super::{ResolvedElectron, ResolvedElectronMaterial};
use crate::electron::data::SamplingAxis;
use crate::electron::elastic::table::{default_probability_grid, DEFAULT_REFINE_TOLERANCE};
use crate::electron::inelastic::PennAlgorithm;
use serde::Serialize;

/// The two tables of a material.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum TableKind {
    /// The elastic (polar-angle) table.
    Elastic,
    /// The inelastic (energy-loss) table.
    Inelastic,
}

impl TableKind {
    /// The stable label (also the file-name prefix).
    pub fn label(self) -> &'static str {
        match self {
            Self::Elastic => "elastic",
            Self::Inelastic => "inelastic",
        }
    }

    /// Quantity sampled by this table.
    pub fn axis(self) -> SamplingAxis {
        match self {
            Self::Elastic => SamplingAxis::ElasticPolarAngle,
            Self::Inelastic => SamplingAxis::InelasticEnergyLoss,
        }
    }
}

#[derive(Debug, Serialize)]
struct ElasticKey {
    /// `electron.elastic.model`.
    model: &'static str,
    potential: &'static str,
    /// `Debug` of the resolved elastic choice: potential, exchange flag and
    /// every per-element correlation-polarization input.
    choice: String,
    corrections: String,
    /// The starting probability grid and the refinement tolerance of
    /// `combine` (the stored grid is the refined one).
    probability: Vec<f64>,
    refine_tolerance: f64,
}

#[derive(Debug, Serialize)]
struct InelasticKey {
    algorithm: &'static str,
    fermi_energy_ev: f64,
    optical_elf_sha256: String,
    optical_elf_provenance: String,
    /// `Debug` of the material's band parameters (`None` without a band).
    band: String,
    /// `Debug` of the material's resolved
    /// [`crate::electron::inelastic::MerminFitOptions`] with
    /// `mermin-melf`; `null` with the other models, which do not fit.
    mermin_fit: Option<String>,
    /// `Debug` of the table's rate refinement
    /// ([`super::assemble::rate_refinement`]; `null` without one): its
    /// window, tolerance and row bound. The rows it adds are a deterministic
    /// function of these, the model and the grid.
    rate_refinement: Option<String>,
}

/// All resolved inputs that identify one built table, in serialization order.
#[derive(Debug, Serialize)]
pub struct TableInputs<'a> {
    kind: TableKind,
    material_name: &'a str,
    /// `Debug` of the [`crate::material::Material`]: every field, with
    /// `f64` in shortest round-trip form.
    material: String,
    energy_ev: &'a [f64],
    elastic: Option<ElasticKey>,
    inelastic: Option<InelasticKey>,
}

/// Construct the common input portion of the CLI and in-memory cache keys.
pub fn table_inputs<'a>(
    r: &'a ResolvedElectron,
    m: &'a ResolvedElectronMaterial,
    kind: TableKind,
) -> TableInputs<'a> {
    let (elastic, inelastic) = match kind {
        TableKind::Elastic => (
            Some(ElasticKey {
                model: r.elastic.model.label(),
                potential: r.elastic.potential.label(),
                choice: format!("{:?}", r.elastic),
                corrections: r.elastic.corrections_description(),
                probability: default_probability_grid(),
                refine_tolerance: DEFAULT_REFINE_TOLERANCE,
            }),
            None,
        ),
        TableKind::Inelastic => (
            None,
            Some(InelasticKey {
                algorithm: r.inelastic.label(),
                fermi_energy_ev: r.inelastic_fermi_ev,
                optical_elf_sha256: m.optical_elf_file.sha256.clone(),
                optical_elf_provenance: m.optical_elf.provenance().to_string(),
                band: format!("{:?}", m.band),
                mermin_fit: (r.inelastic == PennAlgorithm::Mermin)
                    .then(|| format!("{:?}", m.mermin_fit)),
                rate_refinement: super::assemble::rate_refinement(r, m).map(|x| format!("{x:?}")),
            }),
        ),
    };
    TableInputs {
        kind,
        material_name: &m.name,
        material: format!("{:?}", m.material),
        energy_ev: &r.table_energy_ev,
        elastic,
        inelastic,
    }
}
