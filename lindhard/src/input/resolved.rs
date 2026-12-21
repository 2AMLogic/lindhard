//! The resolved run: [`Resolved`], its parts, and the material, layer and
//! solids resolvers shared with the electron input.

use crate::elements::element_by_symbol;
use crate::geometry::{Csg, CsgGeometry, Geometry, GeometryError, Stack};
use crate::ion::bca::{Bca, BcaConfig, BcaError, Beam, CrystalTarget, MeanFreePath};
use crate::ion::potential::{Potential, Screening, ScreeningLength};
use crate::ion::scattering::{ScatteringTable, TableSpec};
use crate::ion::stopping::bethe::BetheBloch;
use crate::ion::stopping::lindhard_scharff::LindhardScharff;
use crate::ion::stopping::none::NoStopping;
use crate::ion::stopping::srim::SrimStopping;
use crate::ion::stopping::straggling::StragglingModel;
use crate::ion::stopping::table::TableOverride;
use crate::ion::stopping::ElectronicStopping;
use crate::material::{Material, MaterialSpec};
use crate::tally::{Binning, BinningError, IonTallyConfig};
use serde::Serialize;
use std::borrow::Cow;
use std::collections::BTreeMap;

use super::schema::*;
use super::{invalid, Input, InputError};

/// One model in use, for the output metadata.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct ModelInfo {
    /// What the model is for, e.g. `"screening function"`.
    pub role: &'static str,
    /// Stable model name.
    pub name: &'static str,
    /// Published source (for a user table: its path and provenance).
    pub citation: Cow<'static, str>,
}

/// One target layer after resolution.
#[derive(Debug, Clone, PartialEq)]
pub struct ResolvedLayer {
    /// How the input referred to the material (`[materials]` key, element
    /// symbol, or `"inline"`).
    pub source: String,
    /// The material with every energy set.
    pub material: Material,
}

/// One crystal assignment after resolution.
#[derive(Debug, Clone)]
pub struct ResolvedCrystal {
    /// Stack layers (engine regions) the crystal fills.
    pub regions: Vec<usize>,
    /// Lattice, orientation (with the beam's tilt and azimuth) and search
    /// parameters, ready for [`crate::ion::bca::Bca::with_crystal`].
    pub target: CrystalTarget,
}

/// A validated input, in the engine's types.
#[derive(Debug, Clone)]
pub struct Resolved {
    /// The input with defaults filled in (including the screening length).
    pub input: Input,
    /// The beam.
    pub beam: Beam,
    /// Beam divergence about the nominal direction ([`crate::ion::crystal::Divergence::None`]
    /// without `[beam.divergence]`).
    pub divergence: crate::ion::crystal::Divergence,
    /// Primary-energy spectrum from `[beam] spectrum` (`None` without it;
    /// then every primary has `beam.energy_ev`). With a spectrum,
    /// `beam.energy_ev` is the largest line.
    pub spectrum: Option<crate::ion::bca::EnergySpectrum>,
    /// The target: a layer stack or CSG solids.
    pub target: Target,
    /// Regions in region order — the stack's layers, or the CSG solids —
    /// with where each material came from.
    pub layers: Vec<ResolvedLayer>,
    /// Engine configuration (including the seed).
    pub config: BcaConfig,
    /// Screening function.
    pub screening: Screening,
    /// Screening length.
    pub screening_length: ScreeningLength,
    /// Scattering-table grid.
    pub table_spec: TableSpec,
    /// User stopping tables, in input order (empty without `[stopping]`).
    pub stopping_tables: Vec<LoadedStoppingTable>,
    /// The SRIM coefficient file, when `physics.stopping = "srim"`.
    pub srim: Option<LoadedSrimData>,
    /// Crystal assignments, in input order (empty: amorphous run).
    pub crystals: Vec<ResolvedCrystal>,
    /// Non-fatal advice (e.g. beam energy outside a model's validity range).
    pub warnings: Vec<String>,
    /// The tuning applied, if `[physics] tuning` named a set.
    pub tuning: Option<TuningReport>,
}

/// The resolved target: the geometry the engine transports through.
#[derive(Debug, Clone)]
pub enum Target {
    /// A laterally uniform layer stack (`[[target.layers]]` /
    /// `target.substrate`), semi-infinite in depth with a substrate.
    Stack(Stack),
    /// Constructive solid geometry (`[[target.solids]]`): one region per
    /// top-level solid, in listing order; the first listed owns overlaps.
    Csg(CsgGeometry),
}

impl Target {
    /// The engine-facing [`Geometry`]. This is what [`Bca::new`](crate::ion::bca::Bca::new)
    /// and [`IonTally::new`](crate::tally::IonTally::new) take.
    pub fn geometry(&self) -> &dyn Geometry {
        match self {
            Self::Stack(s) => s,
            Self::Csg(g) => g,
        }
    }

    /// The layer stack, when the target is one. `None` for a
    /// `[[target.solids]]` target: paths that need layers (the `[dynamic]`
    /// composition loop) use this and reject the rest.
    pub fn stack(&self) -> Option<&Stack> {
        match self {
            Self::Stack(s) => Some(s),
            Self::Csg(_) => None,
        }
    }
}

/// Scattering-table grid used for every run: `per_decade` points per decade
/// of reduced energy and impact parameter. Angles outside the energy range
/// fall back to direct quadrature in the engine; impact parameters above
/// `beta_max` give no deflection (the constant-free-path `p_max` is about 20
/// screening lengths or less for solid densities). The measured interpolation
/// error is reported in the output metadata.
pub const TABLE_SPEC: TableSpec = TableSpec {
    eps_min: 1e-6,
    eps_max: 1e4,
    beta_min: 1e-5,
    beta_max: 1e2,
    per_decade: 32,
};

/// Resolve a [`MaterialRef`] against the `[materials]` table: a key of
/// `materials`, else an element symbol (the pure element at its tabulated
/// density), or an inline table. `field` names the key in errors. Shared by
/// the ion input, the electron input ([`super::electron`]) and `lindhard stopping-table`.
pub fn resolve_material(
    materials: &BTreeMap<String, MaterialSpec>,
    field: &str,
    r: &MaterialRef,
) -> Result<ResolvedLayer, InputError> {
    match r {
        MaterialRef::Inline(spec) => Material::try_from(spec.clone())
            .map(|material| ResolvedLayer {
                source: "inline".into(),
                material,
            })
            .map_err(|e| invalid(field, e.to_string())),
        MaterialRef::Name(name) => {
            if let Some(spec) = materials.get(name) {
                let mut material = Material::try_from(spec.clone())
                    .map_err(|e| invalid(format!("materials.{name}"), e.to_string()))?;
                if material.name().is_none() {
                    material = material.with_name(name.clone());
                }
                return Ok(ResolvedLayer {
                    source: name.clone(),
                    material,
                });
            }
            let el = element_by_symbol(name).ok_or_else(|| {
                invalid(
                    field,
                    format!(
                        "unknown material {name:?}: not a key of [materials] \
                         and not an element symbol"
                    ),
                )
            })?;
            let material = Material::from_atom_fractions(&[(el.z, 1.0)], None)
                .map_err(|e| {
                    invalid(
                        field,
                        format!("element {name}: {e}; define it in [materials] with a density"),
                    )
                })?
                .with_name(name.clone());
            Ok(ResolvedLayer {
                source: name.clone(),
                material,
            })
        }
    }
}

/// The planar part of a `[target]` resolved: its finite layers, front to
/// back, and its optional substrate behind them. Collected by
/// [`TargetParts::resolve`] for the ion input and the electron input
/// ([`super::electron`]) alike.
pub(crate) struct PlanarLayers {
    /// The resolved layers in region order, the substrate last.
    pub(crate) layers: Vec<ResolvedLayer>,
    /// The input key of each layer's material, for error messages.
    pub(crate) fields: Vec<String>,
    /// The thickness of each finite layer, in metres.
    pub(crate) thick: Vec<f64>,
}

impl PlanarLayers {
    /// Resolve the finite layers and the substrate of `t` against
    /// `materials`: every thickness must be finite and positive (an error
    /// names the layer's key) and the substrate is appended behind the
    /// layers. A target with neither gives empty lists; which target kinds
    /// are allowed is the caller's check.
    pub(crate) fn resolve(
        materials: &BTreeMap<String, MaterialSpec>,
        t: &TargetSpec,
    ) -> Result<Self, InputError> {
        let mut p = Self {
            layers: Vec::with_capacity(t.layers.len() + 1),
            fields: Vec::with_capacity(t.layers.len() + 1),
            thick: Vec::with_capacity(t.layers.len()),
        };
        for (i, l) in t.layers.iter().enumerate() {
            let field = format!("target.layers[{i}]");
            if !(l.thickness_nm.is_finite() && l.thickness_nm > 0.0) {
                return Err(invalid(
                    format!("{field}.thickness_nm"),
                    format!("{} nm must be finite and positive", l.thickness_nm),
                ));
            }
            let f = format!("{field}.material");
            p.layers.push(resolve_material(materials, &f, &l.material)?);
            p.fields.push(f);
            p.thick.push(l.thickness_nm * 1e-9);
        }
        if let Some(s) = &t.substrate {
            p.layers
                .push(resolve_material(materials, "target.substrate", s)?);
            p.fields.push("target.substrate".to_string());
        }
        Ok(p)
    }
}

/// The layer stack of resolved planar layers: the first `thick.len()` layers
/// are the finite layers, with those thicknesses (in metres), and one more
/// layer, if any, is the semi-infinite substrate behind them. Separate from
/// [`PlanarLayers::resolve`] so the ion input can apply its energy overrides
/// and tuning to the layers first and build its geometry from the tuned
/// materials. [`build_target`] calls it for a stack target.
pub(crate) fn planar_stack(layers: &[ResolvedLayer], thick: &[f64]) -> Result<Stack, InputError> {
    let (finite, rest) = layers.split_at(thick.len());
    debug_assert!(rest.len() <= 1, "at most a substrate behind the layers");
    Stack::new(
        finite
            .iter()
            .zip(thick)
            .map(|(l, &t)| (l.material.clone(), t))
            .collect(),
        rest.first().map(|l| l.material.clone()),
    )
    .map_err(|e| invalid("target", e.to_string()))
}

/// Check that `t` names one target kind: `[[target.solids]]` on its own, or
/// `[[target.layers]]` with an optional `target.substrate`; a mix is refused
/// naming `target.solids`, and a target with none of them naming `target`.
/// Returns whether the target is a solids target. Shared by the ion input
/// and the electron input ([`super::electron`]).
pub(crate) fn check_target_kind(t: &TargetSpec) -> Result<bool, InputError> {
    if !t.solids.is_empty() {
        if !t.layers.is_empty() || t.substrate.is_some() {
            return Err(invalid(
                "target.solids",
                "not supported together with [[target.layers]] or \
                 target.substrate; give one target kind",
            ));
        }
        Ok(true)
    } else if t.layers.is_empty() && t.substrate.is_none() {
        Err(invalid(
            "target",
            "needs at least one [[target.layers]] entry, a substrate, or \
             [[target.solids]]",
        ))
    } else {
        Ok(false)
    }
}

/// Convert a solid's [`SolidShape`] (lengths in nm) into the engine's
/// [`Csg`] (lengths in m), checking every value. `field` is the dotted key
/// of the solid, so an error names the offending key.
fn solid_csg(shape: &SolidShape, field: &str) -> Result<Csg, InputError> {
    const NM: f64 = 1e-9;
    let scale3 = |v: &[f64; 3]| [v[0] * NM, v[1] * NM, v[2] * NM];
    let finite3 = |key: &str, v: &[f64; 3]| -> Result<(), InputError> {
        if v.iter().all(|c| c.is_finite()) {
            Ok(())
        } else {
            Err(invalid(format!("{field}.{key}"), "must be finite"))
        }
    };
    let unit = |key: &str, v: &[f64; 3]| -> Result<[f64; 3], InputError> {
        finite3(key, v)?;
        let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if !(l > 0.0 && l.is_finite()) {
            return Err(invalid(
                format!("{field}.{key}"),
                "must be a non-zero direction",
            ));
        }
        Ok([v[0] / l, v[1] / l, v[2] / l])
    };
    Ok(match shape {
        SolidShape::Cuboid { lo_nm, hi_nm } => {
            finite3("lo_nm", lo_nm)?;
            finite3("hi_nm", hi_nm)?;
            if (0..3).any(|k| lo_nm[k] >= hi_nm[k]) {
                return Err(invalid(field, "a cuboid needs lo_nm < hi_nm on every axis"));
            }
            Csg::cuboid(scale3(lo_nm), scale3(hi_nm))
        }
        SolidShape::Cylinder {
            base_nm,
            axis,
            radius_nm,
            height_nm,
        } => {
            finite3("base_nm", base_nm)?;
            let axis = unit("axis", axis)?;
            if !(radius_nm.is_finite() && *radius_nm > 0.0) {
                return Err(invalid(
                    format!("{field}.radius_nm"),
                    format!("{radius_nm} nm must be finite and positive"),
                ));
            }
            if !(height_nm.is_finite() && *height_nm > 0.0) {
                return Err(invalid(
                    format!("{field}.height_nm"),
                    format!("{height_nm} nm must be finite and positive"),
                ));
            }
            Csg::cylinder(scale3(base_nm), axis, radius_nm * NM, height_nm * NM)
        }
        SolidShape::HalfSpace { normal, offset_nm } => {
            let normal = unit("normal", normal)?;
            if !offset_nm.is_finite() {
                return Err(invalid(format!("{field}.offset_nm"), "must be finite"));
            }
            Csg::half_space(normal, offset_nm * NM)
        }
        SolidShape::Union { of } => {
            if of.is_empty() {
                return Err(invalid(
                    format!("{field}.of"),
                    "a union needs at least one shape",
                ));
            }
            Csg::Union(
                of.iter()
                    .enumerate()
                    .map(|(i, s)| solid_csg(s, &format!("{field}.of[{i}]")))
                    .collect::<Result<Vec<_>, _>>()?,
            )
        }
        SolidShape::Intersection { of } => {
            if of.is_empty() {
                return Err(invalid(
                    format!("{field}.of"),
                    "an intersection needs at least one shape",
                ));
            }
            Csg::Intersection(
                of.iter()
                    .enumerate()
                    .map(|(i, s)| solid_csg(s, &format!("{field}.of[{i}]")))
                    .collect::<Result<Vec<_>, _>>()?,
            )
        }
        SolidShape::Difference { keep, cut } => Csg::Difference(
            Box::new(solid_csg(keep, &format!("{field}.keep"))?),
            Box::new(solid_csg(cut, &format!("{field}.cut"))?),
        ),
    })
}

/// The collected target regions before the geometry is built: the solids'
/// shapes, every region's resolved material with the input key it came from,
/// and the finite layers' thicknesses. Shared by the ion input and the
/// electron input ([`super::electron`]).
pub(crate) struct TargetParts {
    /// One [`Csg`] per `[[target.solids]]` entry (empty for a stack).
    pub(crate) shapes: Vec<Csg>,
    /// Every region in region order: the layers with the substrate last, or
    /// the solids.
    pub(crate) layers: Vec<ResolvedLayer>,
    /// The input key of each region's material, for error messages.
    pub(crate) fields: Vec<String>,
    /// The thickness of each finite layer, in metres (stack targets only).
    pub(crate) thick: Vec<f64>,
}

impl TargetParts {
    /// Collect the regions of `t` against `materials`: the planar layers
    /// ([`PlanarLayers::resolve`]) and, for a solids target, one [`Csg`] and
    /// one resolved material per solid, in listing order. Which kinds of
    /// target are allowed is [`check_target_kind`] and the caller's check.
    pub(crate) fn resolve(
        materials: &BTreeMap<String, MaterialSpec>,
        t: &TargetSpec,
    ) -> Result<Self, InputError> {
        let planar = PlanarLayers::resolve(materials, t)?;
        let mut parts = Self {
            shapes: Vec::with_capacity(t.solids.len()),
            layers: planar.layers,
            fields: planar.fields,
            thick: planar.thick,
        };
        for (i, s) in t.solids.iter().enumerate() {
            let field = format!("target.solids[{i}]");
            parts.shapes.push(solid_csg(&s.shape(), &field)?);
            parts.layers.push(resolve_material(
                materials,
                &format!("{field}.material"),
                s.material(),
            )?);
            parts.fields.push(format!("{field}.material"));
        }
        Ok(parts)
    }
}

/// Build the engine's target from the collected regions: the CSG scene of a
/// `[[target.solids]]` target, or the layer stack of a
/// layers-and-substrate target. Shared by the ion input and the electron
/// input ([`super::electron`]).
pub(crate) fn build_target(
    parts: &TargetParts,
    same_material: impl Fn(&ResolvedLayer, &ResolvedLayer) -> bool,
) -> Result<Target, InputError> {
    if !parts.shapes.is_empty() {
        // Faces between solids sharing a transport material do not interrupt
        // a flight. The caller defines material identity for its engine.
        let mut distinct: Vec<&ResolvedLayer> = Vec::new();
        let mut solids = Vec::with_capacity(parts.shapes.len());
        for (shape, l) in parts.shapes.iter().zip(&parts.layers) {
            let idx = distinct
                .iter()
                .position(|other| same_material(other, l))
                .unwrap_or_else(|| {
                    distinct.push(l);
                    distinct.len() - 1
                });
            solids.push((shape.clone(), idx as u32));
        }
        let materials = distinct.into_iter().map(|l| l.material.clone()).collect();
        let g = CsgGeometry::new(materials, solids).map_err(|e| match e {
            GeometryError::CsgInvalid { solid, reason } => invalid(
                format!("target.solids[{solid}]"),
                format!("invalid shape: {reason}"),
            ),
            GeometryError::CsgUnbounded { solid } => invalid(
                format!("target.solids[{solid}]"),
                "unbounded: a lone half-space has no back face; bound it with \
                 shape = \"intersection\" or \"difference\" (e.g. with a cuboid), \
                 or use a cuboid",
            ),
            other => invalid("target.solids", other.to_string()),
        })?;
        // The engine rejects an entry point in vacuum, but without naming
        // the key; pre-check here so the error does.
        let ep = g.entry_point();
        if g.locate(ep).is_none() {
            return Err(invalid(
                "target.solids",
                format!(
                    "the default entry point {ep:?} (the centre of the scene's \
                     front face) lies in vacuum: no solid contains it"
                ),
            ));
        }
        Ok(Target::Csg(g))
    } else {
        planar_stack(&parts.layers, &parts.thick).map(Target::Stack)
    }
}

/// The electronic stopping model for a choice. For
/// [`StoppingChoice::EquipartitionLsOr`] the engine does not use this model
/// (it carries its own Lindhard-Scharff/Oen-Robinson mix); Lindhard-Scharff
/// is returned so the validity range can still be checked. For
/// [`StoppingChoice::None`] it is [`NoStopping`], whose validity range is
/// unbounded, so no out-of-range warning is raised.
///
/// For [`StoppingChoice::Srim`] this has no data and every query is an error;
/// use [`stopping_model_with`] (or [`Resolved::stopping_model`]) to supply the
/// loaded coefficients.
pub fn stopping_model(choice: StoppingChoice) -> Box<dyn ElectronicStopping + Send + Sync> {
    stopping_model_with(choice, None)
}

/// Like [`stopping_model`], with the SRIM coefficients for
/// [`StoppingChoice::Srim`] (ignored for every other choice).
pub fn stopping_model_with(
    choice: StoppingChoice,
    srim: Option<&SrimStopping>,
) -> Box<dyn ElectronicStopping + Send + Sync> {
    match choice {
        StoppingChoice::Srim => Box::new(srim.cloned().unwrap_or_default()),
        StoppingChoice::LindhardScharff | StoppingChoice::EquipartitionLsOr => {
            Box::new(LindhardScharff::new())
        }
        StoppingChoice::BetheBloch => Box::new(BetheBloch::new()),
        StoppingChoice::None => Box::new(NoStopping::new()),
    }
}

impl Resolved {
    /// The engine-facing target geometry: what [`Bca::new`](crate::ion::bca::Bca::new)
    /// and [`IonTally::new`](crate::tally::IonTally::new) take.
    pub fn geometry(&self) -> &dyn Geometry {
        self.target.geometry()
    }

    /// The layer stack, when the target is one. `None` for a
    /// `[[target.solids]]` target.
    pub fn stack(&self) -> Option<&Stack> {
        self.target.stack()
    }

    /// The electronic stopping model of the run: the `[physics] stopping`
    /// choice, with any `[stopping]` tables layered over it for the pairs
    /// they declare. This is what to pass to the engine.
    pub fn stopping_model(&self) -> Box<dyn ElectronicStopping + Send + Sync> {
        let base = stopping_model_with(
            self.input.physics.stopping,
            self.srim.as_ref().map(|s| &s.model),
        );
        if self.stopping_tables.is_empty() {
            base
        } else {
            Box::new(TableOverride::new(
                self.stopping_tables
                    .iter()
                    .map(|l| l.table.clone())
                    .collect(),
                base,
            ))
        }
    }

    /// The scattering table of the run: the `[physics]` screening function
    /// tabulated on [`Resolved::table_spec`] with the resolved screening
    /// length. This is what to pass to the engine.
    ///
    /// The table is in reduced variables, so it depends on the screening
    /// function and the screening length only; the `Z` pair of the
    /// [`Potential`] is immaterial and is taken from the beam and the first
    /// component of the first layer.
    pub fn scattering_table(&self) -> ScatteringTable {
        let z2 = self.layers[0].material.components()[0].z();
        let pot = Potential::new(self.screening, f64::from(self.beam.ion.z()), f64::from(z2))
            .with_length(self.screening_length);
        ScatteringTable::build(&pot, &self.table_spec)
    }

    /// The ion tally's geometry for the run, from `[tally]`. Depth uses the
    /// `depth_bin_nm`/`depth_bins` grid from zero; lateral and radial use
    /// `lateral_bin_nm`/`lateral_bins` as documented in `docs/cli.md`; escape
    /// energies run from 0 to `escape_energy_max_ev` (default: the beam
    /// energy) and polar angles from 0 to 90 degrees.
    pub fn ion_tally_config(&self) -> Result<IonTallyConfig, BinningError> {
        let t = &self.input.tally;
        let nm = 1e-9;
        let depth_w = t.depth_bin_nm * nm;
        let lat_half = t.lateral_bins as f64 * t.lateral_bin_nm * nm;
        let e_max = t.escape_energy_max_ev.unwrap_or(self.beam.energy_ev);
        let b = |lo: f64, hi: f64, n: usize| Binning::new(lo, hi, n);
        Ok(IonTallyConfig {
            depth: b(0.0, depth_w * t.depth_bins as f64, t.depth_bins)?,
            lateral: b(-lat_half, lat_half, 2 * t.lateral_bins)?,
            radial: b(0.0, lat_half, t.lateral_bins)?,
            escape_energy: b(0.0, e_max, t.escape_energy_bins)?,
            escape_polar: b(0.0, std::f64::consts::FRAC_PI_2, t.escape_polar_bins)?,
        })
    }

    /// The transport engine for the run, borrowing `stopping` and `table`
    /// (from [`Resolved::stopping_model`] and [`Resolved::scattering_table`]).
    ///
    /// Everything the input configures is applied: the beam divergence
    /// (`[beam.divergence]`), the primary-energy spectrum (`[beam] spectrum`)
    /// and every `[[crystal]]` assignment. Front ends call this instead of
    /// assembling the engine themselves, so a new engine option reaches all of
    /// them at once rather than only the front end that added it.
    ///
    /// [`Bca`] borrows the target, the stopping model and the table, so a
    /// front end that rebuilds the engine for each chunk calls this again
    /// instead of storing it next to the data it borrows; building it is cheap
    /// next to the transport.
    pub fn bca<'a>(
        &'a self,
        stopping: &'a (dyn ElectronicStopping + Sync),
        table: &'a ScatteringTable,
    ) -> Result<Bca<'a>, BcaError> {
        let mut bca = Bca::new(
            self.beam,
            self.target.geometry(),
            self.config,
            stopping,
            table,
        )?
        .with_divergence(self.divergence)?;
        if let Some(sp) = &self.spectrum {
            bca = bca.with_spectrum(sp.clone());
        }
        for (i, c) in self.crystals.iter().enumerate() {
            // Name the assignment that failed: `with_crystal` reports every
            // failure as `InvalidConfig` without saying which crystal it was.
            bca = bca
                .with_crystal(c.target.clone(), &c.regions)
                .map_err(|e| match e {
                    BcaError::InvalidConfig(m) => {
                        BcaError::InvalidConfig(format!("crystal[{i}]: {m}"))
                    }
                    other => other,
                })?;
        }
        Ok(bca)
    }

    /// Every model in use, with its published source, in a fixed order.
    pub fn models(&self) -> Vec<ModelInfo> {
        let mut v = vec![ModelInfo {
            role: "transport",
            name: "amorphous-bca",
            citation: Cow::Borrowed(
                "J. P. Biersack and L. G. Haggmark, Nucl. Instrum. Methods 174 (1980) 257; \
                       M. T. Robinson and I. M. Torrens, Phys. Rev. B 9 (1974) 5008; \
                       W. Eckstein, Computer Simulation of Ion-Solid Interactions (Springer, 1991)",
            ),
        }];
        if !self.crystals.is_empty() {
            v.push(ModelInfo {
                role: "crystal transport",
                name: "lattice-site-bca",
                citation: Cow::Borrowed(
                    "collision partners from explicit lattice sites after DISPLATH \
                     (https://github.com/permissionx/DISPLATH, MIT); cubic lattices: \
                     M. J. Mehl et al., Comput. Mater. Sci. 136 (2017) S1; thermal \
                     displacements from the Debye model (lindhard::ion::crystal::debye); \
                     the electronic-constants-unverified flag and the known channeling \
                     deviations are stated in docs/cli.md, [[crystal]]",
                ),
            });
        }
        v.push(match self.screening {
            Screening::ZblUniversal => ModelInfo {
                role: "screening function",
                name: "zbl-universal",
                citation: Cow::Borrowed(
                    "J. F. Ziegler, J. P. Biersack, U. Littmark, The Stopping and Range \
                           of Ions in Solids (Pergamon, 1985), ch. 2",
                ),
            },
            Screening::KrC => ModelInfo {
                role: "screening function",
                name: "kr-c",
                citation: Cow::Borrowed(
                    "W. D. Wilson, L. G. Haggmark, J. P. Biersack, Phys. Rev. B 15 (1977) 2458",
                ),
            },
            Screening::Moliere => ModelInfo {
                role: "screening function",
                name: "moliere",
                citation: Cow::Borrowed("G. Moliere, Z. Naturforsch. A 2 (1947) 133"),
            },
            Screening::LenzJensen => ModelInfo {
                role: "screening function",
                name: "lenz-jensen",
                citation: Cow::Borrowed(
                    "W. Lenz, Z. Phys. 77 (1932) 713; H. Jensen, Z. Phys. 77 (1932) 722",
                ),
            },
        });
        v.push(match self.screening_length {
            ScreeningLength::Universal => ModelInfo {
                role: "screening length",
                name: "universal",
                citation: Cow::Borrowed(
                    "J. F. Ziegler, J. P. Biersack, U. Littmark, The Stopping and Range \
                           of Ions in Solids (Pergamon, 1985), ch. 2",
                ),
            },
            ScreeningLength::Firsov => ModelInfo {
                role: "screening length",
                name: "firsov",
                citation: Cow::Borrowed("O. B. Firsov, Sov. Phys. JETP 6 (1958) 534"),
            },
            ScreeningLength::Lindhard => ModelInfo {
                role: "screening length",
                name: "lindhard",
                citation: Cow::Borrowed(
                    "J. Lindhard, M. Scharff, H. E. Schiott, Mat. Fys. Medd. Dan. Vid. \
                           Selsk. 33 (14) (1963)",
                ),
            },
        });
        v.push(ModelInfo {
            role: "scattering angle",
            name: "gauss-mehler-quadrature-table",
            citation: Cow::Borrowed(
                "scattering integral by Gauss-Mehler quadrature, tabulated in \
                       (reduced energy, reduced impact parameter); see lindhard::ion::scattering",
            ),
        });
        v.extend(match self.input.physics.stopping {
            StoppingChoice::LindhardScharff => vec![ModelInfo {
                role: "electronic stopping",
                name: "lindhard-scharff",
                citation: Cow::Borrowed("J. Lindhard and M. Scharff, Phys. Rev. 124 (1961) 128"),
            }],
            StoppingChoice::BetheBloch => vec![ModelInfo {
                role: "electronic stopping",
                name: "bethe-bloch",
                citation: Cow::Borrowed(
                    "H. Bethe, Ann. Phys. 5 (1930) 325; F. Bloch, Ann. Phys. 408 (1933) 285; \
                           mean excitation energy by the Bloch rule I = 10 eV Z2",
                ),
            }],
            StoppingChoice::EquipartitionLsOr => vec![
                ModelInfo {
                    role: "electronic stopping",
                    name: "lindhard-scharff",
                    citation: Cow::Borrowed(
                        "J. Lindhard and M. Scharff, Phys. Rev. 124 (1961) 128",
                    ),
                },
                ModelInfo {
                    role: "electronic loss partition",
                    name: "equipartition-ls-or",
                    citation: Cow::Borrowed(
                        "half nonlocal Lindhard-Scharff, half local Oen-Robinson: \
                               O. S. Oen and M. T. Robinson, Nucl. Instrum. Methods 132 (1976) 647",
                    ),
                },
            ],
            StoppingChoice::Srim => vec![ModelInfo {
                role: "electronic stopping",
                name: "srim",
                citation: Cow::Owned(match &self.srim {
                    Some(s) => format!(
                        "SRIM-data-sourced (consistency with SRIM, not independent \
                         validation): five-coefficient fit of H. H. Andersen and J. F. Ziegler \
                         (1977) / J. F. Ziegler, J. P. Biersack, U. Littmark (1985) ch. 3; \
                         coefficients from {}: {}",
                        s.file.path,
                        s.model.citations().join("; ")
                    ),
                    None => "SRIM-data-sourced (no coefficient file loaded)".to_string(),
                }),
            }],
            StoppingChoice::None => vec![ModelInfo {
                role: "electronic stopping",
                name: "none",
                citation: Cow::Borrowed(
                    "no electronic stopping (nuclear loss only; the k = 0 limit of \
                           J. Lindhard, M. Scharff, H. E. Schiott, Mat. Fys. Medd. Dan. Vid. \
                           Selsk. 33 (14) (1963)); for comparisons and nuclear-only studies, \
                           not a physical model",
                ),
            }],
        });
        for l in &self.stopping_tables {
            v.push(ModelInfo {
                role: "electronic stopping (user table)",
                name: "user-table",
                citation: Cow::Owned(format!("{}: {}", l.file.path, l.table.provenance())),
            });
        }
        // With no electronic stopping and no tables there is nothing to add up.
        if self.input.physics.stopping != StoppingChoice::None || !self.stopping_tables.is_empty() {
            v.push(ModelInfo {
                role: "compound stopping",
                name: "bragg-additivity",
                citation: Cow::Borrowed(
                    "W. H. Bragg and R. Kleeman, Phil. Mag. 10 (1905) 318; no compound correction",
                ),
            });
        }
        // Only when straggling is on: a default run's model list is unchanged.
        if let Some(model) = self.config.straggling {
            v.push(ModelInfo {
                role: "energy-loss straggling",
                name: match model {
                    StragglingModel::Bohr => "bohr",
                    StragglingModel::BohrRelativistic => "bohr-relativistic",
                },
                citation: Cow::Borrowed(
                    "N. Bohr, Mat. Fys. Medd. Dan. Vid. Selsk. 18 (8) (1948); \
                       relativistic factor: H. A. Bethe and M. S. Livingston, \
                       Rev. Mod. Phys. 9, 245 (1937); U. Fano, Ann. Rev. Nucl. Sci. 13, 1 (1963)",
                ),
            });
        }
        v.push(match self.config.mean_free_path {
            MeanFreePath::Constant => ModelInfo {
                role: "free path",
                name: "constant",
                citation: Cow::Borrowed(
                    "J. P. Biersack and L. G. Haggmark, Nucl. Instrum. Methods 174 (1980) 257",
                ),
            },
            MeanFreePath::EnergyDependent { .. } => ModelInfo {
                role: "free path",
                name: "energy-dependent",
                citation: Cow::Borrowed(
                    "W. Eckstein, Computer Simulation of Ion-Solid Interactions \
                           (Springer, 1991)",
                ),
            },
        });
        v.push(ModelInfo {
            role: "displacement criterion",
            name: "e_d-e_b",
            citation: Cow::Borrowed(
                "J. P. Biersack and L. G. Haggmark, Nucl. Instrum. Methods 174 (1980) 257; \
                       W. Eckstein (1991)",
            ),
        });
        v.push(ModelInfo {
            role: "surface barrier",
            name: "planar",
            citation: Cow::Borrowed(
                "W. Eckstein, Computer Simulation of Ion-Solid Interactions (Springer, 1991)",
            ),
        });
        v.push(ModelInfo {
            role: "random numbers",
            name: "chacha8-per-history-stream",
            citation: Cow::Borrowed(
                "D. J. Bernstein, ChaCha, a variant of Salsa20 (2008); \
                       J. K. Salmon et al., Proc. SC'11 (2011)",
            ),
        });
        v
    }
}
