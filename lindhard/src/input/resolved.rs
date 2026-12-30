//! The resolved run: [`Resolved`], its parts, and the material, layer and
//! solids resolvers shared with the electron input.

use crate::elements::element_by_symbol;
use crate::geometry::{
    Boundary, Csg, CsgGeometry, Geometry, GeometryError, MeshGeometry, Stack, TriMesh, VoxelGrid,
};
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
use super::{invalid, DataFile, Input, InputError};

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
    /// The target: a layer stack, CSG solids, a voxel grid or meshes.
    pub target: Target,
    /// The mesh files of a `[[target.meshes]]` target, in listing order
    /// (empty otherwise).
    pub mesh_files: Vec<DataFile>,
    /// Regions in region order — the stack's layers, the CSG or mesh solids,
    /// or the voxels — with where each material came from.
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
    /// A regular voxel grid (`[target.voxels]`): one region per voxel.
    Voxels(VoxelGrid),
    /// Triangle meshes (`[[target.meshes]]`): one region per mesh, in listing
    /// order; the first listed owns overlaps.
    Mesh(MeshGeometry),
}

impl Target {
    /// The engine-facing [`Geometry`]. This is what [`Bca::new`](crate::ion::bca::Bca::new)
    /// and [`IonTally::new`](crate::tally::IonTally::new) take.
    pub fn geometry(&self) -> &dyn Geometry {
        match self {
            Self::Stack(s) => s,
            Self::Csg(g) => g,
            Self::Voxels(g) => g,
            Self::Mesh(g) => g,
        }
    }

    /// The layer stack, when the target is one. `None` for the other target
    /// kinds: paths that need layers (the `[dynamic]` composition loop) use
    /// this and reject the rest.
    pub fn stack(&self) -> Option<&Stack> {
        match self {
            Self::Stack(s) => Some(s),
            Self::Csg(_) | Self::Voxels(_) | Self::Mesh(_) => None,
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

/// The kind of target a [`TargetSpec`] names.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum TargetKind {
    /// `[[target.layers]]` with an optional `target.substrate`.
    Layers,
    /// `[[target.solids]]`.
    Solids,
    /// `[target.voxels]`.
    Voxels,
    /// `[[target.meshes]]`.
    Meshes,
}

impl TargetKind {
    /// The input key of a kind that is not a layer stack, as written in TOML.
    pub(crate) fn non_stack_name(self) -> Option<&'static str> {
        match self {
            Self::Layers => None,
            Self::Solids => Some("[[target.solids]]"),
            Self::Voxels => Some("[target.voxels]"),
            Self::Meshes => Some("[[target.meshes]]"),
        }
    }

    /// The dotted key of the kind, for error messages.
    pub(crate) fn key(self) -> &'static str {
        match self {
            Self::Layers => "target.layers",
            Self::Solids => "target.solids",
            Self::Voxels => "target.voxels",
            Self::Meshes => "target.meshes",
        }
    }
}

/// Check that `t` names exactly one target kind, and return it. A mix is
/// refused naming the kind that is not layers (the last of `solids`, `voxels`,
/// `meshes` given), and a target with none naming `target`. Shared by the ion
/// input and the electron input ([`super::electron`]).
pub(crate) fn check_target_kind(t: &TargetSpec) -> Result<TargetKind, InputError> {
    let given: Vec<TargetKind> = [
        (
            !t.layers.is_empty() || t.substrate.is_some(),
            TargetKind::Layers,
        ),
        (!t.solids.is_empty(), TargetKind::Solids),
        (t.voxels.is_some(), TargetKind::Voxels),
        (!t.meshes.is_empty(), TargetKind::Meshes),
    ]
    .into_iter()
    .filter_map(|(on, k)| on.then_some(k))
    .collect();
    match given[..] {
        [] => Err(invalid(
            "target",
            "needs at least one [[target.layers]] entry, a substrate, \
             [[target.solids]], [target.voxels] or [[target.meshes]]",
        )),
        [kind] => Ok(kind),
        [.., first_other, last] => {
            let other = match first_other {
                TargetKind::Layers => "[[target.layers]] or target.substrate",
                k => k.non_stack_name().expect("not layers"),
            };
            Err(invalid(
                last.key(),
                format!("not supported together with {other}; give one target kind"),
            ))
        }
    }
}

/// The resolved `[target.voxels]` grid before its geometry is built.
pub(crate) struct VoxelParts {
    dims: [usize; 3],
    spacing_m: [f64; 3],
    boundaries: [Boundary; 3],
    /// Palette index of every voxel, in flat order.
    pub(crate) cells: Vec<u32>,
}

/// Validate `[target.voxels]` and fill its cells. The voxel count is checked
/// against [`MAX_TARGET_VOXELS`] before anything is allocated.
fn voxel_parts(v: &VoxelTargetSpec) -> Result<VoxelParts, InputError> {
    const NM: f64 = 1e-9;
    if v.dims.contains(&0) {
        return Err(invalid("target.voxels.dims", "must be at least 1"));
    }
    let n = v.dims[0]
        .checked_mul(v.dims[1])
        .and_then(|n| n.checked_mul(v.dims[2]))
        .filter(|&n| n <= MAX_TARGET_VOXELS)
        .ok_or_else(|| {
            invalid(
                "target.voxels.dims",
                format!(
                    "{:?} has more than the limit of {MAX_TARGET_VOXELS} voxels",
                    v.dims
                ),
            )
        })?;
    for (a, &h) in v.spacing_nm.iter().enumerate() {
        let extent = v.dims[a] as f64 * (h * NM);
        if !(h.is_finite() && h * NM > 0.0 && extent.is_finite()) {
            return Err(invalid(
                "target.voxels.spacing_nm",
                "must be finite and positive",
            ));
        }
    }
    if v.materials.is_empty() {
        return Err(invalid(
            "target.voxels.materials",
            "needs at least one material",
        ));
    }
    let n_palette = v.materials.len();
    let check = |field: String, m: u32| {
        if (m as usize) < n_palette {
            Ok(())
        } else {
            Err(invalid(
                field,
                format!("material {m} is not in the palette of {n_palette} (indices start at 0)"),
            ))
        }
    };
    let mut cells = match &v.cells {
        Some(c) => {
            if c.len() != n {
                return Err(invalid(
                    "target.voxels.cells",
                    format!("has {} entries, but dims needs {n}", c.len()),
                ));
            }
            for (i, &m) in c.iter().enumerate() {
                check(format!("target.voxels.cells[{i}]"), m)?;
            }
            c.clone()
        }
        None => vec![0; n],
    };
    for (i, b) in v.boxes.iter().enumerate() {
        let field = format!("target.voxels.boxes[{i}]");
        check(format!("{field}.material"), b.material)?;
        if (0..3).any(|a| b.lo[a] >= b.hi[a] || b.hi[a] > v.dims[a]) {
            return Err(invalid(
                field,
                "a box needs lo < hi <= dims on every axis (voxel indices)",
            ));
        }
        for k in b.lo[2]..b.hi[2] {
            for j in b.lo[1]..b.hi[1] {
                let row = v.dims[0] * (j + v.dims[1] * k);
                cells[row + b.lo[0]..row + b.hi[0]].fill(b.material);
            }
        }
    }
    let boundary = |b: BoundaryKind| match b {
        BoundaryKind::Vacuum => Boundary::Vacuum,
        BoundaryKind::Periodic => Boundary::Periodic,
    };
    Ok(VoxelParts {
        dims: v.dims,
        spacing_m: v.spacing_nm.map(|h| h * NM),
        boundaries: [
            Boundary::Vacuum,
            boundary(v.boundary_y),
            boundary(v.boundary_z),
        ],
        cells,
    })
}

/// Load one `[[target.meshes]]` file through `read`.
fn load_mesh(
    m: &MeshSpec,
    field: &str,
    read: &BytesReader<'_>,
) -> Result<(TriMesh, DataFile), InputError> {
    let unit_m = m.unit_nm * 1e-9;
    if !(m.unit_nm.is_finite() && unit_m > 0.0) {
        return Err(invalid(
            format!("{field}.unit_nm"),
            format!("{} nm must be finite and positive", m.unit_nm),
        ));
    }
    let ffield = format!("{field}.file");
    let ext = std::path::Path::new(&m.file)
        .extension()
        .and_then(|e| e.to_str())
        .map(str::to_ascii_lowercase);
    let obj = match ext.as_deref() {
        Some("stl") => false,
        Some("obj") => true,
        _ => {
            return Err(invalid(
                ffield,
                format!("{}: a mesh file must end in .stl or .obj", m.file),
            ))
        }
    };
    let (bytes, file) = read(&ffield, &m.file)?;
    let mesh = if obj {
        std::str::from_utf8(&bytes)
            .map_err(|_| invalid(&ffield, format!("{}: not valid UTF-8 text", m.file)))
            .and_then(|text| {
                TriMesh::from_obj(text, unit_m)
                    .map_err(|e| invalid(&ffield, format!("{}: {e}", m.file)))
            })?
    } else {
        TriMesh::from_stl(&bytes, unit_m)
            .map_err(|e| invalid(&ffield, format!("{}: {e}", m.file)))?
    };
    Ok((mesh, file))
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

/// Reads a mesh file: `(input key, path)` to bytes and provenance record.
pub(crate) type BytesReader<'a> =
    dyn Fn(&str, &str) -> Result<(Vec<u8>, DataFile), InputError> + 'a;

/// The collected target regions before the geometry is built: the shapes,
/// meshes or voxel grid, every material with the input key it came from, and
/// the finite layers' thicknesses. Shared by the ion input and the electron
/// input ([`super::electron`]).
pub(crate) struct TargetParts {
    /// One [`Csg`] per `[[target.solids]]` entry.
    pub(crate) shapes: Vec<Csg>,
    /// One mesh per `[[target.meshes]]` entry.
    pub(crate) meshes: Vec<TriMesh>,
    /// The provenance of each mesh file.
    pub(crate) mesh_files: Vec<DataFile>,
    /// The `[target.voxels]` grid.
    pub(crate) voxels: Option<VoxelParts>,
    /// The layers with the substrate last, or the solids, or the meshes, in
    /// region order. For a voxel target, the palette until [`build_target`]
    /// replaces it with one entry per voxel.
    pub(crate) layers: Vec<ResolvedLayer>,
    /// The input key of each entry of `layers`, for error messages (same
    /// indexing, also after [`build_target`]).
    pub(crate) fields: Vec<String>,
    /// The thickness of each finite layer, in metres (stack targets only).
    pub(crate) thick: Vec<f64>,
}

impl TargetParts {
    /// Collect the regions of `t` against `materials`: the planar layers
    /// ([`PlanarLayers::resolve`]), one [`Csg`] and material per solid, one
    /// mesh (read through `read`) and material per mesh, or the voxel grid and
    /// its palette. Which kinds of target are allowed is
    /// [`check_target_kind`] and the caller's check.
    pub(crate) fn resolve(
        materials: &BTreeMap<String, MaterialSpec>,
        t: &TargetSpec,
        read: &BytesReader<'_>,
    ) -> Result<Self, InputError> {
        let planar = PlanarLayers::resolve(materials, t)?;
        let mut parts = Self {
            shapes: Vec::with_capacity(t.solids.len()),
            meshes: Vec::with_capacity(t.meshes.len()),
            mesh_files: Vec::with_capacity(t.meshes.len()),
            voxels: None,
            layers: planar.layers,
            fields: planar.fields,
            thick: planar.thick,
        };
        for (i, s) in t.solids.iter().enumerate() {
            let field = format!("target.solids[{i}]");
            parts.shapes.push(solid_csg(&s.shape(), &field)?);
            parts.push_material(materials, format!("{field}.material"), s.material())?;
        }
        if let Some(v) = &t.voxels {
            parts.voxels = Some(voxel_parts(v)?);
            for (i, m) in v.materials.iter().enumerate() {
                parts.push_material(materials, format!("target.voxels.materials[{i}]"), m)?;
            }
        }
        for (i, m) in t.meshes.iter().enumerate() {
            let field = format!("target.meshes[{i}]");
            parts.push_material(materials, format!("{field}.material"), &m.material)?;
            let (mesh, file) = load_mesh(m, &field, read)?;
            parts.meshes.push(mesh);
            parts.mesh_files.push(file);
        }
        Ok(parts)
    }

    /// The input key of region `region`'s material, for error messages, once
    /// [`build_target`] has run. A voxel region looks its key up through the
    /// voxel-to-palette map; in other targets regions and keys correspond.
    pub(crate) fn field(&self, region: usize) -> &str {
        let i = self
            .voxels
            .as_ref()
            .map_or(region, |v| v.cells[region] as usize);
        &self.fields[i]
    }

    fn push_material(
        &mut self,
        materials: &BTreeMap<String, MaterialSpec>,
        field: String,
        r: &MaterialRef,
    ) -> Result<(), InputError> {
        self.layers.push(resolve_material(materials, &field, r)?);
        self.fields.push(field);
        Ok(())
    }
}

/// Sum the size of `records[i]` over `indices` (one per region), measured as
/// the length of its `Debug` text, which grows with every string and list it
/// holds. `Err` carries the total once it passes `limit`.
pub(crate) fn check_expanded_bytes<T: std::fmt::Debug>(
    indices: impl Iterator<Item = usize>,
    records: &[T],
    limit: usize,
) -> Result<(), usize> {
    let sizes: Vec<usize> = records.iter().map(|r| format!("{r:?}").len()).collect();
    let total = indices.fold(0usize, |sum, i| sum.saturating_add(sizes[i]));
    if total > limit {
        Err(total)
    } else {
        Ok(())
    }
}

/// The index of `l`'s transport material in `distinct`, appending it if new.
fn distinct_index<'a>(
    distinct: &mut Vec<&'a ResolvedLayer>,
    l: &'a ResolvedLayer,
    same_material: &impl Fn(&ResolvedLayer, &ResolvedLayer) -> bool,
) -> u32 {
    let idx = distinct
        .iter()
        .position(|other| same_material(other, l))
        .unwrap_or_else(|| {
            distinct.push(l);
            distinct.len() - 1
        });
    idx as u32
}

/// The engine rejects an entry point in vacuum, but without naming the key;
/// pre-check here so the error does.
fn check_entry_point(g: &dyn Geometry, field: &str) -> Result<(), InputError> {
    let ep = g.entry_point();
    if g.locate(ep).is_none() {
        return Err(invalid(
            field,
            format!(
                "the default entry point {ep:?} (the centre of the scene's \
                 front face) lies in vacuum: no solid contains it"
            ),
        ));
    }
    Ok(())
}

/// Build the engine's target from the collected regions. Shared by the ion
/// input and the electron input ([`super::electron`]).
///
/// Regions sharing a transport material (as `same_material` defines it for the
/// caller's engine) share one material of the geometry, so faces between them
/// do not interrupt a flight. The geometry's materials are in order of first
/// appearance by region. For a voxel target, `parts.layers` is replaced by one
/// entry per voxel, while `parts.fields` stays one entry per palette material;
/// [`TargetParts::field`] gives a region's key for every target kind.
pub(crate) fn build_target(
    parts: &mut TargetParts,
    same_material: impl Fn(&ResolvedLayer, &ResolvedLayer) -> bool,
) -> Result<Target, InputError> {
    if let Some(v) = &parts.voxels {
        // Each voxel gets a copy of its material record, here and in the
        // summary, so bound the total before the first copy.
        check_expanded_bytes(
            v.cells.iter().map(|&p| p as usize),
            &parts.layers,
            MAX_TARGET_VOXEL_MATERIAL_BYTES,
        )
        .map_err(|bytes| {
            invalid(
                "target.voxels",
                format!(
                    "the material records repeated per voxel take {bytes} bytes, more than \
                     the limit of {MAX_TARGET_VOXEL_MATERIAL_BYTES}; use fewer voxels or \
                     shorter material names"
                ),
            )
        })?;
        let mut distinct: Vec<&ResolvedLayer> = Vec::new();
        let mut of_palette: Vec<Option<u32>> = vec![None; parts.layers.len()];
        let cells: Vec<u32> = v
            .cells
            .iter()
            .map(|&p| {
                let p = p as usize;
                *of_palette[p].get_or_insert_with(|| {
                    distinct_index(&mut distinct, &parts.layers[p], &same_material)
                })
            })
            .collect();
        let materials = distinct.into_iter().map(|l| l.material.clone()).collect();
        let g = VoxelGrid::new(materials, v.dims, v.spacing_m, cells, v.boundaries)
            .map_err(|e| invalid("target.voxels", e.to_string()))?;
        parts.layers = v
            .cells
            .iter()
            .map(|&p| parts.layers[p as usize].clone())
            .collect();
        Ok(Target::Voxels(g))
    } else if !parts.meshes.is_empty() {
        let mut distinct: Vec<&ResolvedLayer> = Vec::new();
        let solids = std::mem::take(&mut parts.meshes)
            .into_iter()
            .zip(&parts.layers)
            .map(|(mesh, l)| (mesh, distinct_index(&mut distinct, l, &same_material)))
            .collect();
        let materials = distinct.into_iter().map(|l| l.material.clone()).collect();
        let g = MeshGeometry::new(materials, solids)
            .map_err(|e| invalid("target.meshes", e.to_string()))?;
        check_entry_point(&g, "target.meshes")?;
        Ok(Target::Mesh(g))
    } else if !parts.shapes.is_empty() {
        let mut distinct: Vec<&ResolvedLayer> = Vec::new();
        let mut solids = Vec::with_capacity(parts.shapes.len());
        for (shape, l) in parts.shapes.iter().zip(&parts.layers) {
            solids.push((
                shape.clone(),
                distinct_index(&mut distinct, l, &same_material),
            ));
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
        check_entry_point(&g, "target.solids")?;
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

    /// The layer stack, when the target is one.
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
