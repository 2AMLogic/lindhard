//! Schema types: the serde structs and enums of the run description.
//!
//! Moved out of the parent module unchanged; every item is re-exported there.

use crate::ion::potential::{Screening, ScreeningLength};
use crate::ion::stopping::srim::SrimStopping;
use crate::ion::stopping::table::StoppingTable;
use crate::material::MaterialSpec;
use serde::de::{self, MapAccess, Visitor};
use serde::{Deserialize, Deserializer, Serialize};
use std::collections::BTreeMap;

use super::DataFile;

// Only for intra-doc links.
#[cfg(doc)]
use super::Resolved;
#[cfg(doc)]
use crate::ion::bca::{ElectronicLoss, MeanFreePath};
#[cfg(doc)]
use crate::ion::stopping::none::NoStopping;

/// `[beam]`: species, energy and direction.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BeamSpec {
    /// Element symbol of the projectile, e.g. `"B"`.
    pub ion: String,
    /// Projectile mass, u. Default: the standard atomic weight.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mass_amu: Option<f64>,
    /// Incident kinetic energy, eV. Exactly one of `energy_ev` and
    /// [`spectrum`](Self::spectrum) is given.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub energy_ev: Option<f64>,
    /// A weighted list of primary energies (a recoil, or PKA, spectrum):
    /// each history draws its energy from one line, with probability
    /// proportional to the line's weight. Mutually exclusive with
    /// `energy_ev`; static ion runs only.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spectrum: Option<Vec<SpectrumLine>>,
    /// Polar angle of incidence from the surface normal, degrees, in `[0, 90)`.
    #[serde(default)]
    pub tilt_deg: f64,
    /// Azimuth of the incidence plane about the normal, degrees.
    #[serde(default)]
    pub azimuth_deg: f64,
    /// Angular spread about the nominal direction (optional; static ion runs
    /// only). Absent: every primary has the nominal direction.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub divergence: Option<DivergenceSpec>,
}

/// One line of a `[beam]` `spectrum`: a primary energy and its weight.
///
/// ```toml
/// [[beam.spectrum]]
/// energy_ev = 1000.0
/// weight = 3.0
/// ```
///
/// Weights are relative (normalised over the list when resolved).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SpectrumLine {
    /// Primary kinetic energy, eV.
    pub energy_ev: f64,
    /// Relative weight; finite and positive.
    pub weight: f64,
}

/// `[beam.divergence]`: the beam's angular spread about its nominal
/// direction, angles in degrees. Selected by `model`:
///
/// ```toml
/// [beam.divergence]
/// model = "gaussian"      # sigma_deg: standard deviation per plane
/// sigma_deg = 0.05
/// # model = "uniform-cone" # half_angle_deg: cone half-angle
/// # half_angle_deg = 0.1
/// ```
///
/// A Gaussian `sigma_deg` is the standard deviation of the angular deviation
/// in each of two orthogonal planes through the nominal direction (the polar
/// deviation is then Rayleigh distributed); it is not a cone width. A
/// uniform cone is uniform in solid angle out to `half_angle_deg`. See
/// [`crate::ion::crystal::Divergence`] for the laws. The sampled distribution
/// is conditioned on directions into the target ("inward-conditioned"), and
/// widths are limited to [`MAX_DIVERGENCE_DEG`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "model", rename_all = "kebab-case", deny_unknown_fields)]
pub enum DivergenceSpec {
    /// Gaussian divergence, standard deviation per plane.
    Gaussian {
        /// Standard deviation per plane, degrees, in `[0, 10]`.
        sigma_deg: f64,
    },
    /// Uniform in solid angle within a cone.
    UniformCone {
        /// Cone half-angle, degrees, in `[0, 10]`.
        half_angle_deg: f64,
    },
}

/// Largest accepted divergence width, degrees (Gaussian `sigma_deg` or cone
/// `half_angle_deg`). The Gaussian law is a small-angle reading (plane
/// angles), and the inward conditioning is documented for small spreads; a
/// bound of 10 degrees is a front-end limit, not a physical constant.
pub const MAX_DIVERGENCE_DEG: f64 = 10.0;

/// A material given by name or inline.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(untagged)]
pub enum MaterialRef {
    /// A key of `[materials]`, or else an element symbol (a pure element at
    /// its tabulated density).
    Name(String),
    /// An inline material table.
    Inline(MaterialSpec),
}

impl<'de> Deserialize<'de> for MaterialRef {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        struct V;
        impl<'de> Visitor<'de> for V {
            type Value = MaterialRef;
            fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
                f.write_str("a material name (string) or an inline material table")
            }
            fn visit_str<E: de::Error>(self, s: &str) -> Result<MaterialRef, E> {
                Ok(MaterialRef::Name(s.to_owned()))
            }
            fn visit_map<A: MapAccess<'de>>(self, m: A) -> Result<MaterialRef, A::Error> {
                MaterialSpec::deserialize(de::value::MapAccessDeserializer::new(m))
                    .map(MaterialRef::Inline)
            }
        }
        d.deserialize_any(V)
    }
}

/// One finite layer, front to back.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LayerSpec {
    /// The layer material.
    pub material: MaterialRef,
    /// Thickness, nm.
    pub thickness_nm: f64,
}

/// `[target]`: finite layers front to back, then an optional semi-infinite
/// substrate; or CSG solids (`[[target.solids]]`); or a voxel grid
/// (`[target.voxels]`); or triangle meshes (`[[target.meshes]]`). Exactly one
/// of these four kinds must be given.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TargetSpec {
    /// Finite layers, front first.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub layers: Vec<LayerSpec>,
    /// Semi-infinite substrate behind the layers. Without one the target has
    /// a back face and particles can be transmitted.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub substrate: Option<MaterialRef>,
    /// CSG solids, in listing order. Not allowed together with `layers`,
    /// `substrate`, `[[crystal]]` or `[dynamic]`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub solids: Vec<SolidSpec>,
    /// A regular 3D grid of voxels. Not allowed together with any other
    /// target kind, `[[crystal]]` or `[dynamic]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub voxels: Option<VoxelTargetSpec>,
    /// Closed STL/OBJ triangle meshes, in listing order (the first listed
    /// owns an overlap). Not allowed together with any other target kind,
    /// `[[crystal]]` or `[dynamic]`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub meshes: Vec<MeshSpec>,
}

/// The largest number of voxels a `[target.voxels]` grid may have.
///
/// Every voxel is a region: it has its own accumulators in every tally held in
/// memory during the run, and its own record in the summary's `target[]`. The
/// limit is checked on `dims` before any cell is allocated.
pub const MAX_TARGET_VOXELS: usize = 10_000;

/// The largest `voxels * tally.depth_bins` of an ion run on a voxel target.
///
/// Every voxel of an ion tally holds a depth histogram of `tally.depth_bins`
/// counts (8 bytes each), and a run holds up to four tallies per thread, so
/// this bounds one tally's histograms to 32 MB.
pub const MAX_TARGET_VOXEL_DEPTH_BINS: usize = 4_000_000;

/// The largest total size of the material records a voxel target repeats per
/// voxel (the sum over voxels of the record's `Debug` text), bytes.
pub const MAX_TARGET_VOXEL_MATERIAL_BYTES: usize = 32 << 20;

/// The same bound for the per-region table identities and provenance of an
/// electron run, which are longer than a material record.
pub const MAX_ELECTRON_REGION_METADATA_BYTES: usize = 128 << 20;

/// `[target.voxels]`: a box `[0, nx hx] x [0, ny hy] x [0, nz hz]` of equal
/// voxels, `x` the depth, with voxel `(i, j, k)` at flat index
/// `i + nx (j + ny k)` (`x` fastest). The `x` faces are always vacuum.
///
/// Every voxel holds one entry of `materials`; there is no empty voxel. All
/// voxels start as `materials[0]`, or as `cells` says, and each of `boxes` is
/// then painted over them in order.
///
/// ```toml
/// [target.voxels]
/// dims = [20, 4, 4]
/// spacing_nm = [5.0, 25.0, 25.0]
/// boundary_y = "periodic"
/// materials = ["Si", "C"]
/// [[target.voxels.boxes]]     # the first four slices are carbon
/// material = 1
/// lo = [0, 0, 0]
/// hi = [4, 4, 4]
/// ```
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct VoxelTargetSpec {
    /// Voxel counts `[nx, ny, nz]`.
    pub dims: [usize; 3],
    /// Voxel edge lengths `[hx, hy, hz]`, nm.
    pub spacing_nm: [f64; 3],
    /// What happens at the `y` faces.
    #[serde(default)]
    pub boundary_y: BoundaryKind,
    /// What happens at the `z` faces.
    #[serde(default)]
    pub boundary_z: BoundaryKind,
    /// The material palette; `cells` and `boxes` index into it.
    pub materials: Vec<MaterialRef>,
    /// The palette index of every voxel, in flat order. Default: all 0.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cells: Option<Vec<u32>>,
    /// Index-space boxes painted over the grid, in order.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub boxes: Vec<VoxelBoxSpec>,
}

/// One `[[target.voxels.boxes]]` entry: the voxels with
/// `lo[a] <= index[a] < hi[a]` on every axis take palette entry `material`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct VoxelBoxSpec {
    /// Index into `target.voxels.materials`.
    pub material: u32,
    /// First voxel index `[i, j, k]` of the box.
    pub lo: [usize; 3],
    /// One past the last voxel index of the box, on each axis.
    pub hi: [usize; 3],
}

/// A lateral boundary of a voxel grid.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum BoundaryKind {
    /// The particle leaves the target.
    #[default]
    Vacuum,
    /// The particle re-enters at the opposite face.
    Periodic,
}

/// One `[[target.meshes]]` entry: a closed triangle mesh filled with one
/// material.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MeshSpec {
    /// The solid's material.
    pub material: MaterialRef,
    /// The mesh file, relative to the input's directory: `.stl` (binary or
    /// ASCII) or `.obj`.
    pub file: String,
    /// The length of one file unit, nm (`1.0` for a file written in nm,
    /// `1000.0` for micrometres).
    pub unit_nm: f64,
}

/// One `[[target.solids]]` entry: a material and a shape, selected by the
/// `shape` key (`cuboid`, `cylinder`, `half_space`, or the combinations
/// `union`, `intersection`, `difference`). Lengths are in nm.
///
/// **Listing order is priority order**: where solids overlap, the first
/// listed owns the space, so a mask listed before the block it patterns cuts
/// into it.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "shape", rename_all = "kebab-case", deny_unknown_fields)]
pub enum SolidSpec {
    /// The axis-aligned box `[lo_nm, hi_nm]` (each `lo_nm[k] < hi_nm[k]`).
    Cuboid {
        /// The solid's material.
        material: MaterialRef,
        /// Lower corner, nm.
        lo_nm: [f64; 3],
        /// Upper corner, nm.
        hi_nm: [f64; 3],
    },
    /// A finite cylinder with flat end caps, along `axis` from `base_nm`.
    Cylinder {
        /// The solid's material.
        material: MaterialRef,
        /// Centre of the first end cap, nm.
        base_nm: [f64; 3],
        /// Direction of the axis (any non-zero length; normalised).
        axis: [f64; 3],
        /// Radius, nm.
        radius_nm: f64,
        /// Length along the axis, nm.
        height_nm: f64,
    },
    /// The half-space `{p : normal . p <= offset_nm}`, with `normal` its
    /// outward direction (any non-zero length; normalised, so `offset_nm` is
    /// the plane's signed distance from the origin in nm). Unbounded on its
    /// own: bound it with `intersection` (or `difference`), or it is an
    /// error.
    #[serde(rename = "half_space")]
    HalfSpace {
        /// The solid's material.
        material: MaterialRef,
        /// Outward normal direction (any non-zero length; normalised).
        normal: [f64; 3],
        /// Signed distance of the plane from the origin along the normalised
        /// normal, nm.
        offset_nm: f64,
    },
    /// Points inside every operand (at least one). Bounds a half-space.
    Intersection {
        /// The solid's material.
        material: MaterialRef,
        /// The intersected shapes.
        of: Vec<SolidShape>,
    },
    /// Points inside `keep` and not inside `cut`.
    Difference {
        /// The solid's material.
        material: MaterialRef,
        /// The shape kept.
        keep: Box<SolidShape>,
        /// The shape cut away.
        cut: Box<SolidShape>,
    },
    /// Points inside any operand (at least one).
    Union {
        /// The solid's material.
        material: MaterialRef,
        /// The united shapes.
        of: Vec<SolidShape>,
    },
}

impl SolidSpec {
    /// The entry's material reference.
    pub fn material(&self) -> &MaterialRef {
        match self {
            Self::Cuboid { material, .. }
            | Self::Cylinder { material, .. }
            | Self::HalfSpace { material, .. }
            | Self::Intersection { material, .. }
            | Self::Difference { material, .. }
            | Self::Union { material, .. } => material,
        }
    }

    /// The entry's shape without its material: what the engine's
    /// [`Csg`](crate::geometry::Csg) tree is built from.
    pub fn shape(&self) -> SolidShape {
        match self {
            Self::Cuboid { lo_nm, hi_nm, .. } => SolidShape::Cuboid {
                lo_nm: *lo_nm,
                hi_nm: *hi_nm,
            },
            Self::Cylinder {
                base_nm,
                axis,
                radius_nm,
                height_nm,
                ..
            } => SolidShape::Cylinder {
                base_nm: *base_nm,
                axis: *axis,
                radius_nm: *radius_nm,
                height_nm: *height_nm,
            },
            Self::HalfSpace {
                normal, offset_nm, ..
            } => SolidShape::HalfSpace {
                normal: *normal,
                offset_nm: *offset_nm,
            },
            Self::Intersection { of, .. } => SolidShape::Intersection { of: of.clone() },
            Self::Difference { keep, cut, .. } => SolidShape::Difference {
                keep: keep.clone(),
                cut: cut.clone(),
            },
            Self::Union { of, .. } => SolidShape::Union { of: of.clone() },
        }
    }
}

/// A shape of a `[[target.solids]]` entry without its material: the leaves
/// and combinations a solid's `shape` (or an operand of `union`,
/// `intersection` or `difference`) is built from. The same shapes as
/// [`SolidSpec`]; see there for the keys and the bounds rules.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "shape", rename_all = "kebab-case", deny_unknown_fields)]
pub enum SolidShape {
    /// The axis-aligned box `[lo_nm, hi_nm]`.
    Cuboid {
        /// Lower corner, nm.
        lo_nm: [f64; 3],
        /// Upper corner, nm.
        hi_nm: [f64; 3],
    },
    /// A finite cylinder with flat end caps.
    Cylinder {
        /// Centre of the first end cap, nm.
        base_nm: [f64; 3],
        /// Direction of the axis (any non-zero length; normalised).
        axis: [f64; 3],
        /// Radius, nm.
        radius_nm: f64,
        /// Length along the axis, nm.
        height_nm: f64,
    },
    /// The half-space `{p : normal . p <= offset_nm}`.
    #[serde(rename = "half_space")]
    HalfSpace {
        /// Outward normal direction (any non-zero length; normalised).
        normal: [f64; 3],
        /// Signed distance of the plane from the origin along the normalised
        /// normal, nm.
        offset_nm: f64,
    },
    /// Points inside every operand (at least one).
    Intersection {
        /// The intersected shapes.
        of: Vec<SolidShape>,
    },
    /// Points inside `keep` and not inside `cut`.
    Difference {
        /// The shape kept.
        keep: Box<SolidShape>,
        /// The shape cut away.
        cut: Box<SolidShape>,
    },
    /// Points inside any operand (at least one).
    Union {
        /// The united shapes.
        of: Vec<SolidShape>,
    },
}

/// Screening function choice.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum PotentialChoice {
    /// [`Screening::ZblUniversal`].
    #[default]
    Zbl,
    /// [`Screening::KrC`].
    KrC,
    /// [`Screening::Moliere`].
    Moliere,
    /// [`Screening::LenzJensen`].
    LenzJensen,
}

impl PotentialChoice {
    /// The engine's screening function.
    pub fn screening(self) -> Screening {
        match self {
            Self::Zbl => Screening::ZblUniversal,
            Self::KrC => Screening::KrC,
            Self::Moliere => Screening::Moliere,
            Self::LenzJensen => Screening::LenzJensen,
        }
    }
}

/// Screening length choice.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum LengthChoice {
    /// [`ScreeningLength::Universal`].
    Universal,
    /// [`ScreeningLength::Firsov`].
    Firsov,
    /// [`ScreeningLength::Lindhard`].
    Lindhard,
}

impl LengthChoice {
    pub(super) fn from_length(l: ScreeningLength) -> Self {
        match l {
            ScreeningLength::Universal => Self::Universal,
            ScreeningLength::Firsov => Self::Firsov,
            ScreeningLength::Lindhard => Self::Lindhard,
        }
    }

    /// The engine's screening length.
    pub fn length(self) -> ScreeningLength {
        match self {
            Self::Universal => ScreeningLength::Universal,
            Self::Firsov => ScreeningLength::Firsov,
            Self::Lindhard => ScreeningLength::Lindhard,
        }
    }
}

/// `[stopping]`: user-supplied electronic stopping tables.
///
/// ```toml
/// [stopping]
/// tables = ["tables/b_in_si.toml"]
/// ```
///
/// Each entry is a file in the [`StoppingTable`] format (one ion and target
/// element, `eV 1e-15 cm^2` per atom, mandatory `provenance`). Relative paths
/// resolve against the directory of the input file. A table replaces the
/// `[physics] stopping` model for the (ion, target element) pair it declares;
/// every other pair uses the `[physics] stopping` model. Queries outside a
/// table's energy range are errors, never extrapolated.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StoppingSpec {
    /// Paths of table files, one per (ion, target element) pair.
    #[serde(default)]
    pub tables: Vec<String>,
    /// Path of an SRIM coefficient file ([`SrimStopping`]); required with
    /// `physics.stopping = "srim"` and rejected otherwise. Resolves against
    /// the directory of the input file.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub srim_data: Option<String>,
}

impl StoppingSpec {
    /// No tables and no SRIM data file declared.
    pub fn is_empty(&self) -> bool {
        self.tables.is_empty() && self.srim_data.is_none()
    }
}

/// An SRIM coefficient file after loading, with what a run record needs to
/// identify the exact file.
#[derive(Debug, Clone)]
pub struct LoadedSrimData {
    /// The file's provenance record (path as written in the input, resolved
    /// path, SHA-256).
    pub file: DataFile,
    /// The validated coefficients.
    pub model: SrimStopping,
}

/// A user stopping table after loading, with what a run record needs to
/// identify the exact file.
#[derive(Debug, Clone)]
pub struct LoadedStoppingTable {
    /// The file's provenance record (path as written in the input, resolved
    /// path, SHA-256).
    pub file: DataFile,
    /// The validated table.
    pub table: StoppingTable,
}

/// Electronic stopping choice.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum StoppingChoice {
    /// Lindhard-Scharff, all loss nonlocal along the free flight.
    #[default]
    LindhardScharff,
    /// Bethe-Bloch (bare charge, Bloch-rule mean excitation energy), all loss
    /// nonlocal. Only meaningful well above the Lindhard-Scharff regime.
    BetheBloch,
    /// Equipartition of Lindhard-Scharff: half nonlocal, half local at each
    /// collision by Oen-Robinson ([`ElectronicLoss::EquipartitionLsOr`]).
    EquipartitionLsOr,
    /// SRIM-data-sourced stopping ([`SrimStopping`]): the published
    /// coefficient fit, with coefficients read from the file named by
    /// `stopping.srim_data`, all loss nonlocal. Output is SRIM-data-sourced:
    /// agreement with SRIM is consistency, not independent validation.
    Srim,
    /// No electronic stopping ([`NoStopping`]): nuclear loss only. For
    /// like-for-like transport comparisons against codes run with electronic
    /// stopping off, and for nuclear-only studies; not a realistic setting.
    /// `[stopping]` tables still serve the pairs they declare.
    None,
}

/// Free-path convention.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum FreePathChoice {
    /// [`MeanFreePath::Constant`].
    #[default]
    Constant,
    /// [`MeanFreePath::EnergyDependent`]; needs `min_cm_angle_deg`.
    EnergyDependent,
}

/// Electronic energy-loss straggling of the BCA's nonlocal loss.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum StragglingChoice {
    /// No straggling: every free flight loses exactly the mean electronic
    /// loss, and the engine draws nothing for it.
    #[default]
    None,
    /// Bohr's (1948) variance, non-relativistic. Valid at high energy,
    /// `v >> v0 Z1^(2/3)`; an overestimate below about 1 MeV/u
    /// ([`crate::ion::stopping::straggling`]).
    Bohr,
    /// Bohr's variance with the relativistic factor
    /// `(1 - beta^2/2) / (1 - beta^2)` (Bethe and Livingston 1937; Fano 1963).
    BohrRelativistic,
}

impl StragglingChoice {
    /// The default `None`: the echoed input omits the key, so a run with the
    /// default echoes exactly as before the option existed.
    pub fn is_none(&self) -> bool {
        matches!(self, StragglingChoice::None)
    }
}

/// Per-element energy overrides, eV.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EnergyOverride {
    /// Displacement energy `E_d`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub e_d_ev: Option<f64>,
    /// Lattice binding energy `E_b`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub e_b_ev: Option<f64>,
    /// Surface binding energy `E_s`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub e_s_ev: Option<f64>,
}

fn default_true() -> bool {
    true
}

/// `[physics]`: model choices, cutoffs and energy overrides.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PhysicsSpec {
    /// Screening function. Default `"zbl"`.
    #[serde(default)]
    pub potential: PotentialChoice,
    /// Screening length. Default: the length conventionally paired with the
    /// screening function ([`Screening::default_length`]); filled in on
    /// resolution and echoed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub screening_length: Option<LengthChoice>,
    /// Electronic stopping. Default `"lindhard-scharff"`.
    #[serde(default)]
    pub stopping: StoppingChoice,
    /// Free-path convention. Default `"constant"`.
    #[serde(default)]
    pub free_path: FreePathChoice,
    /// Smallest centre-of-mass deflection treated as a collision, degrees;
    /// required with `free_path = "energy-dependent"`, rejected otherwise.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_cm_angle_deg: Option<f64>,
    /// Electronic energy-loss straggling of the nonlocal loss. Default
    /// `"none"`: every free flight loses the mean electronic loss and no
    /// random draw is made. `"bohr"` (or `"bohr-relativistic"`) draws the
    /// fluctuation of the accumulated loss once per path segment, from a
    /// Gaussian with the Bohr variance accumulated over that segment
    /// ([`crate::ion::stopping::straggling`]); the draw is clamped so a
    /// history never gains energy (see there for the closing criterion).
    #[serde(default, skip_serializing_if = "StragglingChoice::is_none")]
    pub straggling: StragglingChoice,
    /// Weak collisions per collision step, `0..=3`
    /// ([`crate::ion::bca::BcaConfig::weak_collisions`]); constant free path
    /// only. Default 0.
    #[serde(default, skip_serializing_if = "is_zero_u8")]
    pub weak_collisions: u8,
    /// The primary stops below this energy, eV. Required.
    pub primary_cutoff_ev: f64,
    /// Recoils stop below this energy, eV. Required. Keep it below the
    /// smallest `E_s` when sputtering matters.
    pub recoil_cutoff_ev: f64,
    /// Follow displaced atoms as full cascades. Default `true`.
    #[serde(default = "default_true")]
    pub follow_recoils: bool,
    /// Planar surface barrier for the beam species, eV. Default 0.
    #[serde(default)]
    pub primary_surface_binding_ev: f64,
    /// `E_d`/`E_b`/`E_s` overrides by element symbol, applied to that element
    /// in every layer after the material's own values (so they win).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub energies: BTreeMap<String, EnergyOverride>,
    /// Opt-in phenomenological calibration: `"none"` (default) or the name of
    /// a versioned factor set ([`TuningSet`]). Not a published model choice.
    /// See [`TuningSet`] for what it scales and where it applies.
    #[serde(default = "default_tuning", skip_serializing_if = "is_no_tuning")]
    pub tuning: String,
}

/// The `tuning` value that leaves the physics untouched.
pub const NO_TUNING: &str = "none";

fn default_tuning() -> String {
    NO_TUNING.to_string()
}

fn is_no_tuning(s: &String) -> bool {
    s == NO_TUNING
}

/// A named, immutable, versioned set of phenomenological surface-binding
/// energy multipliers (the pilot of the opt-in "experiment-tuned" mode).
///
/// This is calibration, not a published model choice: the factors stand for
/// the uncertain planar-barrier convention (`E_s` = cohesive energy). Each
/// record names its measured source data and fit recipe in `provenance`
/// (and in `docs/data-provenance.md`). Rules, all enforced on resolution:
///
/// - Only `[physics] tuning = "<name>"` selects a set; omission and `"none"`
///   change nothing, and the echoed input is then identical to an untuned one.
/// - A factor multiplies the *resolved* `E_s` of its element (the explicit
///   `[physics.energies]` / material value if present, else the elemental
///   default), exactly once per layer component, after overrides. The global
///   element table and the collision algorithm are never touched.
/// - Pilot scope: ion runs on single-element layers only, with a beam species
///   the set was fitted for ([`TuningSet::ions`]) and a target element the set
///   lists. Compounds, a `[dynamic]` target, other beams, unlisted elements and
///   electron input are rejected. A beam energy outside the fitted range or a
///   tilted beam is allowed but warned about (an extrapolation).
/// - Both the original and the effective energies are reported in
///   `summary.json` (`physics.tuning`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TuningSet {
    /// Name used in `[physics] tuning`. Names are never reused: a new version
    /// ships under a new name, so a name always selects the same factors.
    pub name: &'static str,
    /// Version of this set; a changed factor is a new version, never an edit.
    pub version: u32,
    /// Beam species (element symbols) the factors were fitted for.
    pub ions: &'static [&'static str],
    /// Beam energies (eV, inclusive) the fit data covered, at normal incidence.
    pub energy_range_ev: (f64, f64),
    /// `E_s` multiplier by element symbol; a target element not listed is
    /// rejected.
    pub e_s_factors: &'static [(&'static str, f64)],
    /// Source measurements and fit procedure, in one line.
    pub provenance: &'static str,
}

/// `es-sputter-ar-v1`: one `E_s` multiplier per element for Ar sputtering of
/// Si, Cu, Ag and Au, fitted by `validation/experiments/run.py --fit-tuning`
/// to measured yields only (the sets in `validation/data/sputtering/`, each
/// cited to its original publication in `docs/data-provenance.md`), with a
/// held-out evaluation in `validation/experiments/tuning_results.json`.
///
/// Phenomenological calibration, not a published value: the factors absorb
/// whatever the untuned matched problem misses (not shown to be `E_s` itself)
/// and were fitted under those matched settings (ZBL, Lindhard-Scharff,
/// constant free path, `E_d` = untuned `E_s`, `E_b` = 0, cutoffs 2 / 1 eV,
/// no weak collisions); their transfer to other settings is untested.
pub const ES_SPUTTER_AR_V1: TuningSet = TuningSet {
    name: "es-sputter-ar-v1",
    version: 1,
    ions: &["Ar"],
    energy_range_ev: (196.0, 10020.0),
    e_s_factors: &[("Si", 0.65), ("Cu", 0.55), ("Ag", 0.30), ("Au", 0.45)],
    provenance: "E_s multipliers fitted to measured Ar sputter yields (validation/data/sputtering, \
                 training sets only; held-out sets scored separately) by validation/experiments/run.py \
                 --fit-tuning; record: validation/experiments/tuning_results.json, docs/data-provenance.md \
                 (Tuning factor sets); issue #80",
};

/// The sets that ship with the engine. Each has a reproducible fit record and
/// a held-out evaluation (`docs/data-provenance.md`, "Tuning factor sets").
pub const TUNING_SETS: &[TuningSet] = &[ES_SPUTTER_AR_V1];

/// One component's tuning, as applied.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct TunedEnergy {
    /// Index into [`Resolved::layers`].
    pub layer: usize,
    /// Element symbol.
    pub element: String,
    /// Resolved `E_s` before the factor, eV.
    pub e_s_original_ev: f64,
    /// The multiplier (1 when the set has no entry for the element).
    pub factor: f64,
    /// `E_s` used by the run, eV.
    pub e_s_effective_ev: f64,
}

/// What a tuning set did to a run; present in [`Resolved`] only when enabled.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct TuningReport {
    /// Set name.
    pub set: String,
    /// Set version.
    pub version: u32,
    /// The set's provenance line.
    pub provenance: String,
    /// Always `"surface-binding-energy"` in the pilot.
    pub quantity: &'static str,
    /// Per layer component.
    pub components: Vec<TunedEnergy>,
}

/// Cubic lattice preset of a `[[crystal]]` assignment. Each maps to a cited
/// preset of [`crate::ion::crystal::Lattice`] (sources and lattice constants:
/// `docs/crystal-orientation.md`, `docs/data-provenance.md`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CrystalPreset {
    /// Diamond-structure silicon ([`crate::ion::crystal::Lattice::silicon`]).
    #[serde(rename = "Si")]
    Si,
    /// Diamond-structure germanium.
    #[serde(rename = "Ge")]
    Ge,
    /// Zincblende gallium arsenide.
    #[serde(rename = "GaAs")]
    GaAs,
    /// Zincblende cubic silicon carbide.
    #[serde(rename = "3C-SiC")]
    SiC3C,
}

impl CrystalPreset {
    /// The preset's name as written in the input.
    pub fn name(self) -> &'static str {
        match self {
            Self::Si => "Si",
            Self::Ge => "Ge",
            Self::GaAs => "GaAs",
            Self::SiC3C => "3C-SiC",
        }
    }

    /// The engine's lattice.
    pub fn lattice(self) -> crate::ion::crystal::Lattice {
        use crate::ion::crystal::Lattice;
        match self {
            Self::Si => Lattice::silicon(),
            Self::Ge => Lattice::germanium(),
            Self::GaAs => Lattice::gallium_arsenide(),
            Self::SiC3C => Lattice::silicon_carbide_3c(),
        }
    }

    /// The cited default Debye temperature, K
    /// ([`crate::ion::crystal::debye`]).
    pub fn default_debye_temperature_k(self) -> f64 {
        use crate::ion::crystal::debye::*;
        match self {
            Self::Si => THETA_D_SI,
            Self::Ge => THETA_D_GE,
            Self::GaAs => THETA_D_GAAS,
            Self::SiC3C => THETA_D_3C_SIC,
        }
    }
}

/// `thermal` of a `[[crystal]]`: Debye-model vibration of the lattice atoms
/// ([`crate::ion::bca::Thermal`]). Absent: a static, perfect lattice.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CrystalThermalSpec {
    /// Target temperature, K (finite, `>= 0`). Sets the vibration amplitude
    /// only; the lattice constant is not expanded.
    pub temperature_k: f64,
    /// Debye temperature, K (finite, positive). Default: the preset's cited
    /// value ([`CrystalPreset::default_debye_temperature_k`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub debye_temperature_k: Option<f64>,
}

/// `[[crystal]]`: one cubic crystal filling some stack layers; every layer
/// not named stays amorphous. Several entries may describe different
/// crystals in different layers.
///
/// ```toml
/// [[crystal]]
/// layers = [0]          # indices into the stack: finite layers, then the substrate
/// preset = "Si"
/// normal = [0, 0, 1]    # (hkl), inward surface normal
/// reference = [0, 1, 0] # [uvw] in the surface plane: the zero of the azimuth
/// ```
///
/// The beam's `tilt_deg` and `azimuth_deg` are the engine's tilt and twist
/// (`docs/crystal-orientation.md`); there is no second beam direction.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CrystalSpec {
    /// Stack layer indices (front to back; the substrate is the last index)
    /// filled by this crystal.
    pub layers: Vec<usize>,
    /// Lattice preset.
    pub preset: CrystalPreset,
    /// Miller indices `(hkl)` of the surface plane; the inward normal.
    pub normal: [i32; 3],
    /// Direction `[uvw]` in the surface plane (`h u + k v + l w = 0`) that is
    /// lab `+y` at zero wafer rotation. Required: the azimuth has no hidden
    /// zero.
    pub reference: [i32; 3],
    /// Wafer rotation about the surface normal, degrees. Default 0.
    #[serde(default)]
    pub wafer_rotation_deg: f64,
    /// Thermal vibration. Default: static lattice.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thermal: Option<CrystalThermalSpec>,
    /// Largest partner impact parameter, nm. Default: the nearest-neighbour
    /// distance.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub p_max_nm: Option<f64>,
    /// Largest path distance between simultaneous partners, nm. Default: 5 %
    /// of the nearest-neighbour distance.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub q_max_nm: Option<f64>,
    /// Length of one search segment, nm (speed only). Default: the lattice
    /// constant.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub search_length_nm: Option<f64>,
}

/// `[run]`: history count, seed and threads.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RunSpec {
    /// Number of primary ions (histories).
    pub ions: u64,
    /// Run seed. Results depend only on the seed and the input, never on the
    /// thread count.
    pub seed: u64,
    /// Worker threads. Default: all available cores. Does not change results,
    /// so it is not part of the echoed input.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub threads: Option<usize>,
}

/// Volume-relaxation convention of a dynamic run
/// ([`crate::ion::dynamic::Relaxation`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum RelaxationChoice {
    /// Ideal mixing of atomic volumes; every element at its elemental solid
    /// volume unless `atomic_volume_nm3` gives one.
    #[default]
    IdealMixing,
    /// One total atom number density for every slab; needs
    /// `number_density_cm3`.
    FixedNumberDensity,
}

pub(super) fn default_min_ions() -> u64 {
    1
}

/// `[dynamic]`: a fluence-dependent target. The run's `ions` are delivered in
/// steps; after each step the target composition is updated from the
/// transport events (module docs of [`crate::ion::dynamic`]).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DynamicSpec {
    /// Total fluence of the whole run, ions/cm². The `run.ions` histories
    /// represent it, each standing for `fluence_cm2 / ions` ions/cm².
    pub fluence_cm2: f64,
    /// Ions per step; with `max_change` set, the largest (and first) step.
    pub ions_per_step: u64,
    /// Adaptive steps: the largest relative composition change per step (see
    /// [`crate::ion::dynamic::DynamicRun`]). Absent: fixed steps.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_change: Option<f64>,
    /// Adaptive steps: the smallest step. Default 1.
    #[serde(default = "default_min_ions")]
    pub min_ions_per_step: u64,
    /// Split every finite layer into slabs at most this thick, nm. Default
    /// (absent): each layer is one slab.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub slab_nm: Option<f64>,
    /// Volume relaxation convention. Default `"ideal-mixing"`.
    #[serde(default)]
    pub relaxation: RelaxationChoice,
    /// Total atom number density, atoms/cm³ (`"fixed-number-density"` only).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub number_density_cm3: Option<f64>,
    /// Atomic volume per element symbol, nm³/atom (`"ideal-mixing"` only);
    /// overrides the elemental solid volume. Required for an element with no
    /// tabulated solid density (a gas, for example).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub atomic_volume_nm3: BTreeMap<String, f64>,
    /// Energies for elements that only enter the target during the run (the
    /// beam species, for example); an element already in a layer keeps the
    /// energies of that layer. Falls back to `[physics.energies]`, then to
    /// the element defaults.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub energies: BTreeMap<String, EnergyOverride>,
    /// Sputter erosion and surface recession: sputtered atoms are removed from
    /// the front of the target and the surface follows (see
    /// [`crate::ion::dynamic::DynamicRun`], "Erosion"). Default `false`, which
    /// keeps the surface fixed at `x = 0`.
    #[serde(default, skip_serializing_if = "is_false")]
    pub erosion: bool,
    /// Retention limit per element symbol: the largest atomic fraction of that
    /// element a slab may hold, in (0, 1); the excess is re-emitted (see
    /// [`crate::ion::dynamic::DynamicRun`], "Retention limit"). There is no
    /// default value; absent or empty: no limit.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub retention_limit: BTreeMap<String, f64>,
}

fn is_false(v: &bool) -> bool {
    !*v
}

fn is_zero_u8(v: &u8) -> bool {
    *v == 0
}

fn default_bin_nm() -> f64 {
    1.0
}
fn default_bins() -> usize {
    1000
}
fn default_lateral_bins() -> usize {
    100
}
fn default_escape_energy_bins() -> usize {
    100
}
fn default_escape_polar_bins() -> usize {
    30
}

/// `[tally]`: what the run records.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TallySpec {
    /// Depth-bin width of the stopped-primary profile, nm. Default 1.
    #[serde(default = "default_bin_nm")]
    pub depth_bin_nm: f64,
    /// Number of depth bins; the last also collects everything deeper.
    /// Default 1000.
    #[serde(default = "default_bins")]
    pub depth_bins: usize,
    /// Write the final state of every primary ion. Default `true`.
    #[serde(default = "default_true")]
    pub per_ion: bool,
    /// Bin width of the lateral (`y`, `z`) and radial profiles of stopped
    /// primaries, nm. Default 1.
    #[serde(default = "default_bin_nm")]
    pub lateral_bin_nm: f64,
    /// Lateral bins per side of the beam axis: `y` and `z` are binned over
    /// `[-lateral_bins * lateral_bin_nm, +lateral_bins * lateral_bin_nm)` and
    /// the radial distance over `[0, lateral_bins * lateral_bin_nm)`.
    /// Default 100.
    #[serde(default = "default_lateral_bins")]
    pub lateral_bins: usize,
    /// Upper edge of the escape-energy spectra, eV. Default (absent): the
    /// beam energy.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub escape_energy_max_ev: Option<f64>,
    /// Number of escape-energy bins over `[0, escape_energy_max_ev)`.
    /// Default 100.
    #[serde(default = "default_escape_energy_bins")]
    pub escape_energy_bins: usize,
    /// Number of escape polar-angle bins over `[0, 90)` degrees from the
    /// outward surface normal. Default 30.
    #[serde(default = "default_escape_polar_bins")]
    pub escape_polar_bins: usize,
    /// Also fit a dual-Pearson profile to the depth histogram. Default
    /// `false`.
    #[serde(default)]
    pub dual_pearson: bool,
    /// Also write the 3D voxel tally with per-element vacancy, interstitial
    /// and replacement maps (`[tally.voxel]`). Default: not written. Static
    /// ion runs only.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub voxel: Option<VoxelTallySpec>,
}

/// `[tally.voxel]`: the regular grid of the voxel tally
/// ([`crate::tally::VoxelTallyGrid`]). `x` is the depth. The grid is in
/// geometry coordinates, not offsets from the beam axis. Voxel `i` owns
/// `[origin + i * spacing, origin + (i + 1) * spacing)` on each axis.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct VoxelTallySpec {
    /// Corner of the first voxel `[x, y, z]`, nm.
    pub origin_nm: [f64; 3],
    /// Voxel edge lengths `[x, y, z]`, nm.
    pub spacing_nm: [f64; 3],
    /// Voxel counts `[nx, ny, nz]`.
    pub dims: [usize; 3],
}

impl Default for TallySpec {
    fn default() -> Self {
        Self {
            depth_bin_nm: default_bin_nm(),
            depth_bins: default_bins(),
            per_ion: true,
            lateral_bin_nm: default_bin_nm(),
            lateral_bins: default_lateral_bins(),
            escape_energy_max_ev: None,
            escape_energy_bins: default_escape_energy_bins(),
            escape_polar_bins: default_escape_polar_bins(),
            dual_pearson: false,
            voxel: None,
        }
    }
}
