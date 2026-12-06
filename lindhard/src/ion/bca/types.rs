//! Engine value types: the per-history error, the configuration enums, the
//! moving particle and the reusable working memory a history runs in.
//!
//! A private submodule of `ion::bca`: its public items are re-exported at
//! `lindhard::ion::bca`.

use std::collections::HashMap;

use crate::ion::stopping::StoppingError;
use crate::material::EnergyKind;
use crate::rng::ParticleRng;

use super::crystal;

/// Why a single history failed.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum HistoryError {
    /// The stopping model failed.
    #[error(transparent)]
    Stopping(#[from] StoppingError),
    /// No inward direction was drawn from the beam divergence within
    /// [`MAX_DIVERGENCE_ATTEMPTS`](super::MAX_DIVERGENCE_ATTEMPTS) attempts.
    #[error("no inward beam direction in {attempts} divergence draws")]
    BeamDivergence {
        /// Attempts made.
        attempts: u32,
    },
}

/// How free-flight lengths and the impact-parameter limit are chosen.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum MeanFreePath {
    /// Constant flight length `l = N^(-1/3)` (the mean interatomic distance)
    /// and impact parameters uniform over a disc of radius
    /// `p_max = (pi N^(2/3))^(-1/2)`, so that `N pi p_max^2 l = 1`: each flight
    /// sweeps exactly one atom's worth of target. This is the amorphous-target
    /// convention of Biersack and Haggmark, Nucl. Instrum. Methods 174 (1980)
    /// 257. To avoid every primary making its first collision at the same depth
    /// `l cos(theta_in)`, the primary's first flight is `R l` with `R` uniform
    /// in `[0, 1)`; recoils start at an atom site and fly a full `l`.
    /// Collisions with `p > p_max` are dropped unless
    /// [`BcaConfig::weak_collisions`](super::BcaConfig::weak_collisions) adds
    /// them (module docs, "Weak collisions").
    Constant,
    /// Energy-dependent free path with Poisson-distributed flight lengths.
    /// Collisions deflecting by less than `min_cm_angle_rad` (centre-of-mass)
    /// are neglected: for each element `i`, `p_i(E)` is the impact parameter at
    /// which the centre-of-mass angle equals that minimum, capped at the
    /// constant-convention `p_max` (so the free path is never shorter than
    /// `N^(-1/3)`). The mean free path is `lambda = 1 / (N pi Sum_i x_i p_i^2)`,
    /// the flight length is exponential with that mean, the partner is drawn
    /// with probability `x_i p_i^2 / Sum_j x_j p_j^2`, and `p = p_i sqrt(R)`.
    /// This is the standard cross-section cut-off treatment of a Poisson
    /// collision process (Eckstein 1991). It reduces to `Constant` (with
    /// exponential instead of fixed flight lengths) when every `p_i` hits the
    /// cap. The nuclear energy loss of the neglected small-angle collisions is
    /// dropped, so choose the minimum angle small; and since `p_i` never
    /// exceeds the constant-convention `p_max`, collisions beyond it are
    /// dropped too, as in `Constant` without weak collisions (which this
    /// variant does not support).
    EnergyDependent {
        /// Smallest centre-of-mass deflection treated as a collision, radians,
        /// in `(0, pi)`.
        min_cm_angle_rad: f64,
    },
}

/// Electronic energy-loss treatment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ElectronicLoss {
    /// All electronic loss is continuous (nonlocal) along the free flight,
    /// from the stopping model passed to [`Bca::new`](super::Bca::new).
    NonLocal,
    /// Equipartition of Lindhard-Scharff stopping: half nonlocal along the
    /// flight, half local at each collision by the Oen-Robinson
    /// impact-parameter-dependent loss evaluated at the distance of closest
    /// approach (O. S. Oen and M. T. Robinson, Nucl. Instrum. Methods 132
    /// (1976) 647; [`EquipartitionMix`](crate::ion::stopping::mix::EquipartitionMix)).
    /// The stopping model passed to [`Bca::new`](super::Bca::new) is not used
    /// in this mode. The local part is only sampled at the collisions, out to
    /// `p_max` (to `p_max sqrt(K + 1)` with
    /// [`BcaConfig::weak_collisions`](super::BcaConfig::weak_collisions) `= K`,
    /// each weak collision taking its own local loss), so where that radius is
    /// not large compared with `a / 0.3` (the decay length of the Oen-Robinson
    /// loss) the total electronic stopping is somewhat below the
    /// Lindhard-Scharff value.
    EquipartitionLsOr,
}

/// Errors from setting up or running the engine.
#[derive(Debug, thiserror::Error)]
pub enum BcaError {
    /// A beam parameter is out of range.
    #[error("invalid beam: {0}")]
    InvalidBeam(String),
    /// A configuration parameter is out of range.
    #[error("invalid configuration: {0}")]
    InvalidConfig(String),
    /// A material has an energy with no value; set it before running.
    #[error("layer {layer}: {kind} for element Z={z} is not set")]
    EnergyNotSet {
        /// Material index (the layer index for a stack).
        layer: usize,
        /// Atomic number.
        z: u8,
        /// Which energy.
        kind: EnergyKind,
    },
    /// The stopping model failed during a history (for example a user table
    /// queried outside its range). `index` is the lowest failing history.
    #[error("history {index}: {source}")]
    Stopping {
        /// Primary index.
        index: u64,
        /// The model error.
        source: StoppingError,
    },
    /// Beam divergence produced no inward direction within the attempt
    /// bound ([`MAX_DIVERGENCE_ATTEMPTS`](super::MAX_DIVERGENCE_ATTEMPTS)).
    /// `index` is the lowest failing history.
    #[error("history {index}: no inward beam direction in {attempts} divergence draws")]
    BeamDivergence {
        /// Primary index.
        index: u64,
        /// Attempts made.
        attempts: u32,
    },
}

/// A moving or stopped particle.
#[derive(Debug, Clone, PartialEq)]
pub struct Particle {
    /// Species index: 0 is the beam species, then the target elements in
    /// order of first appearance in the stack.
    pub species: usize,
    /// Atomic number.
    pub z: u8,
    /// Mass, u.
    pub mass_amu: f64,
    /// Kinetic energy, eV.
    pub energy_ev: f64,
    /// Position `[x, y, z]`, m.
    pub pos: [f64; 3],
    /// Unit direction.
    pub dir: [f64; 3],
    /// Index of the region the particle is in: the layer of a stack, the flat
    /// voxel index of a voxel grid (see
    /// [`Geometry`](crate::geometry::Geometry)).
    pub layer: usize,
    /// Region the particle started in: the entry region of a primary, the
    /// region of the displacing collision for a recoil. Unlike `layer` it does
    /// not change as the particle moves, so a tally that sees the particle
    /// leave can tell where the atom came from.
    pub origin_layer: usize,
    /// 0 for the primary, parent's generation + 1 for recoils.
    pub generation: u32,
}

impl Particle {
    /// True for the beam particle of a history.
    pub fn is_primary(&self) -> bool {
        self.generation == 0
    }
}

/// Per-flight scratch space for the per-element `p_max` and partner weights.
#[derive(Default)]
pub(super) struct Scratch {
    pub(super) p_max: Vec<f64>,
    pub(super) cum: Vec<f64>,
    /// Crystal flight model: the lattice sites found by the last search, the
    /// sites hit by the previous collision, and the partners of the current
    /// collision step.
    pub(super) cands: Vec<crystal::Candidate>,
    pub(super) last: Vec<crystal::SiteId>,
    pub(super) targets: Vec<crystal::Partner>,
    /// Thermal crystals: the static site of each entry of `cands` (whose
    /// positions are displaced), a sort buffer, and the displacements of the
    /// sites met on the current flight line (`displaced_line`: crystal and
    /// direction bits), with the buffer that replaces them after a search.
    pub(super) homes: Vec<[f64; 3]>,
    pub(super) encounter: Vec<(crystal::Candidate, [f64; 3])>,
    pub(super) displaced: HashMap<crystal::SiteId, [f64; 3]>,
    pub(super) displaced_next: HashMap<crystal::SiteId, [f64; 3]>,
    pub(super) displaced_line: Option<(usize, [u64; 3])>,
}

impl Scratch {
    /// Forget the displaced sites: the next crystal search starts a new
    /// encounter.
    pub(super) fn new_line(&mut self) {
        self.displaced.clear();
        self.displaced_line = None;
    }
}

/// Reusable working memory for
/// [`Bca::history_in`](super::Bca::history_in): the stack of particles still
/// to be followed and the per-flight scratch. A history that runs in buffers
/// which have already seen a cascade as large allocates nothing, so a worker
/// thread allocates only while its buffers grow to the largest cascade it
/// meets, not per history and not per collision.
#[derive(Default)]
pub struct HistoryBuffers {
    pub(super) pending: Vec<Particle>,
    pub(super) scratch: Scratch,
    /// Crystal regions: this history's random lattice translation per
    /// crystal (empty when there are none).
    pub(super) shifts: Vec<[f64; 3]>,
    /// Thermal crystals: this history's stream of site displacements
    /// (`None` when no crystal vibrates).
    pub(super) thermal_rng: Option<ParticleRng>,
}

// Manual: the per-history scratch space is internal and has no `Debug`.
impl std::fmt::Debug for HistoryBuffers {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("HistoryBuffers")
            .field("pending", &self.pending.len())
            .field("shifts", &self.shifts.len())
            .finish_non_exhaustive()
    }
}

impl HistoryBuffers {
    /// Empty buffers.
    pub fn new() -> Self {
        Self::default()
    }
}
