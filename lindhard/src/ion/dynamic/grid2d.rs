//! A two-dimensional (depth–lateral) dynamic target: a laterally finite beam
//! on a surface that recedes non-uniformly with fluence.
//!
//! [`DynamicRun2d`] is the 2-D counterpart of [`DynamicRun`](super::DynamicRun).
//! The target is a row of **columns** of lateral width `h`; each column is a
//! complete 1-D [`CompositionGrid`] (slabs, areal inventories, a
//! [`Relaxation`](super::Relaxation) convention, an optional immutable
//! substrate), and the **surface height profile** is one number per column,
//! the cumulative recession `R_j` of its front (m, positive into the target;
//! negative where redeposition has built the surface up). Nothing is
//! three-dimensional: the target is uniform along the third axis `z`, and a
//! column stands for the target between lateral positions `j h` and
//! `(j+1) h`. Inventories are atoms/m² of column area, so a column behaves
//! exactly as a 1-D run under the beam it receives, and with identical columns
//! under a uniform beam the run reduces to the 1-D result (see "Uniform-beam
//! limit"). Coordinates follow the engine: `x` is the depth, `y` the lateral
//! coordinate (`[0, n h]`), `z` the invariant axis. (The `x–z` plane of the
//! issue that introduced this module is the `x–y` plane here.)
//!
//! Only published descriptions of the physics were used: sputter erosion and
//! the dynamic target follow the 1-D module ([`DynamicRun`](super::DynamicRun),
//! TRIDYN, Moller and Eckstein, Nucl. Instrum. Methods B 2 (1984) 814, and
//! SDTrimSP, Mutzke et al., IPP report 2019-02). The faceted height-field
//! geometry, the redeposition rule and the local-angle rule below are this
//! crate's own statements, not taken from a published code.
//!
//! # Surface and transport geometry
//!
//! The transport geometry of a step is a
//! [`crate::geometry::Geometry`] built from the current columns. The
//! **surface** is the piecewise-linear curve through the
//! vertices `(y_j, R_j)` at the column centres `y_j = (j + 1/2) h` (extended
//! periodically, or flat beyond the first and last centre for
//! [`Boundary::Vacuum`]). Material lies at depths `x >= s(y)`. Inside column
//! `j` the layer boundaries are flat at `R_j + (cumulative slab thickness)`;
//! the top slab extends up to the surface. A particle reaching the surface
//! escapes or reflects against the **normal of the surface segment it
//! crosses**, so the angle of incidence of a primary, the surface-barrier
//! refraction and the angular distribution of sputtered atoms all follow
//! from the local surface orientation without any tabulated angular yield.
//! Column faces and layer boundaries are material events as in
//! [`VoxelGrid`](crate::geometry::VoxelGrid) (a face between columns is an
//! event even where the materials coincide; the unused part of the flight is
//! kept, as documented in [`crate::ion::bca`]).
//!
//! **Local-angle rule.** The local surface normal on a segment between two
//! neighbouring columns is that of the line through their two vertices, i.e.
//! the slope is `(R_{j+1} - R_j) / h`; at a column centre the beam's
//! incidence angle is reported ([`Step2d::incidence_rad`]) from the
//! central-difference slope `m_j = (R_{j+1} - R_{j-1}) / (2 h)`, so that
//! `cos(alpha) = (d_x - m_j d_y) / sqrt(1 + m_j^2)` for the beam direction
//! `d` (one-sided at a [`Boundary::Vacuum`] end). The yield of a column then
//! is a result of the transport against the faceted surface: it is the yield
//! at the incidence angle the primaries have on the segments they strike, and
//! the per-column yields are reported ([`Step2d::column_yield`]). This is
//! exact for flat columns and a piecewise-linear approximation of a curved
//! surface otherwise; sub-column curvature is not resolved.
//!
//! # Beam
//!
//! A lateral profile ([`BeamProfile`]) gives the relative fluence `p_j` at
//! each column centre: uniform, or Gaussian of stated full width at half
//! maximum, `p = exp(-d^2 / (2 sigma^2))` with `sigma = FWHM / (2 sqrt(2 ln 2))`
//! and `d` the (nearest-image, for a periodic axis) distance from the beam
//! centre. A column is **illuminated** if `p_j >= PROFILE_CUTOFF` (1e-4), so
//! the far tails are dropped. [`Dynamic2dConfig::fluence_m2`] is the **peak**
//! fluence (at `p = 1`), and the beam's `count` is the number of primaries
//! **per illuminated column** over the run; a primary in column `j` stands for
//! `fluence_m2 p_j / count` ions/m². All primaries of a column enter at the
//! centre of the column, so the beam's lateral resolution is the column width
//! (a wider-than-column spot is represented by many columns, not by sub-column
//! sampling). Primary `k` of column `j` draws from
//! [`stream`](crate::rng::stream)`(seed, j * count + k)`.
//!
//! # Composition changes and relaxation
//!
//! The inventory bookkeeping is that of the 1-D module and is delegated to
//! each column's [`CompositionGrid`], so both relaxation conventions
//! ([`Relaxation::IdealMixing`](super::Relaxation::IdealMixing) and
//! [`Relaxation::FixedNumberDensity`](super::Relaxation::FixedNumberDensity))
//! are supported unchanged: swelling pushes the interior and the back of a
//! column down while its front stays at `R_j`. An atom displaced in one column
//! that comes to rest in another changes both columns (lateral mixing is
//! transport, not diffusion; no surface diffusion, charging or swelling-driven
//! surface motion is modelled).
//!
//! # Erosion
//!
//! As in the 1-D module, a sputtered atom is removed from the **front of the
//! column it was displaced in** (the origin loss is cancelled and `Y_Z` atoms
//! of each element are taken slab by slab from the front, never more than the
//! column holds), and the recession of the column is the thickness the removed
//! inventory occupied under its relaxation convention. A column whose slabs
//! have all been removed is the bare substrate: the substrate is immutable, so
//! that column stops receding there (the hole has reached the substrate).
//!
//! # Redeposition
//!
//! One rule, deterministic and atom-conserving: a sputtered atom travels from
//! its exit point (position and direction after the surface refraction, as
//! reported by the transport) in a **straight line in vacuum** (no gas-phase
//! collisions) and **sticks with probability 1 where it first meets the
//! surface again**. It is then added to the top slab of the column it hit, as
//! one atom of its own element, and the front of that column rises by the
//! thickness it occupies (`R_j` decreases by the thickness the deposited
//! inventory takes under the relaxation convention, so the interfaces below
//! stay where they are). An atom whose line never meets the surface (it
//! leaves above the highest point of the profile, leaves through a
//! [`Boundary::Vacuum`] lateral end, hits a column that is bare substrate, or
//! travels more than `16 n + 16` surface segments) is lost. The rule works from
//! the exit position and direction distribution that the transport already
//! delivers; there is no sticking-coefficient or angular re-emission model.
//! Only atoms displaced from a finite slab are redeposited (an atom of the
//! substrate was never part of any inventory). Per step the run reports the
//! sputtered and redeposited atoms per metre of `z` and their ratio, the
//! redeposited fraction ([`Step2d::redeposited_fraction`]); atoms are
//! conserved: for each element the change of the total inventory of all
//! columns is the implanted atoms minus the sputtered ones plus the
//! redeposited ones.
//!
//! # Determinism
//!
//! Per column the transport is [`Bca::run_range`]; the integer tallies of each
//! column are scaled by the column's weight and summed in column order, and
//! the deltas are applied in `(column, slab, Z)` order, so a run is
//! bit-identical at any thread count. A step that covers primaries
//! `first..first + n` of each column never replays earlier indices; adaptive
//! shrinking follows the 1-D rules ([`StepPolicy`]) with the largest relative
//! change taken over all slabs of all columns. A step that makes a removal
//! exceed what a slab holds is halved down to `min_ions_per_step`, where the
//! removal is capped at what the slab holds and counted in [`Step2d::clamped`]
//! (as in the 1-D run, so inventory is not conserved for that step by up to
//! one step's worth of removal; the last atoms of a column that is being cut
//! through); a fixed policy returns the error instead.
//!
//! # Uniform-beam limit
//!
//! With identical columns, a [`BeamProfile::Uniform`] beam and a periodic
//! lateral axis, every column receives statistically the same history as a
//! 1-D run, and the surface stays flat to within the counting noise: the
//! recession and the composition–depth profile averaged over columns agree
//! with [`DynamicRun`](super::DynamicRun) within the statistical error
//! (committed test `tests/dynamic_2d.rs`). Differences at the noise level of
//! a column grow into the surface roughness a real uniform beam would also
//! develop.

use std::collections::BTreeMap;

use crate::geometry::Boundary;
use crate::ion::bca::{Bca, BcaConfig, Beam};
use crate::ion::scattering::ScatteringTable;
use crate::ion::stopping::ElectronicStopping;
use crate::tally::voxel::{VoxelTally, VoxelTallyGrid};

use super::adapter::Yields;
use super::driver::{grow, halve, initial_n, shrink, DynamicRunError, StepPolicy};
use super::profiles::{CutThrough, ProfileAccumulator, ProfileSnapshot};
use super::{CompositionGrid, DynamicError, InventoryDelta};

mod tally;
mod target;

use tally::Tally2d;
use target::ColumnTarget;

/// Columns whose relative fluence is below this are not illuminated.
pub const PROFILE_CUTOFF: f64 = 1.0e-4;

/// Lateral beam profile (relative fluence at a lateral position).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum BeamProfile {
    /// The same fluence in every column.
    Uniform,
    /// Gaussian of full width at half maximum `fwhm_m`, centred at `center_m`
    /// (lateral coordinate `y`).
    Gaussian {
        /// Centre, m.
        center_m: f64,
        /// Full width at half maximum, m, finite and positive.
        fwhm_m: f64,
    },
}

/// Settings of a 2-D run.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Dynamic2dConfig {
    /// Peak fluence (at relative fluence 1), ions/m², represented by `count`
    /// primaries per illuminated column.
    pub fluence_m2: f64,
    /// Step sizes, in primaries per illuminated column.
    pub policy: StepPolicy,
    /// Lateral beam profile.
    pub profile: BeamProfile,
    /// Behaviour at the two lateral ends. [`Boundary::Periodic`] makes the
    /// target an infinite periodic array; [`Boundary::Vacuum`] a finite strip.
    pub lateral: Boundary,
}

/// What one accepted step of a 2-D run did.
#[derive(Debug, Clone, PartialEq)]
pub struct Step2d {
    /// Step number, from 1.
    pub step: u64,
    /// Index of the first primary of the step within each column.
    pub first_index: u64,
    /// Primaries per illuminated column in the step.
    pub ions: u64,
    /// Attempts made at this `first_index`.
    pub attempts: u32,
    /// Largest relative composition change of the step over all slabs.
    pub max_change: f64,
    /// `(column, slab, element)` removals capped at what the slab held (only at
    /// the smallest step of an adaptive policy; 0 otherwise).
    pub clamped: u32,
    /// Event counts of the step, summed over the illuminated columns.
    pub yields: Yields,
    /// Surface position after the step: cumulative recession per column, m
    /// (positive into the target). This is `z_s(y)` of the issue, in depth
    /// convention.
    pub surface_m: Vec<f64>,
    /// Beam incidence angle from the local surface normal at the start of the
    /// step, per column, radians (local-angle rule, module docs).
    pub incidence_rad: Vec<f64>,
    /// Sputtered atoms per primary of the column the beam entered, per column
    /// (0 for columns that are not illuminated).
    pub column_yield: Vec<f64>,
    /// Atoms per metre of `z` sputtered in the step (from finite slabs).
    pub sputtered_atoms_per_m: f64,
    /// Atoms per metre of `z` of those that were redeposited.
    pub redeposited_atoms_per_m: f64,
    /// Beam atoms per metre of `z` that came to rest in a finite slab.
    pub implanted_atoms_per_m: f64,
    /// Atoms that left through a lateral end (a [`Boundary::Vacuum`] axis):
    /// primaries and recoils, event count.
    pub lateral_escapes: u64,
}

impl Step2d {
    /// Redeposited over sputtered atoms in this step (0 if nothing was
    /// sputtered).
    pub fn redeposited_fraction(&self) -> f64 {
        if self.sputtered_atoms_per_m > 0.0 {
            self.redeposited_atoms_per_m / self.sputtered_atoms_per_m
        } else {
            0.0
        }
    }
}

// ---------------------------------------------------------------------------
// The run
// ---------------------------------------------------------------------------

/// A fluence-stepped 2-D run. See the module documentation.
pub struct DynamicRun2d<'a> {
    grids: Vec<CompositionGrid>,
    surface: Vec<f64>,
    h: f64,
    beam: Beam,
    config: BcaConfig,
    stopping: &'a (dyn ElectronicStopping + Sync),
    table: &'a ScatteringTable,
    cfg: Dynamic2dConfig,
    /// Relative fluence per column (0 where not illuminated).
    weights: Vec<f64>,
    next_index: u64,
    steps: u64,
    current_n: u64,
    cumulative: Yields,
    sputtered_atoms_per_m: f64,
    redeposited_atoms_per_m: f64,
    profiles: Option<Profiles>,
}

/// Profile bookkeeping of a run (see [`DynamicRun2d::with_profiles`]).
struct Profiles {
    proto: VoxelTally,
    acc: ProfileAccumulator,
    /// Primary indices (per column) at which a snapshot is taken, ascending.
    at: Vec<u64>,
    snapshots: Vec<ProfileSnapshot>,
}

impl std::fmt::Debug for DynamicRun2d<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("DynamicRun2d")
            .field("columns", &self.grids.len())
            .field("column_width_m", &self.h)
            .field("cfg", &self.cfg)
            .field("next_index", &self.next_index)
            .field("steps", &self.steps)
            .finish_non_exhaustive()
    }
}

impl<'a> DynamicRun2d<'a> {
    /// Set up a run on `columns` (front to back identical bookkeeping to the
    /// 1-D module; all columns must share the lateral width `column_width_m`).
    /// `beam.count` is the number of primaries per illuminated column.
    pub fn new(
        columns: Vec<CompositionGrid>,
        column_width_m: f64,
        beam: Beam,
        config: BcaConfig,
        stopping: &'a (dyn ElectronicStopping + Sync),
        table: &'a ScatteringTable,
        cfg: Dynamic2dConfig,
    ) -> Result<Self, DynamicRunError> {
        let bad = |m: &str| Err(DynamicRunError::Invalid(m.to_string()));
        if columns.is_empty() {
            return bad("at least one column is needed");
        }
        if !(column_width_m.is_finite() && column_width_m > 0.0) {
            return bad("the column width must be finite and positive");
        }
        if beam.count == 0 {
            return bad("the beam needs at least one primary per column");
        }
        if (columns.len() as u64).checked_mul(beam.count).is_none() {
            return bad("columns times primaries overflows the index space");
        }
        if !(cfg.fluence_m2.is_finite() && cfg.fluence_m2 > 0.0) {
            return bad("fluence must be finite and positive");
        }
        let n = columns.len();
        let weights: Vec<f64> = match cfg.profile {
            BeamProfile::Uniform => vec![1.0; n],
            BeamProfile::Gaussian { center_m, fwhm_m } => {
                if !(center_m.is_finite() && fwhm_m.is_finite() && fwhm_m > 0.0) {
                    return bad("the Gaussian profile needs a finite centre and positive FWHM");
                }
                let sigma = fwhm_m / (2.0 * (2.0 * std::f64::consts::LN_2).sqrt());
                let l = n as f64 * column_width_m;
                (0..n)
                    .map(|j| {
                        let mut d = (j as f64 + 0.5) * column_width_m - center_m;
                        if cfg.lateral == Boundary::Periodic {
                            d -= l * (d / l).round();
                        }
                        let p = (-d * d / (2.0 * sigma * sigma)).exp();
                        if p >= PROFILE_CUTOFF {
                            p
                        } else {
                            0.0
                        }
                    })
                    .collect()
            }
        };
        if weights.iter().all(|&w| w == 0.0) {
            return bad("the beam illuminates no column");
        }
        let current_n = initial_n(cfg.policy)?;
        Ok(Self {
            surface: vec![0.0; n],
            grids: columns,
            h: column_width_m,
            beam,
            config,
            stopping,
            table,
            cfg,
            weights,
            next_index: 0,
            steps: 0,
            current_n,
            cumulative: Yields::default(),
            sputtered_atoms_per_m: 0.0,
            redeposited_atoms_per_m: 0.0,
            profiles: None,
        })
    }

    /// Tally the implanted beam species and the displacement damage on `grid`
    /// (sample frame, see the `profiles` module docs) and take a snapshot
    /// when the peak fluence reaches each of `snapshot_fluences_m2` (each in
    /// `(0, fluence_m2]`, rounded to a whole number of primaries per column).
    /// Steps are shortened to end on a snapshot, so the step sequence (and
    /// the random numbers drawn, which are indexed by primary) depends on the
    /// snapshot list; with the same list a run is bit-identical at any thread
    /// count. Without this call no profile is tallied and results are
    /// unchanged.
    pub fn with_profiles(
        mut self,
        grid: VoxelTallyGrid,
        snapshot_fluences_m2: &[f64],
    ) -> Result<Self, DynamicRunError> {
        let mut at = Vec::new();
        for &f in snapshot_fluences_m2 {
            if !(f.is_finite() && f > 0.0 && f <= self.cfg.fluence_m2) {
                return Err(DynamicRunError::Invalid(
                    "a snapshot fluence must be in (0, the run fluence]".to_string(),
                ));
            }
            let k = (f / self.cfg.fluence_m2 * self.beam.count as f64).round() as u64;
            at.push(k.clamp(1, self.beam.count));
        }
        at.sort_unstable();
        at.dedup();
        self.profiles = Some(Profiles {
            proto: VoxelTally::new(grid),
            acc: ProfileAccumulator::new(grid),
            at,
            snapshots: Vec::new(),
        });
        Ok(self)
    }

    /// Snapshots taken so far at the requested fluences, in order.
    pub fn snapshots(&self) -> &[ProfileSnapshot] {
        self.profiles.as_ref().map_or(&[], |p| &p.snapshots)
    }

    /// The profiles at the current fluence (`None` unless
    /// [`with_profiles`](Self::with_profiles) was called).
    pub fn profile_snapshot(&self) -> Option<ProfileSnapshot> {
        self.profiles.as_ref().map(|p| {
            p.acc
                .snapshot(self.beam.ion.z(), self.fluence_done_m2(), self.next_index)
        })
    }

    /// Whether an illuminated column has lost all its slabs, i.e. the hole
    /// has reached the substrate there.
    fn cut_column(&self) -> Option<usize> {
        (0..self.grids.len()).find(|&j| self.weights[j] > 0.0 && self.grids[j].n_slabs() == 0)
    }

    /// Run until the hole first reaches the substrate (an illuminated column
    /// with no slab left) or the primaries are used up, calling `on_step`
    /// after each accepted step.
    ///
    /// The columns must have a substrate (the layer beneath the film). The
    /// fluence is resolved to one step: see [`CutThrough`]. With a fixed or
    /// small adaptive step the bracket is narrow; the damage left in the
    /// substrate at the stop is in the profiles of the result.
    pub fn run_until_cut_through(
        &mut self,
        mut on_step: impl FnMut(&Step2d, &[CompositionGrid]),
    ) -> Result<CutThrough, DynamicRunError> {
        if let Some(j) =
            (0..self.grids.len()).find(|&j| self.weights[j] > 0.0 && !self.grids[j].has_substrate())
        {
            return Err(DynamicRunError::Invalid(format!(
                "column {j} has no substrate: there is nothing to cut through to"
            )));
        }
        let mut before = self.fluence_done_m2();
        while self.cut_column().is_none() {
            before = self.fluence_done_m2();
            let Some(rec) = self.step()? else {
                break;
            };
            on_step(&rec, &self.grids);
        }
        let column = self.cut_column();
        Ok(CutThrough {
            reached: column.is_some(),
            column,
            fluence_before_m2: before,
            fluence_m2: self.fluence_done_m2(),
            ions_done: self.next_index,
            profiles: self.profile_snapshot(),
        })
    }

    /// The current columns.
    pub fn columns(&self) -> &[CompositionGrid] {
        &self.grids
    }

    /// Surface position per column: cumulative recession, m.
    pub fn surface_m(&self) -> &[f64] {
        &self.surface
    }

    /// Relative fluence per column (0 where not illuminated).
    pub fn profile_weights(&self) -> &[f64] {
        &self.weights
    }

    /// Primaries per column of the whole run.
    pub fn ions_total_per_column(&self) -> u64 {
        self.beam.count
    }

    /// Primaries per column used so far.
    pub fn ions_done(&self) -> u64 {
        self.next_index
    }

    /// Peak fluence delivered so far, ions/m².
    pub fn fluence_done_m2(&self) -> f64 {
        self.cfg.fluence_m2 * self.next_index as f64 / self.beam.count as f64
    }

    /// Accepted steps so far.
    pub fn steps_done(&self) -> u64 {
        self.steps
    }

    /// Event counts summed over the accepted steps and columns.
    pub fn cumulative(&self) -> &Yields {
        &self.cumulative
    }

    /// Redeposited over sputtered atoms, over the whole run so far.
    pub fn redeposited_fraction(&self) -> f64 {
        if self.sputtered_atoms_per_m > 0.0 {
            self.redeposited_atoms_per_m / self.sputtered_atoms_per_m
        } else {
            0.0
        }
    }

    /// Beam incidence angle from the local surface normal per column, radians
    /// (the local-angle rule of the module docs) for the current surface.
    pub fn incidence_rad(&self) -> Vec<f64> {
        let n = self.surface.len();
        let d = self.beam.direction();
        (0..n)
            .map(|j| {
                let periodic = self.cfg.lateral == Boundary::Periodic;
                let lo = if j > 0 {
                    Some(j - 1)
                } else if periodic {
                    Some(n - 1)
                } else {
                    None
                };
                let hi = if j + 1 < n {
                    Some(j + 1)
                } else if periodic {
                    Some(0)
                } else {
                    None
                };
                let (a, b, span) = match (lo, hi) {
                    (Some(l), Some(r)) => (self.surface[l], self.surface[r], 2.0),
                    (None, Some(r)) => (self.surface[j], self.surface[r], 1.0),
                    (Some(l), None) => (self.surface[l], self.surface[j], 1.0),
                    (None, None) => (0.0, 0.0, 1.0),
                };
                let m = (b - a) / (span * self.h);
                ((d[0] - m * d[1]) / (1.0 + m * m).sqrt())
                    .clamp(-1.0, 1.0)
                    .acos()
            })
            .collect()
    }

    fn max_change(&self, deltas: &BTreeMap<(usize, usize, u8), f64>) -> f64 {
        let totals: Vec<Vec<f64>> = self
            .grids
            .iter()
            .map(|g| {
                (0..g.n_slabs())
                    .map(|k| {
                        g.inventory(k)
                            .map_or(0.0, |v| v.iter().map(|&(_, a)| a).sum())
                    })
                    .collect()
            })
            .collect();
        deltas
            .iter()
            .map(|(&(j, k, _), d)| d.abs() / totals[j][k])
            .fold(0.0, f64::max)
    }

    /// The columns after applying `delta`; the run state is untouched.
    fn apply_all(
        &self,
        delta: &BTreeMap<(usize, usize, u8), f64>,
    ) -> Result<Vec<CompositionGrid>, DynamicError> {
        let mut grids = self.grids.clone();
        for (j, g) in grids.iter_mut().enumerate() {
            let ds: Vec<InventoryDelta> = delta
                .range((j, 0, 0)..=(j, usize::MAX, u8::MAX))
                .map(|(&(_, slab, z), &d)| InventoryDelta {
                    slab,
                    z,
                    delta_atoms_m2: d,
                })
                .collect();
            g.apply(&ds)?;
        }
        Ok(grids)
    }

    /// Run the next step. `Ok(None)` when all primaries are used. On error the
    /// run state is unchanged.
    pub fn step(&mut self) -> Result<Option<Step2d>, DynamicRunError> {
        let remaining = self.beam.count - self.next_index;
        if remaining == 0 {
            return Ok(None);
        }
        let first = self.next_index;
        let mut n = self.current_n.min(remaining);
        if let Some(p) = &self.profiles {
            if let Some(&next) = p.at.iter().find(|&&k| k > first) {
                n = n.min(next - first);
            }
        }
        let mut attempts = 0u32;
        let incidence = self.incidence_rad();
        let n_cols = self.grids.len();
        loop {
            attempts += 1;
            let target = ColumnTarget::new(&self.grids, &self.surface, self.h, self.cfg.lateral)?;

            let mut delta: BTreeMap<(usize, usize, u8), f64> = BTreeMap::new();
            let mut sputtered: BTreeMap<(usize, u8), f64> = BTreeMap::new();
            let mut deposited: BTreeMap<(usize, u8), f64> = BTreeMap::new();
            let mut yields = Yields::default();
            let mut column_yield = vec![0.0; n_cols];
            let mut lateral = 0u64;
            let mut implanted = 0.0;
            let mut step_profiles = self
                .profiles
                .as_ref()
                .map(|p| ProfileAccumulator::new(*p.proto.grid()));
            #[allow(clippy::needless_range_loop)]
            for c in 0..n_cols {
                if self.weights[c] == 0.0 {
                    continue;
                }
                let beam = Beam {
                    count: n,
                    ..self.beam
                };
                let entry = [
                    self.surface[c] + 1.0e-6 * self.h,
                    (c as f64 + 0.5) * self.h,
                    0.0,
                ];
                let bca = Bca::new(beam, &target, self.config, self.stopping, self.table)?
                    .with_entry_point(entry)?;
                let tally: Tally2d<'_> =
                    bca.run_range(c as u64 * self.beam.count + first, n, || {
                        Tally2d::new(&target, self.profiles.as_ref().map(|p| &p.proto))
                    })?;
                // Ions/m² one primary of this column stands for.
                let w = self.cfg.fluence_m2 * self.weights[c] / self.beam.count as f64;
                if let (Some(acc), Some((all, sub))) = (&mut step_profiles, &tally.vox) {
                    acc.add_counts(&all.report(), &sub.report(), w * self.h);
                }
                for (&k, &cnt) in &tally.counts {
                    if cnt != 0 {
                        *delta.entry(k).or_insert(0.0) += cnt as f64 * w;
                    }
                }
                for (&(j, k, z), &cnt) in &tally.sputtered_from {
                    // Cancel the origin loss; the atoms come off the front.
                    *delta.entry((j, k, z)).or_insert(0.0) += cnt as f64 * w;
                    *sputtered.entry((j, z)).or_insert(0.0) += cnt as f64 * w;
                }
                for (&k, &cnt) in &tally.redeposited {
                    *deposited.entry(k).or_insert(0.0) += cnt as f64 * w;
                }
                column_yield[c] = tally.yields.sputtered_total() as f64 / n as f64;
                lateral += tally.lateral;
                implanted += tally.yields.primaries_in_slabs as f64 * w * self.h;
                yields.add(&tally.yields);
            }

            // Erosion: take the sputtered atoms from the front of the column
            // they came from, element by element.
            let mut removed: Vec<BTreeMap<u8, f64>> = vec![BTreeMap::new(); n_cols];
            for (&(j, z), &y) in &sputtered {
                let mut rem = y;
                for slab in 0..self.grids[j].n_slabs() {
                    if rem <= 0.0 {
                        break;
                    }
                    let inv = self.grids[j].inventory(slab).unwrap_or_default();
                    let have = inv
                        .iter()
                        .find(|&&(zz, _)| zz == z)
                        .map_or(0.0, |&(_, a)| a);
                    let d = delta.entry((j, slab, z)).or_insert(0.0);
                    let take = (have + *d).max(0.0).min(rem);
                    if take > 0.0 {
                        *d -= take;
                        rem -= take;
                        *removed[j].entry(z).or_insert(0.0) += take;
                    }
                }
            }
            // Redeposition: onto the top slab of the column hit.
            let mut dep_inv: Vec<BTreeMap<u8, f64>> = vec![BTreeMap::new(); n_cols];
            for (&(j, z), &a) in &deposited {
                *delta.entry((j, 0, z)).or_insert(0.0) += a;
                *dep_inv[j].entry(z).or_insert(0.0) += a;
            }
            let mut step_recession = vec![0.0; n_cols];
            for j in 0..n_cols {
                let relax = self.grids[j].relaxation();
                if !removed[j].is_empty() {
                    step_recession[j] += relax.thickness_m(&removed[j])?;
                }
                if !dep_inv[j].is_empty() {
                    step_recession[j] -= relax.thickness_m(&dep_inv[j])?;
                }
            }
            delta.retain(|_, d| *d != 0.0);
            let change = self.max_change(&delta);

            if let Some(smaller) = shrink(self.cfg.policy, n, change) {
                n = smaller;
                continue;
            }

            let mut clamped = 0u32;
            let new_grids = match self.apply_all(&delta) {
                Ok(g) => g,
                Err(e) => {
                    if let Some(smaller) = halve(self.cfg.policy, n) {
                        n = smaller;
                        continue;
                    }
                    // No smaller step: a Fixed run returns the error; the
                    // smallest adaptive step caps the removal below (as in
                    // the 1-D run).
                    if !matches!(self.cfg.policy, StepPolicy::Adaptive { .. }) {
                        return Err(e.into());
                    }
                    // Smallest step: a removal beyond what a slab holds is
                    // capped at what it holds (as in the 1-D run).
                    if !matches!(e, DynamicError::NegativeInventory { .. }) {
                        return Err(e.into());
                    }
                    let capped: BTreeMap<(usize, usize, u8), f64> = delta
                        .iter()
                        .map(|(&(j, k, z), &d)| {
                            let have = self.grids[j]
                                .inventory(k)
                                .and_then(|v| v.iter().find(|&&(zz, _)| zz == z).map(|&(_, a)| a))
                                .unwrap_or(0.0);
                            if d < -have {
                                clamped += 1;
                                ((j, k, z), -have)
                            } else {
                                ((j, k, z), d)
                            }
                        })
                        .collect();
                    self.apply_all(&capped)?
                }
            };
            self.grids = new_grids;
            for (r, d) in self.surface.iter_mut().zip(&step_recession) {
                *r += d;
            }
            self.steps += 1;
            self.next_index += n;
            self.cumulative.add(&yields);
            if let (Some(p), Some(acc)) = (&mut self.profiles, &step_profiles) {
                p.acc.merge(acc);
            }
            let per_m = |m: &BTreeMap<(usize, u8), f64>| (0.0 + m.values().sum::<f64>()) * self.h;
            let sputtered_apm = per_m(&sputtered);
            let redeposited_apm = per_m(&deposited);
            self.sputtered_atoms_per_m += sputtered_apm;
            self.redeposited_atoms_per_m += redeposited_apm;
            if let Some(next) = grow(self.cfg.policy, n, change) {
                self.current_n = next;
            }
            if let Some(p) = &mut self.profiles {
                if p.at.binary_search(&self.next_index).is_ok() {
                    let f = self.cfg.fluence_m2 * self.next_index as f64 / self.beam.count as f64;
                    p.snapshots
                        .push(p.acc.snapshot(self.beam.ion.z(), f, self.next_index));
                }
            }
            return Ok(Some(Step2d {
                step: self.steps,
                first_index: first,
                ions: n,
                attempts,
                max_change: change,
                clamped,
                yields,
                surface_m: self.surface.clone(),
                incidence_rad: incidence,
                column_yield,
                sputtered_atoms_per_m: sputtered_apm,
                redeposited_atoms_per_m: redeposited_apm,
                implanted_atoms_per_m: implanted,
                lateral_escapes: lateral,
            }));
        }
    }

    /// Run all remaining steps, calling `on_step` after each accepted step.
    pub fn run_all(
        &mut self,
        mut on_step: impl FnMut(&Step2d, &[CompositionGrid]),
    ) -> Result<(), DynamicRunError> {
        while let Some(rec) = self.step()? {
            on_step(&rec, &self.grids);
        }
        Ok(())
    }
}
