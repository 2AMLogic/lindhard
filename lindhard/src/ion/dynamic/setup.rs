//! From a resolved input with a `[dynamic]` section to a [`DynamicRun`] and
//! its per-step records, shared by every front end (command line, Python,
//! WebAssembly) so that they run the same numbers.
//!
//! Nothing here starts threads or reads a clock: a front end chooses the pool
//! the steps run on and does its own timing.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use crate::elements::{element, element_by_symbol};
use crate::geometry::{GeometryError, Stack};
use crate::input::{DynamicSpec, RelaxationChoice, Resolved};
use crate::ion::bca::{BcaConfig, Beam};
use crate::ion::scattering::ScatteringTable;
use crate::ion::stopping::ElectronicStopping;

use super::{
    atomic_volume_from_density, CompositionGrid, DynamicConfig, DynamicError, DynamicRun,
    DynamicRunError, Relaxation, StepPolicy, Yields,
};

/// Most slabs `dynamic.slab_nm` may split one layer into.
const MAX_SLABS_PER_LAYER: usize = 100_000;

/// Errors from setting up a dynamic run from an input.
#[derive(Debug, thiserror::Error)]
pub enum DynamicSetupError {
    /// The input is a static run.
    #[error("the input has no [dynamic] section")]
    NotDynamic,
    /// The target is not a layer stack (input resolution already refuses
    /// this).
    #[error("a [dynamic] target must be a layer stack")]
    NotAStack,
    /// `dynamic.slab_nm` is too small for a layer.
    #[error("dynamic.slab_nm would make {0} slabs from one layer; use a larger value")]
    TooManySlabs(usize),
    /// The split layers do not form a stack.
    #[error("building the slabs")]
    Slabs(#[source] GeometryError),
    /// An element has no atomic volume and no density to derive one from.
    #[error("{cause}; set dynamic.atomic_volume_nm3.{symbol} (nm^3/atom)")]
    AtomicVolume {
        /// Element symbol.
        symbol: &'static str,
        /// Why there is no default.
        cause: DynamicError,
    },
    /// The relaxation convention was rejected.
    #[error(transparent)]
    Relaxation(DynamicError),
    /// The composition grid was rejected.
    #[error("building the grid")]
    Grid(#[source] DynamicError),
    /// The fluence loop was rejected.
    #[error("setting up the fluence loop")]
    Loop(#[source] DynamicRunError),
    /// A retention limit was rejected.
    #[error("setting the retention limits")]
    Retention(#[source] DynamicRunError),
}

/// Split every finite layer into slabs of at most `slab_m`.
fn split_stack(stack: &Stack, slab_m: Option<f64>) -> Result<Stack, DynamicSetupError> {
    let mut layers = Vec::new();
    let mut substrate = None;
    for l in stack.layers() {
        if !l.thickness_m().is_finite() {
            substrate = Some(l.material().clone());
            continue;
        }
        let n = match slab_m {
            Some(s) => (l.thickness_m() / s - 1e-9).ceil().max(1.0) as usize,
            None => 1,
        };
        if n > MAX_SLABS_PER_LAYER {
            return Err(DynamicSetupError::TooManySlabs(n));
        }
        let t = l.thickness_m() / n as f64;
        for _ in 0..n {
            layers.push((l.material().clone(), t));
        }
    }
    Stack::new(layers, substrate).map_err(DynamicSetupError::Slabs)
}

fn relaxation(d: &DynamicSpec, species: &[u8]) -> Result<Relaxation, DynamicSetupError> {
    match d.relaxation {
        RelaxationChoice::FixedNumberDensity => {
            Relaxation::fixed_number_density(d.number_density_cm3.expect("validated") * 1e6)
                .map_err(DynamicSetupError::Relaxation)
        }
        RelaxationChoice::IdealMixing => {
            let mut v = Vec::new();
            for &z in species {
                let symbol = element(z).expect("valid").symbol;
                let vol = match d.atomic_volume_nm3.get(symbol) {
                    Some(nm3) => nm3 * 1e-27,
                    None => atomic_volume_from_density(z)
                        .map_err(|cause| DynamicSetupError::AtomicVolume { symbol, cause })?,
                };
                v.push((z, vol));
            }
            Relaxation::ideal_mixing(&v).map_err(DynamicSetupError::Relaxation)
        }
    }
}

/// Everything a `[dynamic]` input fixes before the first ion: the species, the
/// slabs with their relaxation and seeded energies, the step policy and the
/// retention limits.
#[derive(Debug, Clone)]
pub struct DynamicSetup {
    species: Vec<u8>,
    grid: CompositionGrid,
    beam: Beam,
    config: BcaConfig,
    cfg: DynamicConfig,
    retention: Vec<(u8, f64)>,
}

impl DynamicSetup {
    /// Set up the run of `r`, which must have a `[dynamic]` section.
    pub fn new(r: &Resolved) -> Result<Self, DynamicSetupError> {
        let d = r
            .input
            .dynamic
            .as_ref()
            .ok_or(DynamicSetupError::NotDynamic)?;

        let species: Vec<u8> = {
            let mut s = BTreeSet::new();
            s.insert(r.beam.ion.z());
            for l in &r.layers {
                s.extend(l.material.components().iter().map(|c| c.z()));
            }
            s.into_iter().collect()
        };

        let stack = split_stack(
            r.stack().ok_or(DynamicSetupError::NotAStack)?,
            d.slab_nm.map(|nm| nm * 1e-9),
        )?;
        let mut grid = CompositionGrid::from_stack(&stack, relaxation(d, &species)?)
            .map_err(DynamicSetupError::Grid)?;
        // An element that enters a slab by implantation or recoil mixing needs
        // the energies the engine requires of every element in a layer.
        for &z in &species {
            let sym = element(z).expect("valid").symbol;
            let o = d
                .energies
                .get(sym)
                .or_else(|| r.input.physics.energies.get(sym));
            grid.seed_energies(
                z,
                o.and_then(|o| o.e_d_ev),
                o.and_then(|o| o.e_b_ev),
                o.and_then(|o| o.e_s_ev),
            );
        }

        let policy = match d.max_change {
            None => StepPolicy::Fixed {
                ions_per_step: d.ions_per_step,
            },
            Some(max_change) => StepPolicy::Adaptive {
                max_ions_per_step: d.ions_per_step,
                min_ions_per_step: d.min_ions_per_step,
                max_change,
            },
        };
        Ok(Self {
            species,
            grid,
            beam: Beam {
                count: r.input.run.ions,
                ..r.beam
            },
            config: r.config,
            cfg: DynamicConfig {
                fluence_m2: d.fluence_cm2 * 1e4,
                policy,
                erosion: d.erosion,
            },
            retention: d
                .retention_limit
                .iter()
                .map(|(sym, &f)| (element_by_symbol(sym).expect("validated").z, f))
                .collect(),
        })
    }

    /// Atomic numbers of every species the run can contain, sorted: the beam
    /// species and every element of the target.
    pub fn species(&self) -> &[u8] {
        &self.species
    }

    /// Whether any retention limit is set (adds the re-emission columns).
    pub fn has_retention(&self) -> bool {
        !self.retention.is_empty()
    }

    /// The fluence loop at its start, borrowing the stopping model and the
    /// scattering table of the input
    /// ([`Resolved::stopping_model`], [`Resolved::scattering_table`]).
    pub fn run<'a>(
        &self,
        stopping: &'a (dyn ElectronicStopping + Sync),
        table: &'a ScatteringTable,
    ) -> Result<DynamicRun<'a>, DynamicSetupError> {
        DynamicRun::new(
            self.grid.clone(),
            self.beam,
            self.config,
            stopping,
            table,
            self.cfg,
        )
        .map_err(DynamicSetupError::Loop)?
        .with_retention(self.retention.iter().copied())
        .map_err(DynamicSetupError::Retention)
    }

    /// [`run`](Self::run) for a caller that keeps the run alive on its own: the
    /// run shares ownership of the stopping model and the table.
    pub fn owned_run(
        &self,
        stopping: Arc<dyn ElectronicStopping + Send + Sync>,
        table: Arc<ScatteringTable>,
    ) -> Result<DynamicRun<'static>, DynamicSetupError> {
        DynamicRun::new_owned(
            self.grid.clone(),
            self.beam,
            self.config,
            stopping,
            table,
            self.cfg,
        )
        .map_err(DynamicSetupError::Loop)?
        .with_retention(self.retention.iter().copied())
        .map_err(DynamicSetupError::Retention)
    }
}

/// One slab of the target at one moment.
#[derive(Debug, Clone, PartialEq)]
pub struct SlabRow {
    /// Depth of the front of the slab from the front surface of this step, m.
    pub front_m: f64,
    /// Depth of the back of the slab, m.
    pub back_m: f64,
    /// Areal inventory `(Z, atoms/m^2)`, sorted by `Z`.
    pub inventory: Vec<(u8, f64)>,
}

/// The state after one step (step 0: before any ions).
#[derive(Debug, Clone, PartialEq)]
pub struct StepRow {
    /// Step number; 0 is the initial target.
    pub step: u64,
    /// Global index of the first primary of the step (0 for step 0).
    pub first_index: u64,
    /// Primaries in the step.
    pub ions: u64,
    /// Primaries used up to and including this step.
    pub ions_done: u64,
    /// Fluence delivered up to and including this step, ions/m^2.
    pub fluence_m2: f64,
    /// Attempts at this step (more than 1: the adaptive bound rejected some).
    pub attempts: u32,
    /// Largest relative composition change of the step.
    pub max_change: f64,
    /// Removals capped at what a slab held.
    pub clamped: u32,
    /// Slabs that emptied in this step.
    pub removed_slabs: usize,
    /// Cumulative surface recession up to and including this step, m (0 with
    /// erosion off). Depths of this step plus this are depths in the original
    /// frame.
    pub recession_m: f64,
    /// Atoms/m^2 re-emitted by the retention limit up to and including this
    /// step, by atomic number (empty with no limit set).
    pub re_emitted_m2: BTreeMap<u8, f64>,
    /// Event counts summed over steps 1..=this one.
    pub cumulative: Yields,
    /// The slabs after the step.
    pub slabs: Vec<SlabRow>,
}

fn slab_rows(grid: &CompositionGrid) -> Vec<SlabRow> {
    let mut front = 0.0;
    grid.thicknesses_m()
        .iter()
        .enumerate()
        .map(|(i, &t)| {
            let row = SlabRow {
                front_m: front,
                back_m: front + t,
                inventory: grid.inventory(i).expect("slab exists"),
            };
            front += t;
            row
        })
        .collect()
}

/// A fluence step that failed. The run and the steps recorded before it are
/// unchanged.
#[derive(Debug, thiserror::Error)]
#[error("fluence step {step} (primaries from {first_index})")]
pub struct DynamicStepError {
    /// Number of the step that failed.
    pub step: u64,
    /// Global index of its first primary.
    pub first_index: u64,
    /// The cause.
    #[source]
    pub source: DynamicRunError,
}

/// The records of a run: step 0 (the initial target) and every accepted step.
#[derive(Debug, Clone)]
pub struct StepSeries {
    /// The records, in step order.
    pub steps: Vec<StepRow>,
    /// Attempts that were rejected and retried, over the whole run.
    pub rejected_attempts: u64,
}

impl StepSeries {
    /// The record of the initial target of a run that has not stepped yet.
    pub fn new(run: &DynamicRun<'_>) -> Self {
        Self {
            steps: vec![StepRow {
                step: 0,
                first_index: 0,
                ions: 0,
                ions_done: 0,
                fluence_m2: 0.0,
                attempts: 0,
                max_change: 0.0,
                clamped: 0,
                removed_slabs: 0,
                recession_m: 0.0,
                re_emitted_m2: BTreeMap::new(),
                cumulative: Yields::default(),
                slabs: slab_rows(run.grid()),
            }],
            rejected_attempts: 0,
        }
    }

    /// Run the next step of `run` and record it. `Ok(false)` when all
    /// primaries were already used.
    pub fn advance(&mut self, run: &mut DynamicRun<'_>) -> Result<bool, DynamicStepError> {
        let rec = run.step().map_err(|source| DynamicStepError {
            step: run.steps_done() + 1,
            first_index: run.ions_done(),
            source,
        })?;
        let Some(rec) = rec else {
            return Ok(false);
        };
        self.rejected_attempts += u64::from(rec.attempts - 1);
        self.steps.push(StepRow {
            step: rec.step,
            first_index: rec.first_index,
            ions: rec.ions,
            ions_done: run.ions_done(),
            fluence_m2: run.fluence_done_m2(),
            attempts: rec.attempts,
            max_change: rec.max_change,
            clamped: rec.clamped,
            removed_slabs: rec.removed_slabs.len(),
            recession_m: rec.recession_total_m,
            re_emitted_m2: run.re_emitted_m2().clone(),
            cumulative: run.cumulative().clone(),
            slabs: slab_rows(run.grid()),
        });
        Ok(true)
    }
}
