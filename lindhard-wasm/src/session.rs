//! A steppable simulation session: the full `lindhard` engine behind a handle
//! a Web Worker can drive in small chunks.
//!
//! [`Simulation`] is plain Rust, so the native tests exercise the code the
//! browser runs; the `#[wasm_bindgen]` wrapper in `lib.rs` only marshals
//! arguments. A session resolves one TOML run description (`docs/cli.md`) and
//! builds the engine with [`Resolved::bca`], so every engine option the input
//! configures (the beam divergence, the primary-energy spectrum) is applied
//! exactly as the CLI's driver applies it; then [`Simulation::step`] runs the
//! next histories with [`Bca::run_range`](lindhard::ion::bca::Bca::run_range)
//! and merges them into the accumulated tally, so the result does not depend
//! on how the run was cut into steps.
//!
//! # Chunk invariance
//!
//! History `i` always uses the random stream `stream(seed, i)`, and the
//! recorder keeps histories by their global index, so which histories are
//! simulated and recorded never depends on the step sizes. The floating-point
//! moments of the tally are combined chunk by chunk in index order; a tally
//! cut at a different place would be combined in a different order and differ
//! in the last bits. [`Simulation::step`] therefore always runs whole engine
//! chunks (`chunk_size` histories, 64 by default; the last chunk of the run
//! may be shorter) and merges them one at a time, so the report and the
//! trajectories are byte-identical for any sequence of step sizes. The price
//! is that a step rounds up to the next chunk boundary.
//!
//! # Targets
//!
//! The session transports amorphous targets and `[[crystal]]` targets alike:
//! [`Resolved::bca`] applies every `[[crystal]]` assignment, and the lattice
//! transport is inline in the history the session already steps, so a
//! crystal run needs no separate path. Its two extra random draws (the
//! per-history lattice shift and the Debye thermal displacements) are taken
//! from the history's own stream at reserved word positions, so they depend
//! on the global history index alone and chunk invariance above still holds.
//!
//! [`Simulation`] transports a static target and rejects `[dynamic]`.
//!
//! # Dynamic composition
//!
//! [`DynamicSimulation`] is the session for a `[dynamic]` input (and rejects
//! any other). Its setup and records are the library's
//! [`DynamicSetup`] and [`StepSeries`], which the command line runs too; one
//! [`DynamicSimulation::step`] is one accepted fluence step.

use lindhard::input::{Input, Resolved};
use lindhard::ion::bca::BcaTally;
use lindhard::ion::dynamic::{
    dynamic_composition_table, dynamic_steps_table, DynamicRun, DynamicSetup, StepRow, StepSeries,
};
use lindhard::ion::potential::{Screening, ScreeningLength};
use lindhard::ion::scattering::{ScatteringTable, TableSpec};
use lindhard::ion::stopping::ElectronicStopping;
use lindhard::tally::{
    History, IonTally, Recorded, TrackEnd, TrajectoryConfig, TrajectoryRecorder,
};
use serde_json::{json, Value};
use std::sync::{Arc, Mutex, OnceLock};

type TableKey = (Screening, ScreeningLength, TableSpec);
type TableCache = Vec<(TableKey, Arc<ScatteringTable>)>;

fn cached_scattering_table(resolved: &Resolved) -> Arc<ScatteringTable> {
    static CACHE: OnceLock<Mutex<TableCache>> = OnceLock::new();
    let key = (
        resolved.screening,
        resolved.screening_length,
        resolved.table_spec,
    );
    let cache = CACHE.get_or_init(|| Mutex::new(Vec::new()));
    if let Ok(guard) = cache.lock() {
        if let Some((_, t)) = guard.iter().find(|(k, _)| *k == key) {
            return Arc::clone(t);
        }
    }
    let built = Arc::new(resolved.scattering_table());
    if let Ok(mut guard) = cache.lock() {
        guard.push((key, Arc::clone(&built)));
    }
    built
}

/// Largest run a session accepts (`run.ions` of the input).
pub const MAX_IONS: u32 = 1_000_000;

fn capped_ions(resolved: &Resolved) -> Result<u64, String> {
    let total = resolved.input.run.ions;
    if total == 0 || total > u64::from(MAX_IONS) {
        return Err(format!("run.ions must be between 1 and {MAX_IONS}"));
    }
    Ok(total)
}

/// An error and its causes on one line, as the command line prints them.
fn error_text(e: &dyn std::error::Error) -> String {
    let mut text = e.to_string();
    let mut source = e.source();
    while let Some(cause) = source {
        // Some library errors already name their cause in their own message.
        let cause_text = cause.to_string();
        if !text.ends_with(&cause_text) {
            text = format!("{text}: {cause_text}");
        }
        source = cause.source();
    }
    text
}

/// A run in progress. See the module documentation.
pub struct Simulation {
    resolved: Resolved,
    table: Arc<ScatteringTable>,
    stopping: Box<dyn ElectronicStopping + Send + Sync>,
    /// An empty tally with the recorder's caps: what each engine chunk starts
    /// from.
    fresh: Recorded<IonTally>,
    /// Everything run so far.
    acc: Recorded<IonTally>,
    /// Histories run so far.
    done: u64,
    /// `run.ions`.
    total: u64,
    /// Optional explicit entry position in metres (see [`Bca::with_entry_point`]).
    entry_pos_m: Option<[f64; 3]>,
}

impl std::fmt::Debug for Simulation {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Simulation")
            .field("done", &self.done)
            .field("total", &self.total)
            .finish_non_exhaustive()
    }
}

impl Simulation {
    /// Resolve `input_toml` and prepare a run.
    ///
    /// The first `record_histories` histories (by index) are recorded as
    /// trajectories of at most `max_points` points each. Every error of the
    /// input (bad TOML, unknown element, energy out of range, an unsupported
    /// section) is returned as text.
    ///
    /// Data files the input names (`[[target.meshes]]` files, stopping tables)
    /// are not read from disk: register their bytes first with
    /// [`ElectronSimulation::set_data_file`](crate::ElectronSimulation::set_data_file)
    /// (`setDataFile` in JavaScript), under the exact name the input uses.
    pub fn new(input_toml: &str, record_histories: u32, max_points: u32) -> Result<Self, String> {
        Self::build(input_toml, None, record_histories, max_points)
    }

    /// Resolve `input_toml` and prepare a run entering at `entry_nm` (`[x, y, z]`
    /// in nanometres), which must lie inside a target solid.
    pub fn new_at_entry_nm(
        input_toml: &str,
        entry_nm: [f64; 3],
        record_histories: u32,
        max_points: u32,
    ) -> Result<Self, String> {
        if !entry_nm.iter().all(|c| c.is_finite()) {
            return Err("entry_nm coordinates must be finite".into());
        }
        let pos_m = [entry_nm[0] * 1e-9, entry_nm[1] * 1e-9, entry_nm[2] * 1e-9];
        Self::build(input_toml, Some(pos_m), record_histories, max_points)
    }

    fn build(
        input_toml: &str,
        entry_pos_m: Option<[f64; 3]>,
        record_histories: u32,
        max_points: u32,
    ) -> Result<Self, String> {
        let input = Input::from_toml_str(input_toml).map_err(|err| {
            if lindhard::input::electron::ElectronInput::is_electron_toml(input_toml) {
                "use ElectronSimulation for an [electron] run".to_owned()
            } else {
                err.to_string()
            }
        })?;
        if input.dynamic.is_some() {
            return Err(
                "[dynamic] composition is not supported by Simulation; use DynamicSimulation"
                    .into(),
            );
        }
        // There is no file system here: mesh files (and any other data file
        // the input names) are the bytes registered with `set_data_file`.
        let resolved = crate::electron::FILES
            .with_borrow(|files| input.resolve_with_files(files))
            .map_err(|e| e.to_string())?;
        let total = capped_ions(&resolved)?;

        let table = cached_scattering_table(&resolved);
        let stopping = resolved.stopping_model();

        // A trial engine validates the beam, the configuration, the
        // materials and every engine option of the input now, so `step`
        // cannot fail on the input. `Bca` borrows the target, the stopping
        // model and the table, so each step rebuilds it with the same call
        // rather than storing it next to the data it borrows.
        let mut bca = resolved
            .bca(&*stopping, &table)
            .map_err(|e| e.to_string())?;
        if let Some(pos) = entry_pos_m {
            bca = bca.with_entry_point(pos).map_err(|e| e.to_string())?;
        }
        let proto = IonTally::new(
            resolved.geometry(),
            &bca.species_z(),
            resolved.ion_tally_config().map_err(|e| e.to_string())?,
        )
        .map_err(|e| e.to_string())?;
        let acc = Recorded {
            inner: proto,
            recorder: TrajectoryRecorder::new(TrajectoryConfig {
                max_histories: u64::from(record_histories),
                max_points: max_points as usize,
            }),
        };
        Ok(Self {
            resolved,
            table,
            stopping,
            fresh: acc.clone(),
            acc,
            done: 0,
            total,
            entry_pos_m,
        })
    }

    /// Run at least the next `count` histories, rounded up to a whole
    /// engine chunk (or to the end of the run), and return the histories done
    /// so far. `count = 0` runs nothing. A transport failure is returned as
    /// text and leaves the session as it was.
    pub fn step(&mut self, count: u32) -> Result<u32, String> {
        if count == 0 || self.done() {
            return Ok(self.done_u32());
        }
        let chunk = self.resolved.config.chunk_size.max(1);
        let want = self.done + u64::from(count);
        let end = want.div_ceil(chunk).saturating_mul(chunk).min(self.total);
        let mut bca = self
            .resolved
            .bca(&*self.stopping, &self.table)
            .map_err(|e| e.to_string())?;
        if let Some(pos) = self.entry_pos_m {
            bca = bca.with_entry_point(pos).map_err(|e| e.to_string())?;
        }
        // One engine chunk per call, merged in index order. All chunks are
        // run before any is merged, so a failure changes nothing.
        let mut parts = Vec::new();
        let mut next = self.done;
        while next < end {
            let stop = (next + chunk).min(end);
            let part = bca
                .run_range(next, stop - next, || self.fresh.clone())
                .map_err(|e| e.to_string())?;
            parts.push(part);
            next = stop;
        }
        for part in parts {
            self.acc.merge(part);
        }
        self.done = end;
        Ok(self.done_u32())
    }

    fn done_u32(&self) -> u32 {
        u32::try_from(self.done).unwrap_or(u32::MAX)
    }

    /// True once `run.ions` histories have run.
    pub fn done(&self) -> bool {
        self.done >= self.total
    }

    /// Histories run so far.
    pub fn histories_done(&self) -> u64 {
        self.done
    }

    /// The warnings of the resolver (for example a beam energy outside the
    /// validity range of the stopping model).
    pub fn warnings(&self) -> Vec<String> {
        self.resolved.warnings.clone()
    }

    /// The ion tally's report for everything run so far, as JSON. The dual
    /// Pearson fit is made if the input's `tally.dual_pearson` asks for it.
    pub fn report_json(&self) -> Result<String, String> {
        let report = self
            .acc
            .inner
            .report(self.resolved.input.tally.dual_pearson);
        serde_json::to_string(&report).map_err(|e| e.to_string())
    }

    /// The histories recorded since the last call, as JSON, and forget them.
    ///
    /// `{"histories": [{"index", "truncated", "tracks": [{"species",
    /// "generation", "parent", "end", "points": [[x, y, z, energy_ev], ...]}]}]}`
    /// with positions in metres. `end` is `"stopped"`, `"front"`, `"back"`,
    /// `"side"` or `null` (the point cap dropped it).
    pub fn take_trajectories_json(&mut self) -> String {
        let taken = std::mem::take(&mut self.acc.recorder.histories);
        json!({ "histories": taken.iter().map(history_json).collect::<Vec<_>>() }).to_string()
    }
}

fn history_json(h: &History) -> Value {
    let tracks: Vec<Value> = h
        .tracks
        .iter()
        .map(|t| {
            let end = match t.end {
                None => Value::Null,
                Some(TrackEnd::Stopped) => json!("stopped"),
                Some(TrackEnd::Escaped(f)) => json!(format!("{f:?}").to_lowercase()),
            };
            let points: Vec<Value> = t
                .points
                .iter()
                .map(|p| json!([p.pos[0], p.pos[1], p.pos[2], p.energy_ev]))
                .collect();
            json!({
                "species": t.species,
                "generation": t.generation,
                "parent": t.parent,
                "end": end,
                "points": points,
            })
        })
        .collect();
    json!({ "index": h.index, "truncated": h.truncated, "tracks": tracks })
}

/// A fluence-dependent (`[dynamic]`) run in progress. See the module
/// documentation, "Dynamic composition".
#[derive(Debug)]
pub struct DynamicSimulation {
    run: DynamicRun<'static>,
    series: StepSeries,
    species: Vec<u8>,
    retention: bool,
    warnings: Vec<String>,
}

impl DynamicSimulation {
    /// Resolve `input_toml`, which must have a `[dynamic]` section, and set
    /// up the run. Every error of the input, including `run.ions` above
    /// [`MAX_IONS`], is returned as text.
    pub fn new(input_toml: &str) -> Result<Self, String> {
        let input = Input::from_toml_str(input_toml).map_err(|e| e.to_string())?;
        if input.dynamic.is_none() {
            return Err("the input has no [dynamic] section; use Simulation".into());
        }
        let resolved = input.resolve().map_err(|e| e.to_string())?;
        capped_ions(&resolved)?;
        let setup = DynamicSetup::new(&resolved).map_err(|e| error_text(&e))?;
        let run = setup
            .owned_run(
                Arc::from(resolved.stopping_model()),
                cached_scattering_table(&resolved),
            )
            .map_err(|e| error_text(&e))?;
        Ok(Self {
            series: StepSeries::new(&run),
            run,
            species: setup.species().to_vec(),
            retention: setup.has_retention(),
            warnings: resolved.warnings,
        })
    }

    /// Run one accepted fluence step and return the steps accepted so far.
    /// Once [`done`](Self::done) this runs nothing. A failure is returned as
    /// text and leaves the session as it was: the earlier steps stay
    /// available.
    pub fn step(&mut self) -> Result<u32, String> {
        self.series
            .advance(&mut self.run)
            .map_err(|e| error_text(&e))?;
        Ok(u32::try_from(self.run.steps_done()).unwrap_or(u32::MAX))
    }

    /// Primaries used by the accepted steps so far. Under adaptive stepping
    /// the number of steps is not known in advance, so progress is measured
    /// in primaries.
    pub fn ions_done(&self) -> u32 {
        u32::try_from(self.run.ions_done()).unwrap_or(u32::MAX)
    }

    /// Primaries the run asks for (`run.ions`).
    pub fn total(&self) -> u32 {
        u32::try_from(self.run.ions_total()).unwrap_or(u32::MAX)
    }

    /// True once all `run.ions` primaries have been used.
    pub fn done(&self) -> bool {
        self.run.ions_done() >= self.run.ions_total()
    }

    /// The warnings of the resolver.
    pub fn warnings(&self) -> Vec<String> {
        self.warnings.clone()
    }

    /// Step 0 (the initial target) and every accepted step.
    pub fn steps(&self) -> &[StepRow] {
        &self.series.steps
    }

    /// Everything recorded so far, as JSON:
    /// `{"rejected_attempts", "steps": T, "composition": T}` with
    /// `T = {"columns": [name, ...], "rows": [[value, ...], ...]}`. The
    /// columns and values are those of the command line's `dynamic_steps.csv`
    /// and `dynamic_composition.csv` (`docs/cli.md`); an empty CSV field is
    /// `null`.
    pub fn snapshot_json(&self) -> Result<String, String> {
        self.table_json(&self.series.steps)
    }

    /// Only the latest accepted step (the initial target before the first
    /// step), for sending incremental composition updates to the page.
    pub fn latest_step_json(&self) -> Result<String, String> {
        self.table_json(self.series.steps.last_chunk::<1>().expect("step 0 exists"))
    }

    fn table_json(&self, steps: &[StepRow]) -> Result<String, String> {
        let snapshot = json!({
            "rejected_attempts": self.series.rejected_attempts,
            "steps": dynamic_steps_table(&self.species, self.retention, steps),
            "composition": dynamic_composition_table(&self.species, steps),
        });
        serde_json::to_string(&snapshot).map_err(|e| e.to_string())
    }
}

/// The element table of `lindhard::elements` as JSON: an array of
/// `{"symbol", "z", "atomic_weight", "weight_is_mass_number",
/// "density_g_cm3", "default_displacement_ev", "default_surface_binding_ev"}`,
/// with `null` where the table records no value.
pub fn elements_json() -> String {
    let rows: Vec<Value> = lindhard::elements::ELEMENTS
        .iter()
        .map(|e| {
            json!({
                "symbol": e.symbol,
                "z": e.z,
                "atomic_weight": e.atomic_weight,
                "weight_is_mass_number": e.weight_is_mass_number,
                "density_g_cm3": e.density_g_cm3,
                "default_displacement_ev": e.default_displacement_ev,
                "default_surface_binding_ev": e.default_surface_binding_ev,
            })
        })
        .collect();
    Value::Array(rows).to_string()
}
