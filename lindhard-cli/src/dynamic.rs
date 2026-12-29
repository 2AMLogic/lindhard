//! Run a resolved input with a `[dynamic]` section: the fluence stepping loop
//! of `lindhard::ion::dynamic` on a rayon pool of the requested size. Shared
//! by the CLI and anything else that calls it, so the numbers are the same.
//! The setup of the run and the per-step records are the library's
//! ([`DynamicSetup`], [`StepSeries`]); this module adds the pool and timing.

use std::time::Instant;

use anyhow::{Context, Result};
use lindhard::input::Resolved;
use lindhard::ion::dynamic::{DynamicSetup, StepSeries};
use lindhard::ion::scattering::ScatteringTable;

pub use lindhard::ion::dynamic::{SlabRow, StepRow};

use crate::output::RunInfo;

/// Everything a finished dynamic run produced.
#[derive(Debug)]
pub struct DynamicSimulation {
    /// Atomic numbers of every species the run can contain, sorted: the beam
    /// species and every element of the target.
    pub species: Vec<u8>,
    /// Whether any retention limit was set (adds the re-emission columns).
    pub retention: bool,
    /// Step 0 (the initial target) and every accepted step.
    pub steps: Vec<StepRow>,
    /// Attempts that were rejected and retried, over the whole run.
    pub rejected_attempts: u64,
    /// The scattering table the run used.
    pub table: ScatteringTable,
    /// Thread count and timings (the only thread-dependent part of the output).
    pub info: RunInfo,
}

/// Run `r` (which must have a `[dynamic]` section) on `threads` workers
/// (`None`: all available cores). The thread count never changes the results.
pub fn simulate_dynamic(r: &Resolved, threads: Option<usize>) -> Result<DynamicSimulation> {
    r.input
        .dynamic
        .as_ref()
        .context("the input has no [dynamic] section")?;
    let pool = crate::pool::build(threads)?;

    let t0 = Instant::now();
    let table = r.scattering_table();
    let table_build_s = t0.elapsed().as_secs_f64();

    let setup = DynamicSetup::new(r)?;
    let stopping = r.stopping_model();
    let mut run = setup.run(&*stopping, &table)?;
    let mut series = StepSeries::new(&run);
    let t1 = Instant::now();
    pool.install(|| {
        while series.advance(&mut run)? {}
        anyhow::Ok(())
    })?;
    let transport_s = t1.elapsed().as_secs_f64();
    let info = RunInfo {
        threads: pool.current_num_threads(),
        table_build_s,
        transport_s,
        ions_per_s: run.ions_done() as f64 / transport_s.max(f64::MIN_POSITIVE),
    };
    Ok(DynamicSimulation {
        species: setup.species().to_vec(),
        retention: setup.has_retention(),
        steps: series.steps,
        rejected_attempts: series.rejected_attempts,
        table,
        info,
    })
}
