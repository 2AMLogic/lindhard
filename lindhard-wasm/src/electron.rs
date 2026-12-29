//! A synchronous, steppable electron run for a worker.

use std::cell::RefCell;
use std::collections::BTreeMap;
use std::sync::Mutex;

use lindhard::electron::data::CrossSectionTable;
use lindhard::electron::transport::{ElectronTally, LayerTables};
use lindhard::input::electron::assemble::{self, Engine, CHUNK_SIZE};
use lindhard::input::electron::table_inputs::{table_inputs, TableKind};
use lindhard::input::electron::{ElectronInput, ResolvedElectron, ResolvedElectronMaterial};
use lindhard::tally::electron::ElectronHistory;
use lindhard::tally::{ElectronReport, FullElectronTally, TrajectoryConfig, VoxelReport};
use serde::Serialize;

thread_local! {
    // A browser worker owns its module and its data-file namespace.
    static FILES: RefCell<BTreeMap<String, Vec<u8>>> = const { RefCell::new(BTreeMap::new()) };
}

static TABLES: Mutex<BTreeMap<String, CrossSectionTable>> = Mutex::new(BTreeMap::new());

fn cached_table(
    r: &ResolvedElectron,
    m: &ResolvedElectronMaterial,
    kind: TableKind,
) -> Result<CrossSectionTable, String> {
    let key = serde_json::to_string(&table_inputs(r, m, kind)).map_err(|e| e.to_string())?;
    let mut cache = TABLES.lock().map_err(|e| e.to_string())?;
    if let Some(table) = cache.get(&key) {
        return Ok(table.clone());
    }
    let table = match kind {
        TableKind::Elastic => assemble::elastic_table(r, &m.material),
        TableKind::Inelastic => assemble::inelastic_table(r, m),
    }
    .map_err(|e| format!("electron.materials.{}: {} table: {e}", m.name, kind.label()))?;
    cache.insert(key, table.clone());
    Ok(table)
}

fn build_engine(r: &ResolvedElectron) -> Result<Engine, String> {
    let mut tables = Vec::new();
    let mut shells = Vec::new();
    for m in &r.materials {
        tables.push(LayerTables {
            elastic: cached_table(r, m, TableKind::Elastic)?,
            inelastic: cached_table(r, m, TableKind::Inelastic)?,
        });
        shells.push(assemble::shell_tables(r, m).map_err(|e| e.to_string())?);
    }
    let built = assemble::MaterialTables::new(r, tables, shells).map_err(|e| e.to_string())?;
    assemble::transport(r, &built).map_err(|e| e.to_string())
}

#[derive(Serialize)]
struct Report {
    #[serde(flatten)]
    tally: ElectronReport,
    psf: Option<assemble::PsfOutcome>,
    voxel: Option<VoxelReport>,
}

#[derive(Serialize)]
struct Trajectories {
    histories: Vec<ElectronHistory>,
}

/// A seeded electron run, accumulated in global history order.
#[derive(Debug)]
pub struct ElectronSimulation {
    input: ResolvedElectron,
    engine: Engine,
    fresh: FullElectronTally,
    tally: FullElectronTally,
    pending: Vec<ElectronHistory>,
}

impl ElectronSimulation {
    /// Register or replace the exact bytes of a named data file for subsequent
    /// constructors on this thread.
    pub fn set_data_file(path: &str, bytes: &[u8]) {
        FILES.with_borrow_mut(|files| files.insert(path.to_owned(), bytes.to_vec()));
    }

    /// Release the registered file bytes on this thread. Live runs own their resolved inputs.
    pub fn clear_data_files() {
        FILES.with_borrow_mut(BTreeMap::clear);
    }

    /// Resolve electron TOML against the registered files and prepare its engine.
    pub fn new(toml: &str, record_histories: u32, max_points: u32) -> Result<Self, String> {
        let parsed =
            ElectronInput::from_toml_str(toml).map_err(|e| format!("electron input: {e}"))?;
        if !(1..=1_000_000).contains(&parsed.run.histories) {
            return Err("run.histories must be between 1 and 1000000".into());
        }
        let input = FILES
            .with_borrow(|files| parsed.resolve_with_files(files))
            .map_err(|e| e.to_string())?;
        input.beam.validate().map_err(|e| e.to_string())?;
        let engine = build_engine(&input)?;
        let mut fresh = engine
            .tally(input.tally.clone())
            .map_err(|e| e.to_string())?
            .with_trajectories(TrajectoryConfig {
                max_histories: record_histories.into(),
                max_points: max_points as usize,
            });
        if let Some(g) = input.voxel_grid {
            fresh = fresh.with_voxel_grid(g);
        }
        Ok(Self {
            input,
            engine,
            tally: fresh.clone(),
            fresh,
            pending: Vec::new(),
        })
    }

    /// Advance by whole CLI chunks, returning cumulative progress. A failed
    /// history discards this step and preserves all earlier results.
    pub fn step(&mut self, count: u32) -> Result<u32, String> {
        let done = self.tally.histories();
        if count == 0 || self.done() {
            return Ok(done as u32);
        }
        let run = &self.input.input.run;
        let end = ((done + u64::from(count)).div_ceil(CHUNK_SIZE) * CHUNK_SIZE).min(run.histories);
        let mut tally = self.tally.clone();
        let mut recorded = Vec::new();
        for start in (done..end).step_by(CHUNK_SIZE as usize) {
            let mut part = self.fresh.clone();
            for i in start..(start + CHUNK_SIZE).min(end) {
                let mut rng = lindhard::rng::stream(run.seed, i);
                let primary = &self.input.primary;
                let beam = &self.input.beam;
                match &self.engine {
                    Engine::Stack(t) => t.history_beam(&mut part, &mut rng, i, primary, beam),
                    Engine::Csg(t) => t.history_beam(&mut part, &mut rng, i, primary, beam),
                }
                .map_err(|e| e.to_string())?;
            }
            recorded.append(&mut part.take_trajectories());
            tally.merge(part);
        }
        self.tally = tally;
        self.pending.append(&mut recorded);
        Ok(end as u32)
    }

    /// Primary histories the run asks for (`run.histories`).
    pub fn total(&self) -> u32 {
        u32::try_from(self.input.input.run.histories).unwrap_or(u32::MAX)
    }

    /// Whether all requested primary histories have completed.
    pub fn done(&self) -> bool {
        self.tally.histories() == self.input.input.run.histories
    }

    /// Cumulative electron report, including configured PSF fits and voxel results.
    pub fn report_json(&self) -> Result<String, String> {
        let tally = self.tally.report();
        let psf = assemble::psf_outcome(&self.input, &tally);
        serde_json::to_string(&Report {
            tally,
            psf,
            voxel: self.tally.voxel_report(),
        })
        .map_err(|e| e.to_string())
    }

    /// Drain recorded histories in global index order.
    pub fn take_trajectories_json(&mut self) -> String {
        serde_json::to_string(&Trajectories {
            histories: std::mem::take(&mut self.pending),
        })
        .expect("trajectory fields serialize to JSON")
    }

    /// The non-fatal warnings from resolving this input.
    pub fn warnings(&self) -> Vec<String> {
        self.input.warnings.clone()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sessions_reuse_table_storage_by_resolved_inputs() {
        const TOML: &str = include_str!("../tests/electron.toml");
        const ELF: &str = include_str!("../../examples/electron/synthetic_plasmon_elf.toml");
        let path = "synthetic_plasmon_elf.toml";
        ElectronSimulation::set_data_file(path, ELF.as_bytes());
        let mut first = ElectronSimulation::new(TOML, 0, 0).unwrap();
        let second =
            ElectronSimulation::new(&TOML.replace("seed = 11", "seed = 12"), 5, 80).unwrap();
        fn tables(s: &ElectronSimulation) -> &LayerTables {
            &s.engine.stack().unwrap().layer_tables()[0]
        }
        first.step(1).unwrap();
        first.step(1).unwrap();
        assert!(std::ptr::eq(
            tables(&first).elastic.parts(),
            tables(&second).elastic.parts()
        ));
        assert!(std::ptr::eq(
            tables(&first).inelastic.parts(),
            tables(&second).inelastic.parts()
        ));

        let changed = ELF.replace("3.316879114642337", "0.15");
        ElectronSimulation::set_data_file(path, changed.as_bytes());
        let third = ElectronSimulation::new(TOML, 0, 0).unwrap();
        assert!(std::ptr::eq(
            tables(&first).elastic.parts(),
            tables(&third).elastic.parts()
        ));
        assert_ne!(
            tables(&first).inelastic.inverse_mfp_per_m(),
            tables(&third).inelastic.inverse_mfp_per_m()
        );
        let fresh = assemble::inelastic_table(&third.input, &third.input.materials[0]).unwrap();
        assert_eq!(tables(&third).inelastic, fresh);
    }
}
