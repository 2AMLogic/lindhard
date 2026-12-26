//! Dynamic-target CSV and `dynamic_summary.json` writers.

use lindhard::ion::dynamic::{dynamic_composition_table, dynamic_steps_table};

use super::*;

/// `dynamic_steps.csv`: one row per accepted fluence step (step 0 is the
/// initial target), with cumulative yields. Layout in `docs/cli.md`.
pub fn dynamic_steps_csv(d: &DynamicSimulation) -> String {
    dynamic_steps_table(&d.species, d.retention, &d.steps).to_csv()
}

/// `dynamic_composition.csv`: the slab profile after every step (step 0 is the
/// initial target), one row per step and slab.
pub fn dynamic_composition_csv(d: &DynamicSimulation) -> String {
    dynamic_composition_table(&d.species, &d.steps).to_csv()
}

#[derive(Serialize)]
struct DynamicFiles {
    steps: &'static str,
    composition: &'static str,
}

#[derive(Serialize)]
struct DynamicTotals {
    ions: u64,
    steps: u64,
    rejected_attempts: u64,
    fluence_cm2: f64,
    n_slabs_initial: usize,
    n_slabs_final: usize,
    thickness_initial_nm: f64,
    thickness_final_nm: f64,
    backscattered_per_ion: f64,
    transmitted_per_ion: f64,
    sputtered_per_ion: f64,
    /// Present only with erosion on, so the summary of a run without it is
    /// byte-identical to what it was before erosion existed.
    #[serde(skip_serializing_if = "Option::is_none")]
    recession_nm: Option<f64>,
}

#[derive(Serialize)]
struct DynamicSummary<'a> {
    format: Format,
    software: Software,
    input: &'a lindhard::input::Input,
    models: Vec<ModelInfo>,
    species: Vec<&'static str>,
    totals: DynamicTotals,
    files: DynamicFiles,
    run: RunInfo,
}

/// `dynamic_summary.json`: the echoed input, the models, run totals and the
/// file list. Everything except the `run` object is a pure function of the
/// input, so it is byte-identical at any thread count.
pub fn dynamic_summary_json(r: &Resolved, d: &DynamicSimulation) -> serde_json::Result<String> {
    let first = d.steps.first().expect("step 0");
    let last = d.steps.last().expect("step 0");
    let thickness = |s: &crate::dynamic::StepRow| -> f64 {
        s.slabs.iter().map(|b| b.back_m - b.front_m).sum::<f64>() / NM
    };
    let n = last.cumulative.histories.max(1) as f64;
    let summary = DynamicSummary {
        format: Format {
            name: DYNAMIC_FORMAT_NAME,
            version: FORMAT_VERSION,
        },
        software: software(),
        input: &r.input,
        models: r.models(),
        species: d.species.iter().map(|&z| symbol(z)).collect(),
        totals: DynamicTotals {
            ions: last.ions_done,
            steps: last.step,
            rejected_attempts: d.rejected_attempts,
            fluence_cm2: last.fluence_m2 * 1e-4,
            n_slabs_initial: first.slabs.len(),
            n_slabs_final: last.slabs.len(),
            thickness_initial_nm: thickness(first),
            thickness_final_nm: thickness(last),
            backscattered_per_ion: last.cumulative.backscattered as f64 / n,
            transmitted_per_ion: last.cumulative.transmitted as f64 / n,
            sputtered_per_ion: last.cumulative.sputtered_total() as f64 / n,
            recession_nm: r
                .input
                .dynamic
                .as_ref()
                .is_some_and(|d| d.erosion)
                .then_some(last.recession_m / NM),
        },
        files: DynamicFiles {
            steps: DYNAMIC_STEPS_FILE,
            composition: DYNAMIC_COMPOSITION_FILE,
        },
        run: d.info,
    };
    let mut s = serde_json::to_string_pretty(&summary)?;
    s.push('\n');
    Ok(s)
}
