//! The per-step and per-slab tables of a dynamic run: the columns of
//! `dynamic_steps.csv` and `dynamic_composition.csv` (`docs/cli.md`), defined
//! once for every front end.

use std::fmt::Write as _;

use crate::elements::element;

use super::StepRow;

const NM: f64 = 1e-9;

fn symbol(z: u8) -> &'static str {
    element(z).expect("validated").symbol
}

/// One value of a [`DynamicTable`].
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize)]
#[serde(untagged)]
pub enum Cell {
    /// An integer count or number.
    Count(u64),
    /// A physical value.
    Value(f64),
    /// No value (serialized as `null`, an empty CSV field).
    Empty(()),
}

/// Named columns and rows of equal length.
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub struct DynamicTable {
    /// Column names.
    pub columns: Vec<String>,
    /// One row per record.
    pub rows: Vec<Vec<Cell>>,
}

impl DynamicTable {
    /// The table as CSV with a header line. Values are written in the shortest
    /// form that reads back exactly.
    pub fn to_csv(&self) -> String {
        let mut out = self.columns.join(",");
        out.push('\n');
        for row in &self.rows {
            for (i, cell) in row.iter().enumerate() {
                if i > 0 {
                    out.push(',');
                }
                match cell {
                    Cell::Count(n) => write!(out, "{n}").unwrap(),
                    Cell::Value(x) => write!(out, "{x:?}").unwrap(),
                    Cell::Empty(()) => {}
                }
            }
            out.push('\n');
        }
        out
    }
}

/// `dynamic_steps.csv`: one row per record (step 0 is the initial target),
/// with cumulative yields. `species` and `retention` are those of the run's
/// [`DynamicSetup`](super::DynamicSetup).
pub fn dynamic_steps_table(species: &[u8], retention: bool, steps: &[StepRow]) -> DynamicTable {
    let mut columns: Vec<String> = [
        "step",
        "first_index",
        "ions",
        "ions_done",
        "fluence_cm2",
        "attempts",
        "max_change",
        "clamped",
        "removed_slabs",
        "n_slabs",
        "surface_nm",
        "thickness_nm",
        "cum_backscattered",
        "cum_transmitted",
        "cum_stopped_in_target",
        "cum_stopped_in_substrate",
        "cum_sputtered",
        "sputter_yield",
        "cum_recoils_transmitted",
    ]
    .map(String::from)
    .to_vec();
    columns.extend(
        species
            .iter()
            .map(|&z| format!("cum_sputtered_{}", symbol(z))),
    );
    if retention {
        columns.extend(
            species
                .iter()
                .map(|&z| format!("cum_re_emitted_atoms_per_cm2_{}", symbol(z))),
        );
    }
    let rows = steps
        .iter()
        .map(|s| {
            use Cell::{Count, Empty, Value};
            let y = &s.cumulative;
            let thickness: f64 = s.slabs.iter().map(|b| b.back_m - b.front_m).sum();
            let sputtered = y.sputtered_total();
            let per_ion = if y.histories > 0 {
                Value(sputtered as f64 / y.histories as f64)
            } else {
                Empty(())
            };
            let mut row = vec![
                Count(s.step),
                Count(s.first_index),
                Count(s.ions),
                Count(s.ions_done),
                Value(s.fluence_m2 * 1e-4),
                Count(s.attempts.into()),
                Value(s.max_change),
                Count(s.clamped.into()),
                Count(s.removed_slabs as u64),
                Count(s.slabs.len() as u64),
                Value(s.recession_m / NM),
                Value(thickness / NM),
                Count(y.backscattered),
                Count(y.transmitted),
                Count(y.primaries_in_slabs),
                Count(y.primaries_in_substrate),
                Count(sputtered),
                per_ion,
                Count(y.recoils_transmitted),
            ];
            row.extend(
                species
                    .iter()
                    .map(|z| Count(y.sputtered.get(z).copied().unwrap_or(0))),
            );
            if retention {
                row.extend(
                    species
                        .iter()
                        .map(|z| Value(s.re_emitted_m2.get(z).copied().unwrap_or(0.0) * 1e-4)),
                );
            }
            row
        })
        .collect();
    DynamicTable { columns, rows }
}

/// `dynamic_composition.csv`: the slab profile of every record, one row per
/// step and slab.
pub fn dynamic_composition_table(species: &[u8], steps: &[StepRow]) -> DynamicTable {
    let mut columns: Vec<String> = ["step", "slab", "front_nm", "back_nm", "thickness_nm"]
        .map(String::from)
        .to_vec();
    columns.extend(
        species
            .iter()
            .map(|&z| format!("atoms_per_cm2_{}", symbol(z))),
    );
    columns.extend(species.iter().map(|&z| format!("fraction_{}", symbol(z))));
    let mut rows = Vec::new();
    for s in steps {
        for (i, b) in s.slabs.iter().enumerate() {
            use Cell::{Count, Value};
            let mut row = vec![
                Count(s.step),
                Count(i as u64),
                Value(b.front_m / NM),
                Value(b.back_m / NM),
                Value((b.back_m - b.front_m) / NM),
            ];
            let get = |z: u8| {
                b.inventory
                    .iter()
                    .find(|&&(zz, _)| zz == z)
                    .map_or(0.0, |&(_, a)| a)
            };
            let total: f64 = b.inventory.iter().map(|&(_, a)| a).sum();
            row.extend(species.iter().map(|&z| Value(get(z) * 1e-4)));
            row.extend(species.iter().map(|&z| Value(get(z) / total)));
            rows.push(row);
        }
    }
    DynamicTable { columns, rows }
}
