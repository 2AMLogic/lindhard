//! Python access to the CLI's stopping tables and their output columns.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use lindhard_cli::stopping_table::{self, Table, TableInput, UnitsSpec};
use numpy::{IntoPyArray, PyArray1, PyArrayMethods};
use pyo3::exceptions::PyOSError;
use pyo3::prelude::*;
use pyo3::types::PyTuple;

use crate::errors;
use crate::run::io_err;

/// A batch of ion stopping tables, in the TOML schema of `lindhard stopping-table`.
#[pyclass(module = "lindhard")]
pub(crate) struct StoppingTable {
    input: Arc<TableInput>,
    #[pyo3(get, set)]
    base_dir: Option<PathBuf>,
}

#[pymethods]
impl StoppingTable {
    /// Parse a CLI input document. Relative data paths resolve against `base_dir`.
    #[staticmethod]
    #[pyo3(signature = (text, base_dir=None))]
    fn from_toml(text: &str, base_dir: Option<PathBuf>) -> PyResult<Self> {
        let input = TableInput::from_toml_str(text).map_err(errors::input)?;
        Ok(Self {
            input: Arc::new(input),
            base_dir,
        })
    }

    /// Read a CLI input file and resolve relative data paths against its parent.
    #[staticmethod]
    fn from_toml_file(path: PathBuf) -> PyResult<Self> {
        let path = std::path::absolute(&path).map_err(|e| io_err(&path, e))?;
        let text = std::fs::read_to_string(&path).map_err(|e| io_err(&path, e))?;
        let input = TableInput::from_toml_str(&text)
            .map_err(|e| errors::input(format!("{}: invalid input: {e}", path.display())))?;
        Ok(Self {
            input: Arc::new(input),
            base_dir: path.parent().map(Path::to_owned),
        })
    }

    /// Serialize the configuration as a CLI input document.
    fn to_toml(&self) -> PyResult<String> {
        self.input.to_toml_string().map_err(errors::input)
    }

    /// Compute all pairs with the GIL released. A grid, input or model error
    /// raises `InputError`; model advisories are issued as `UserWarning`.
    fn run(&self, py: Python<'_>) -> PyResult<StoppingTableResult> {
        let base = self.base_dir.as_deref().unwrap_or(Path::new("."));
        let tables = py
            .detach(|| stopping_table::compute(&self.input, base))
            .map_err(|e| errors::input(format!("{e:#}")))?;
        let mut pairs = Vec::with_capacity(tables.len());
        for table in &tables {
            for warning in &table.warnings {
                py.import("warnings")?.call_method1("warn", (warning,))?;
            }
            pairs.push(StoppingTableSeries::new(py, table, self.input.units));
        }
        Ok(StoppingTableResult {
            input: Arc::clone(&self.input),
            raw: tables,
            tables: PyTuple::new(py, pairs)?.unbind(),
        })
    }
}

/// The stopping columns of one ion in one target, in input energy order.
/// Each column is a read-only, contiguous NumPy float64 array.
#[pyclass(module = "lindhard", frozen, get_all)]
pub(crate) struct StoppingTableSeries {
    ion: &'static str,
    target: String,
    energy_ev: Py<PyArray1<f64>>,
    electronic_stopping: Py<PyArray1<f64>>,
    nuclear_stopping: Py<PyArray1<f64>>,
    total_stopping: Py<PyArray1<f64>>,
    csda_range: Option<Py<PyArray1<f64>>>,
    csda_range_m: Option<Py<PyArray1<f64>>>,
}

/// Transfer the column buffer to NumPy. Every access shares this allocation.
fn column(py: Python<'_>, values: Vec<f64>) -> Py<PyArray1<f64>> {
    let array = values.into_pyarray(py);
    array.readwrite().make_nonwriteable();
    array.unbind()
}

impl StoppingTableSeries {
    fn new(py: Python<'_>, table: &Table, units: UnitsSpec) -> Self {
        let len = table.rows.len();
        let mut energy = Vec::with_capacity(len);
        let mut electronic = Vec::with_capacity(len);
        let mut nuclear = Vec::with_capacity(len);
        let mut total = Vec::with_capacity(len);
        let mut range = Vec::new();
        for row in table.output_rows(units) {
            energy.push(row.energy_ev);
            electronic.push(row.electronic_stopping);
            nuclear.push(row.nuclear_stopping);
            total.push(row.total_stopping);
            range.extend(row.csda_range);
        }
        Self {
            ion: table.ion_symbol(),
            target: table.target.clone(),
            energy_ev: column(py, energy),
            electronic_stopping: column(py, electronic),
            nuclear_stopping: column(py, nuclear),
            total_stopping: column(py, total),
            csda_range_m: (!range.is_empty())
                .then(|| column(py, table.rows.iter().filter_map(|r| r.range_m).collect())),
            csda_range: (!range.is_empty()).then(|| column(py, range)),
        }
    }
}

/// A computed batch. `tables` contains one series per ion and target, ions outermost.
#[pyclass(module = "lindhard", frozen)]
pub(crate) struct StoppingTableResult {
    input: Arc<TableInput>,
    raw: Vec<Table>,
    #[pyo3(get)]
    tables: Py<PyTuple>,
}

#[pymethods]
impl StoppingTableResult {
    /// The unit of the electronic, nuclear and total stopping columns.
    #[getter]
    fn stopping_unit(&self) -> &'static str {
        self.input.units.stopping.label()
    }

    /// The configured unit of the `csda_range` column.
    #[getter]
    fn range_unit(&self) -> &'static str {
        self.input.units.range.label()
    }

    /// The CLI's stopping_table.json as a dict, including rows and provenance.
    fn summary<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let text = py
            .detach(|| stopping_table::table_json(&self.input, &self.raw))
            .map_err(|e| errors::run(&e))?;
        py.import("json")?.call_method1("loads", (text,))
    }

    /// Publish stopping_table.csv and stopping_table.json using the CLI writer.
    fn write(&self, py: Python<'_>, out_dir: PathBuf) -> PyResult<()> {
        py.detach(|| stopping_table::write(&out_dir, &self.input, &self.raw))
            .map_err(|e| PyOSError::new_err(format!("{e:#}")))
    }
}
