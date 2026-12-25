//! [`ElectronRun`] and [`ElectronRunResult`]: an electron run (an input with
//! an `[electron]` table) and its tallies.
//!
//! The configuration is the library's own [`ElectronInput`] and the run is the
//! CLI's driver ([`lindhard_cli::electron::simulate_electron`]); the summary
//! is the CLI's `electron_summary.json` and the arrays are computed with the
//! expressions of the CLI's CSV writers
//! ([`lindhard_cli::electron::spectra_csv`] and friends), so a result equals
//! the command's for the same input and seed. Nothing about the physics, the
//! schema or the table construction is duplicated here.

use std::path::PathBuf;

use lindhard::input::electron::{ElectronInput, ResolvedElectron};
use lindhard::tally::{ChargeCells, ElectronReport, FaceEmission};
use lindhard_cli::electron::{self, ElectronSimulation};
use lindhard_cli::output::NM;
use lindhard_cli::publish::publish_electron;
use lindhard_cli::table_cache::TableCache;
use numpy::{IntoPyArray, PyArrayMethods};
use pyo3::exceptions::{PyOSError, PyUserWarning};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

use crate::build_id;
use crate::errors;
use crate::result::Histogram;
use crate::run::io_err;

/// An electron run: the whole input document of an electron `lindhard run`
/// (the `[electron]` table, the target and `[run]`), read from the CLI's TOML
/// schema.
///
/// The first increment is TOML-first: `ElectronRun.from_toml(text)` and
/// `ElectronRun.from_toml_file(path)` parse the document, `to_toml()` writes
/// it back, and `histories`, `seed` and `threads` can be changed. Relative
/// paths to optical-ELF and other data files resolve against `base_dir`,
/// which `from_toml_file` sets to the file's directory (the working directory
/// otherwise), as the command resolves them.
#[pyclass(module = "lindhard")]
#[derive(Debug)]
pub struct ElectronRun {
    input: ElectronInput,
    #[pyo3(get, set)]
    base_dir: Option<PathBuf>,
}

#[pymethods]
impl ElectronRun {
    /// Parse a TOML document in the CLI's electron schema.
    ///
    /// Raises `InputError` naming the key for an unknown key, a missing key or
    /// a wrong type.
    #[staticmethod]
    #[pyo3(signature = (text, base_dir=None))]
    fn from_toml(text: &str, base_dir: Option<PathBuf>) -> PyResult<Self> {
        let input = ElectronInput::from_toml_str(text).map_err(errors::input)?;
        Ok(Self { input, base_dir })
    }

    /// Read and parse a TOML file; relative data-file paths resolve against
    /// its directory. Raises `FileNotFoundError` or `OSError` naming the path
    /// if it cannot be read.
    #[staticmethod]
    fn from_toml_file(path: PathBuf) -> PyResult<Self> {
        let text = std::fs::read_to_string(&path).map_err(|e| io_err(&path, e))?;
        let input = ElectronInput::from_toml_str(&text)
            .map_err(|e| errors::input(format!("{}: invalid input: {e}", path.display())))?;
        let base_dir = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .map(PathBuf::from);
        Ok(Self { input, base_dir })
    }

    /// The run as a TOML document in the CLI's schema. Parsing it with
    /// `ElectronRun.from_toml` gives back an equal run.
    fn to_toml(&self) -> PyResult<String> {
        self.input.to_toml_string().map_err(errors::input)
    }

    /// Check the run, including reading its data files, without building
    /// tables or transporting. Returns the list of warnings (the CLI prints
    /// them on stderr); raises `InputError` naming the field or file if the
    /// run is invalid.
    fn validate(&self) -> PyResult<Vec<String>> {
        Ok(self.resolve(&self.input)?.warnings)
    }

    /// Build the cross-section tables, run the histories and return an
    /// `ElectronRunResult`.
    ///
    /// `histories`, `seed` and `threads` override the run's own values for
    /// this call only. The GIL is released while the tables are built and
    /// transport runs. Results depend only on the input and the seed, never on
    /// `threads`.
    ///
    /// `table_cache` names a directory (created if missing) of built tables,
    /// as `lindhard run --table-cache`: tables found there are read instead of
    /// built, with bit-identical results, and `summary()` says which under
    /// each table's `source`. Entries are keyed on the bytes of this compiled
    /// extension module, so a rebuilt extension never reads an older one's
    /// tables; they are therefore not shared with the `lindhard` command.
    /// Raises `OSError` naming the path if the directory cannot be used.
    ///
    /// Raises `InputError` for an invalid configuration (resolution warnings
    /// are issued as `UserWarning`) and `RunError` if table construction or
    /// transport fails.
    #[pyo3(signature = (*, histories=None, seed=None, threads=None, table_cache=None))]
    fn run(
        &self,
        py: Python<'_>,
        histories: Option<u64>,
        seed: Option<u64>,
        threads: Option<usize>,
        table_cache: Option<PathBuf>,
    ) -> PyResult<ElectronRunResult> {
        let mut input = self.input.clone();
        if let Some(n) = histories {
            input.run.histories = n;
        }
        if let Some(s) = seed {
            input.run.seed = s;
        }
        if threads.is_some() {
            input.run.threads = threads;
        }
        let resolved = self.resolve(&input)?;
        for w in &resolved.warnings {
            PyErr::warn(
                py,
                &py.get_type::<PyUserWarning>(),
                &std::ffi::CString::new(w.as_str()).unwrap_or_default(),
                1,
            )?;
        }
        let cache = match table_cache {
            None => None,
            Some(dir) => {
                let build = build_id::extension()?;
                Some(
                    py.detach(|| TableCache::with_build(dir, build))
                        .map_err(|e| PyOSError::new_err(format!("{e:#}")))?,
                )
            }
        };
        let sim = py
            .detach(|| electron::simulate_electron(&resolved, input.run.threads, cache.as_ref()))
            .map_err(|e| errors::run(&e))?;
        Ok(ElectronRunResult { resolved, sim })
    }

    /// Number of primary electron histories.
    #[getter]
    fn histories(&self) -> u64 {
        self.input.run.histories
    }

    #[setter]
    fn set_histories(&mut self, histories: u64) {
        self.input.run.histories = histories;
    }

    /// Run seed.
    #[getter]
    fn seed(&self) -> u64 {
        self.input.run.seed
    }

    #[setter]
    fn set_seed(&mut self, seed: u64) {
        self.input.run.seed = seed;
    }

    /// Worker threads (`None`: all available cores). Never changes results.
    #[getter]
    fn threads(&self) -> Option<usize> {
        self.input.run.threads
    }

    #[setter]
    fn set_threads(&mut self, threads: Option<usize>) {
        self.input.run.threads = threads;
    }

    fn __repr__(&self) -> String {
        format!(
            "ElectronRun(energy_ev={}, histories={}, seed={})",
            self.input.electron.beam.energy_ev, self.input.run.histories, self.input.run.seed
        )
    }
}

impl ElectronRun {
    /// The input resolved as `run()` does (for the direct exposure mode).
    pub(crate) fn resolve_input(&self) -> PyResult<ResolvedElectron> {
        self.resolve(&self.input)
    }

    fn resolve(&self, input: &ElectronInput) -> PyResult<ResolvedElectron> {
        let base = self
            .base_dir
            .as_deref()
            .unwrap_or_else(|| std::path::Path::new("."));
        input.resolve_in(base).map_err(errors::input)
    }
}

/// The columns of one charge CSV file as arrays of the grid's `shape`, added to
/// `d`. `order` is the cell index of each row in the CSV's row order.
fn set_charge<'py, const N: usize>(
    d: &Bound<'py, PyDict>,
    cells: &ChargeCells,
    order: &[usize],
    shape: [usize; N],
    histories: u64,
) -> PyResult<()>
where
    [usize; N]: numpy::ndarray::IntoDimension,
{
    let py = d.py();
    macro_rules! set {
        ($key:literal, $value:expr) => {
            d.set_item(
                $key,
                order
                    .iter()
                    .map($value)
                    .collect::<Vec<_>>()
                    .into_pyarray(py)
                    .reshape(shape)?,
            )?
        };
    }
    set!("stopped_primary", |&i| cells.counts[i].stopped_primary);
    set!("stopped_secondary", |&i| cells.counts[i].stopped_secondary);
    set!("created_by_primary", |&i| cells.counts[i]
        .created_by_primary);
    set!("created_by_secondary", |&i| cells.counts[i]
        .created_by_secondary);
    set!("net", |&i| cells.counts[i].net());
    set!("net_per_primary", |&i| cells
        .net_per_primary(i, histories)
        .0);
    set!("net_per_primary_se", |&i| cells
        .net_per_primary(i, histories)
        .1);
    Ok(())
}

/// The result of `ElectronRun.run()`.
///
/// * `summary()`: the command's `electron_summary.json` as a dict (input
///   echo, models and provenance, transport metadata, table diagnostics,
///   energy budget, yields, per-layer deposition, PSF totals and fits, and a
///   `run` block of thread count and timings, the only part that depends on
///   `threads`).
/// * `escape_spectra`: per face, `Histogram`s of the escaping electrons.
/// * `cartesian`, `cylindrical`: the configured energy-deposition grids as
///   dicts of NumPy arrays, or `None` if the input does not configure them.
/// * `charge_cartesian`, `charge_cylindrical`, `psf`, `exposure_histogram`:
///   the other configured tallies, or `None`.
/// * `write(dir)`: the command's output files.
///
/// The arrays are copies; the result is read-only.
#[pyclass(module = "lindhard", frozen)]
#[derive(Debug)]
pub struct ElectronRunResult {
    resolved: ResolvedElectron,
    sim: ElectronSimulation,
}

fn face_dict<'py>(
    py: Python<'py>,
    f: &FaceEmission,
    histories: u64,
) -> PyResult<Bound<'py, PyDict>> {
    let deg = 180.0 / std::f64::consts::PI;
    let d = PyDict::new(py);
    d.set_item(
        "energy",
        Histogram::from_lib(&f.energy_histogram, histories, 1.0, 1.0, "eV"),
    )?;
    d.set_item(
        "polar_slow",
        Histogram::from_lib(&f.slow.polar_histogram, histories, 1.0, deg, "deg"),
    )?;
    d.set_item(
        "polar_fast",
        Histogram::from_lib(&f.fast.polar_histogram, histories, 1.0, deg, "deg"),
    )?;
    Ok(d)
}

fn edges_nm(b: &lindhard::tally::Binning) -> Vec<f64> {
    (0..=b.bins).map(|i| b.edge(i) / NM).collect()
}

fn report(r: &ElectronSimulation) -> &ElectronReport {
    &r.report
}

#[pymethods]
impl ElectronRunResult {
    /// Primary histories run.
    #[getter]
    fn histories(&self) -> u64 {
        report(&self.sim).histories
    }

    /// Escape spectra of the escaping electrons, as the CLI's
    /// `electron_escape_spectra.csv` writes them: a dict with keys `"front"`
    /// and `"back"` (the back face of a finite stack; all counts are zero for a substrate),
    /// each a dict of three `Histogram`s: `energy` (all escaping electrons,
    /// eV) and `polar_slow` / `polar_fast` (polar angle in degrees from the
    /// outward normal of the slow, secondary-class and fast,
    /// backscattered-class electrons). `density` is per primary per eV or per
    /// degree.
    #[getter]
    fn escape_spectra<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let r = report(&self.sim);
        let d = PyDict::new(py);
        d.set_item("front", face_dict(py, &r.front, r.histories)?)?;
        d.set_item("back", face_dict(py, &r.back, r.histories)?)?;
        Ok(d)
    }

    /// The Cartesian energy-deposition grid (`[electron.tally.cartesian]`) or
    /// `None` if it is not configured. A dict with `x_edges_nm` (depth),
    /// `y_edges_nm`, `z_edges_nm` (lengths `n + 1`), `energy_ev` of shape
    /// `(nx, ny, nz)` (energy deposited in each voxel, summed over all
    /// histories, eV; index order `(ix, iy, iz)`, `z` fastest),
    /// `ev_per_primary_per_nm3` of the same shape (`energy_ev` divided by the
    /// histories and the voxel volume) and `outside_ev` (energy deposited
    /// outside the grid).
    #[getter]
    fn cartesian<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyDict>>> {
        let r = report(&self.sim);
        let Some(c) = r.deposition.cartesian.as_ref() else {
            return Ok(None);
        };
        let g = &c.grid;
        let shape = [g.x.bins, g.y.bins, g.z.bins];
        let n = r.histories.max(1) as f64;
        let v = g.voxel_volume_m3() / (NM * NM * NM);
        let dens: Vec<f64> = c.energy_ev.iter().map(|e| e / (n * v)).collect();
        let d = PyDict::new(py);
        d.set_item("x_edges_nm", edges_nm(&g.x).into_pyarray(py))?;
        d.set_item("y_edges_nm", edges_nm(&g.y).into_pyarray(py))?;
        d.set_item("z_edges_nm", edges_nm(&g.z).into_pyarray(py))?;
        d.set_item(
            "energy_ev",
            c.energy_ev.clone().into_pyarray(py).reshape(shape)?,
        )?;
        d.set_item(
            "ev_per_primary_per_nm3",
            dens.into_pyarray(py).reshape(shape)?,
        )?;
        d.set_item("outside_ev", c.outside_ev)?;
        Ok(Some(d))
    }

    /// The cylindrical energy-deposition grid (`[electron.tally.cylindrical]`,
    /// about the beam axis) or `None` if it is not configured. A dict with
    /// `r_edges_nm` and `depth_edges_nm` (lengths `n + 1`), `energy_ev` of
    /// shape `(nr, ndepth)` (energy deposited in each cell, summed over all
    /// histories, eV; index order `(ir, ix)`, depth fastest),
    /// `ev_per_primary_per_nm3` of the same shape (`energy_ev` divided by the
    /// histories and the annulus volume) and `outside_ev`.
    #[getter]
    fn cylindrical<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyDict>>> {
        let r = report(&self.sim);
        let Some(c) = r.deposition.cylindrical.as_ref() else {
            return Ok(None);
        };
        let g = &c.grid;
        let shape = [g.r.bins, g.depth.bins];
        let n = r.histories.max(1) as f64;
        let mut dens = Vec::with_capacity(c.energy_ev.len());
        for ir in 0..g.r.bins {
            let v = g.cell_volume_m3(ir) / (NM * NM * NM);
            for ix in 0..g.depth.bins {
                dens.push(c.at(ir, ix) / (n * v));
            }
        }
        let d = PyDict::new(py);
        d.set_item("r_edges_nm", edges_nm(&g.r).into_pyarray(py))?;
        d.set_item("depth_edges_nm", edges_nm(&g.depth).into_pyarray(py))?;
        d.set_item(
            "energy_ev",
            c.energy_ev.clone().into_pyarray(py).reshape(shape)?,
        )?;
        d.set_item(
            "ev_per_primary_per_nm3",
            dens.into_pyarray(py).reshape(shape)?,
        )?;
        d.set_item("outside_ev", c.outside_ev)?;
        Ok(Some(d))
    }

    /// Deposited charge on the Cartesian grid, as the CLI's
    /// `electron_charge_cartesian.csv` writes it, or `None` without
    /// `[electron.tally.cartesian]`. A dict with `x_edges_nm`, `y_edges_nm`,
    /// `z_edges_nm` and arrays of shape `(nx, ny, nz)`: `stopped_primary`,
    /// `stopped_secondary`, `created_by_primary`, `created_by_secondary`,
    /// `net` (stopped minus created, over all histories), `net_per_primary`
    /// and its standard error `net_per_primary_se`.
    #[getter]
    fn charge_cartesian<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyDict>>> {
        let r = report(&self.sim);
        let Some(c) = r.charge.cartesian.as_ref() else {
            return Ok(None);
        };
        let g = &c.grid;
        let mut order = Vec::with_capacity(c.cells.counts.len());
        for ix in 0..g.x.bins {
            for iy in 0..g.y.bins {
                for iz in 0..g.z.bins {
                    order.push(g.index(ix, iy, iz));
                }
            }
        }
        let d = PyDict::new(py);
        d.set_item("x_edges_nm", edges_nm(&g.x).into_pyarray(py))?;
        d.set_item("y_edges_nm", edges_nm(&g.y).into_pyarray(py))?;
        d.set_item("z_edges_nm", edges_nm(&g.z).into_pyarray(py))?;
        let shape = [g.x.bins, g.y.bins, g.z.bins];
        set_charge(&d, &c.cells, &order, shape, r.histories)?;
        Ok(Some(d))
    }

    /// Deposited charge on the cylindrical grid, as
    /// `electron_charge_cylindrical.csv`, or `None` without
    /// `[electron.tally.cylindrical]`. A dict with `r_edges_nm`,
    /// `depth_edges_nm` and the arrays of `charge_cartesian`, of shape
    /// `(nr, ndepth)`.
    #[getter]
    fn charge_cylindrical<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyDict>>> {
        let r = report(&self.sim);
        let Some(c) = r.charge.cylindrical.as_ref() else {
            return Ok(None);
        };
        let g = &c.grid;
        let mut order = Vec::with_capacity(c.cells.counts.len());
        for ir in 0..g.r.bins {
            for ix in 0..g.depth.bins {
                order.push(g.index(ir, ix));
            }
        }
        let d = PyDict::new(py);
        d.set_item("r_edges_nm", edges_nm(&g.r).into_pyarray(py))?;
        d.set_item("depth_edges_nm", edges_nm(&g.depth).into_pyarray(py))?;
        let shape = [g.r.bins, g.depth.bins];
        set_charge(&d, &c.cells, &order, shape, r.histories)?;
        Ok(Some(d))
    }

    /// The point-spread profile and its fits (`[electron.tally.psf]`), or
    /// `None`. Lengths are in **metres**, as in `electron_psf_profile.csv` and
    /// `electron_psf_parameters.csv`. A dict with `r_edges_m` (length
    /// `n + 1`), the per-bin arrays `r_center_m`, `area_m2`, `energy_ev`,
    /// `std_err_ev`, `density_ev_per_m2`, `density_std_err_ev_per_m2`,
    /// `fits` and `fit_errors` (`{model: message}` for fits that failed).
    /// `fits` maps each fitted model (`"double_gaussian"`,
    /// `"triple_gaussian"`) to a dict with `model_ev` and
    /// `normalized_residual` (`(observed - model) / std_err`, NaN in a bin
    /// left out of the fit for its zero error), `parameters`
    /// (`{name: (value, std_error)}`), `chi2`, `dof`, `reduced_chi2`,
    /// `converged` and `iterations`.
    #[getter]
    fn psf<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyDict>>> {
        let Some(p) = self.sim.psf.as_ref() else {
            return Ok(None);
        };
        let pr = &p.report.profile;
        let n = pr.len();
        let d = PyDict::new(py);
        d.set_item("r_edges_m", pr.edges_m.clone().into_pyarray(py))?;
        let centers: Vec<f64> = (0..n).map(|i| pr.center_m(i)).collect();
        d.set_item("r_center_m", centers.into_pyarray(py))?;
        let areas: Vec<f64> = (0..n).map(|i| pr.area_m2(i)).collect();
        d.set_item("area_m2", areas.into_pyarray(py))?;
        d.set_item("energy_ev", pr.energy_ev.clone().into_pyarray(py))?;
        d.set_item("std_err_ev", pr.std_err_ev.clone().into_pyarray(py))?;
        d.set_item("density_ev_per_m2", pr.density_ev_per_m2().into_pyarray(py))?;
        d.set_item(
            "density_std_err_ev_per_m2",
            pr.density_std_err_ev_per_m2().into_pyarray(py),
        )?;
        let fits = PyDict::new(py);
        for f in &p.report.fits {
            let e = PyDict::new(py);
            let model: Vec<f64> = f.residuals.iter().map(|x| x.model_ev).collect();
            e.set_item("model_ev", model.into_pyarray(py))?;
            let res: Vec<f64> = f
                .residuals
                .iter()
                .map(|x| x.normalized.unwrap_or(f64::NAN))
                .collect();
            e.set_item("normalized_residual", res.into_pyarray(py))?;
            let params = PyDict::new(py);
            for ((name, v), s) in f.parameter_names.iter().zip(&f.values).zip(&f.std_errors) {
                params.set_item(name, (v, s))?;
            }
            e.set_item("parameters", params)?;
            e.set_item("chi2", f.chi2)?;
            e.set_item("dof", f.dof)?;
            e.set_item("reduced_chi2", f.reduced_chi2)?;
            e.set_item("converged", f.converged)?;
            e.set_item("iterations", f.iterations)?;
            fits.set_item(f.model.tag(), e)?;
        }
        d.set_item("fits", fits)?;
        let errors = PyDict::new(py);
        for (m, e) in &p.errors {
            errors.set_item(m.tag(), e)?;
        }
        d.set_item("fit_errors", errors)?;
        Ok(Some(d))
    }

    /// The per-electron deposit histograms (`[electron.tally.exposure]`), as
    /// `electron_exposure_histogram.csv`, or `None`. A list with one dict per
    /// volume, in input order: `volume` (its name) and the arrays `lo_ev`,
    /// `hi_ev`, `count` and `fraction`, of length `bins + 1`. Entry 0 is the
    /// atom at exactly `X = 0` (`lo_ev = hi_ev = 0`); entry `j` counts
    /// `lo_ev < X <= hi_ev`, and the last also counts larger deposits.
    #[getter]
    fn exposure_histogram<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyList>>> {
        let Some(x) = report(&self.sim).deposition.exposure.as_ref() else {
            return Ok(None);
        };
        let out = PyList::empty(py);
        for v in &x.volumes {
            let h = &v.histogram;
            let n = h.histories.max(1) as f64;
            let w = h.bin_width_ev;
            let bins = 0..h.counts.len();
            let lo: Vec<f64> = std::iter::once(0.0)
                .chain(bins.clone().map(|i| i as f64 * w))
                .collect();
            let hi: Vec<f64> = std::iter::once(0.0)
                .chain(bins.map(|i| (i + 1) as f64 * w))
                .collect();
            let count: Vec<u64> = std::iter::once(h.zero_count)
                .chain(h.counts.iter().copied())
                .collect();
            let fraction: Vec<f64> = count.iter().map(|&c| c as f64 / n).collect();
            let e = PyDict::new(py);
            e.set_item("volume", v.volume.name.clone())?;
            e.set_item("lo_ev", lo.into_pyarray(py))?;
            e.set_item("hi_ev", hi.into_pyarray(py))?;
            e.set_item("count", count.into_pyarray(py))?;
            e.set_item("fraction", fraction.into_pyarray(py))?;
            out.append(e)?;
        }
        Ok(Some(out))
    }

    /// Write `electron_summary.json` and the CSV files into `dir` (created if
    /// missing), the same files and bytes the `lindhard run` command writes
    /// (apart from the summary's `run` block and each table's `source` and
    /// `cache`). Like the command, it removes the previous summary before
    /// replacing any CSV, removes the stale files of tallies this run does not
    /// have, and writes the new summary last. Raises `OSError` naming the path
    /// on failure.
    fn write(&self, py: Python<'_>, dir: PathBuf) -> PyResult<()> {
        std::fs::create_dir_all(&dir)
            .map_err(|e| PyOSError::new_err(format!("{}: {e}", dir.display())))?;
        let summary = self.summary_json()?;
        py.detach(|| publish_electron(&dir, summary, &self.resolved, &self.sim))
            .map_err(|e| PyOSError::new_err(format!("{e:#}")))
    }

    /// Per-layer energy and dose (`[electron.tally.dose]`) or `None` if not
    /// configured. A list with one dict per layer: `index`, `name`,
    /// `thickness_m`, `areal_mass_kg_m2` (`None` for a semi-infinite layer),
    /// `energy_ev` and `dose_gy_m2` (per unit incident fluence, `None` for a
    /// semi-infinite layer), each of the latter two a `(mean, std_err)` tuple
    /// per primary.
    #[getter]
    fn layer_dose<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyList>>> {
        let Some(d) = report(&self.sim).dose.as_ref() else {
            return Ok(None);
        };
        let out = PyList::empty(py);
        for l in &d.layers {
            let e = PyDict::new(py);
            e.set_item("index", l.index)?;
            e.set_item("name", l.name.clone())?;
            e.set_item("thickness_m", l.thickness_m)?;
            e.set_item("areal_mass_kg_m2", l.areal_mass_kg_m2)?;
            e.set_item("energy_ev", (l.energy_ev.mean, l.energy_ev.std_err))?;
            e.set_item("dose_gy_m2", l.dose_gy_m2.map(|x| (x.mean, x.std_err)))?;
            out.append(e)?;
        }
        Ok(Some(out))
    }

    /// The depth-dose profile (`depth_bins_per_layer`) or `None`. A dict of
    /// NumPy arrays: `x_edges_nm` (length `n + 1`), `layer` (the layer of each
    /// bin), `energy_ev` / `energy_ev_std_err`, `ev_per_nm` /
    /// `ev_per_nm_std_err`, `dose_gy_m2` / `dose_gy_m2_std_err` (NaN in a
    /// semi-infinite layer), all per primary, and `outside_ev`.
    #[getter]
    fn depth_dose<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyDict>>> {
        let Some(d) = report(&self.sim)
            .dose
            .as_ref()
            .and_then(|d| d.depth.as_ref())
        else {
            return Ok(None);
        };
        let out = PyDict::new(py);
        out.set_item(
            "x_edges_nm",
            d.edges_m
                .iter()
                .map(|x| x / NM)
                .collect::<Vec<_>>()
                .into_pyarray(py),
        )?;
        out.set_item("layer", d.layer_of_bin.clone().into_pyarray(py))?;
        let split = |v: &[lindhard::tally::Estimate]| -> (Vec<f64>, Vec<f64>) {
            (
                v.iter().map(|e| e.mean).collect(),
                v.iter().map(|e| e.std_err).collect(),
            )
        };
        for (key, v) in [("energy_ev", &d.energy_ev), ("ev_per_nm", &d.ev_per_nm)] {
            let (m, e) = split(v);
            out.set_item(key, m.into_pyarray(py))?;
            out.set_item(format!("{key}_std_err"), e.into_pyarray(py))?;
        }
        let nan = lindhard::tally::Estimate {
            mean: f64::NAN,
            std_err: f64::NAN,
        };
        let dose: Vec<_> = d.dose_gy_m2.iter().map(|x| x.unwrap_or(nan)).collect();
        let (m, e) = split(&dose);
        out.set_item("dose_gy_m2", m.into_pyarray(py))?;
        out.set_item("dose_gy_m2_std_err", e.into_pyarray(py))?;
        out.set_item("outside_ev", (d.outside_ev.mean, d.outside_ev.std_err))?;
        Ok(Some(out))
    }

    /// Interface crossings (`transmission = true`) or `None`. A list of dicts,
    /// four per interface: `interface`, `from_layer`, `to_layer`,
    /// `secondary`, `count` and `energy_ev` (`(mean, std_err)` per primary),
    /// `energy_fraction` and `spectrum` (a `Histogram` of the crossing
    /// energy, eV).
    #[getter]
    fn transmission<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyList>>> {
        let r = report(&self.sim);
        let Some(d) = r.dose.as_ref().filter(|d| !d.transmission.is_empty()) else {
            return Ok(None);
        };
        let out = PyList::empty(py);
        for t in &d.transmission {
            let e = PyDict::new(py);
            e.set_item("interface", t.interface)?;
            e.set_item("from_layer", t.from_layer)?;
            e.set_item("to_layer", t.to_layer)?;
            e.set_item("secondary", t.secondary)?;
            e.set_item("count", (t.count.mean, t.count.std_err))?;
            e.set_item("energy_ev", (t.energy_ev.mean, t.energy_ev.std_err))?;
            e.set_item("energy_fraction", t.energy_fraction)?;
            e.set_item(
                "spectrum",
                Histogram::from_lib(&t.spectrum, r.histories, 1.0, 1.0, "eV"),
            )?;
            out.append(e)?;
        }
        Ok(Some(out))
    }

    /// The voxel tally (`[electron.tally.voxel]`) in the damage-export layout
    /// as a dict of NumPy arrays, or `None` without the table. The arrays
    /// equal what `read_damage_export` returns for the written
    /// `damage_export.csv`. See "Damage export" in `docs/python.md`.
    fn damage_export<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyDict>>> {
        let Some((r, p)) = electron::damage_export_parts(&self.resolved, &self.sim) else {
            return Ok(None);
        };
        crate::damage::to_dict(py, &r, &p).map(Some)
    }

    /// The command's `electron_summary.json` as a dict. Everything except the
    /// `run` block (thread count and timings) and the `origin` of the tables
    /// is a pure function of the input and the seed.
    fn summary<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let text = self.summary_json()?;
        py.import("json")?.call_method1("loads", (text,))
    }

    /// The command's `electron_summary.json` text, exactly as it writes it.
    fn summary_json(&self) -> PyResult<String> {
        electron::summary_json(&self.resolved, &self.sim).map_err(|e| errors::run(&e))
    }

    fn __repr__(&self) -> String {
        let r = report(&self.sim);
        format!(
            "ElectronRunResult({} histories: eta {:.4}, delta {:.4})",
            r.histories, r.yields.backscatter_eta, r.yields.secondary_delta
        )
    }
}
