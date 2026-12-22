//! [`RunResult`] and [`Histogram`]: the tallies of a finished run as NumPy
//! arrays, and the summary as a dict.
//!
//! Every number here is computed with the same expressions as the CLI's CSV
//! writers ([`lindhard_cli::output`]), so the arrays equal what the command
//! writes for the same input and seed, bit for bit.

use std::path::PathBuf;

use lindhard::elements::symbol;
use lindhard::input::Resolved;
use lindhard::tally::{Histogram as LibHistogram, WeightedHistogram};
use lindhard_cli::output::{self, density, energy_density, NM};
use lindhard_cli::sim::Simulation;
use numpy::{IntoPyArray, PyArray1, PyArray2, PyArrayMethods};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

use crate::errors;

/// Counts over uniform bins, with the bin edges and per-ion densities.
///
/// `edges` has one more entry than `counts`. `underflow` and `overflow` count
/// samples outside the binned range (the stopped-primary `depth` histogram
/// has none: its last bin collects everything deeper and its upper edge is
/// `inf`). `density` is `counts / (histories * bin width)`: per incident ion
/// per unit of `unit` (`NaN` where the CSV leaves it empty). Lengths are in
/// nm, energies in eV and polar angles in degrees.
#[pyclass(module = "lindhard", frozen)]
#[derive(Debug)]
pub struct Histogram {
    edges: Vec<f64>,
    counts: Vec<u64>,
    density: Vec<f64>,
    underflow: u64,
    overflow: u64,
    unit: &'static str,
}

#[pymethods]
impl Histogram {
    /// Bin edges (length `len(counts) + 1`).
    #[getter]
    fn edges<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        self.edges.clone().into_pyarray(py)
    }

    /// Bin centres (the last bin of an open-ended histogram uses its lower
    /// edge plus half the previous width).
    #[getter]
    fn centers<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        let n = self.counts.len();
        let w = if n >= 2 {
            self.edges[1] - self.edges[0]
        } else {
            0.0
        };
        let c: Vec<f64> = (0..n)
            .map(|i| {
                let hi = self.edges[i + 1];
                if hi.is_finite() {
                    0.5 * (self.edges[i] + hi)
                } else {
                    self.edges[i] + 0.5 * w
                }
            })
            .collect();
        c.into_pyarray(py)
    }

    /// Count per bin (`uint64`).
    #[getter]
    fn counts<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<u64>> {
        self.counts.clone().into_pyarray(py)
    }

    /// Count per incident ion per `unit`.
    #[getter]
    fn density<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        self.density.clone().into_pyarray(py)
    }

    #[getter]
    fn underflow(&self) -> u64 {
        self.underflow
    }

    #[getter]
    fn overflow(&self) -> u64 {
        self.overflow
    }

    /// Unit of the edges: `"nm"`, `"eV"` or `"deg"`.
    #[getter]
    fn unit(&self) -> &'static str {
        self.unit
    }

    fn __len__(&self) -> usize {
        self.counts.len()
    }

    fn __repr__(&self) -> String {
        format!(
            "Histogram({} bins in {}, underflow={}, overflow={})",
            self.counts.len(),
            self.unit,
            self.underflow,
            self.overflow
        )
    }
}

impl Histogram {
    /// A library histogram, edges and densities as the CSV writers do:
    /// edges `edge(i) / unit * scale`, widths `width / unit * scale`.
    pub(crate) fn from_lib(
        h: &LibHistogram,
        histories: u64,
        unit: f64,
        scale: f64,
        label: &'static str,
    ) -> Self {
        let b = &h.binning;
        let w = b.width() / unit * scale;
        Self {
            edges: (0..=b.bins).map(|i| b.edge(i) / unit * scale).collect(),
            counts: h.counts.clone(),
            density: h.counts.iter().map(|&c| density(c, histories, w)).collect(),
            underflow: h.underflow,
            overflow: h.overflow,
            unit: label,
        }
    }
}

/// Energy by depth: sums over uniform depth bins, with the bin edges and the
/// per-ion densities (the CLI's `energy_profile.csv`).
///
/// `edges` is in nm. `energy` is the energy in each bin summed over all
/// histories, eV; `density` is eV per incident ion per nm (`energy` divided
/// by the histories and the bin width). `underflow` and `overflow` are the
/// energy above the surface and deeper than the grid, eV summed over all
/// histories: `energy.sum() + underflow + overflow` equals the matching
/// energy-budget total.
#[pyclass(module = "lindhard", frozen)]
#[derive(Debug)]
pub struct EnergyHistogram {
    edges: Vec<f64>,
    energy: Vec<f64>,
    density: Vec<f64>,
    underflow: f64,
    overflow: f64,
}

#[pymethods]
impl EnergyHistogram {
    /// Bin edges, nm (length `len(energy) + 1`).
    #[getter]
    fn edges<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        self.edges.clone().into_pyarray(py)
    }

    /// Bin centres, nm.
    #[getter]
    fn centers<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        let c: Vec<f64> = self.edges.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
        c.into_pyarray(py)
    }

    /// Energy per bin summed over all histories, eV.
    #[getter]
    fn energy<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        self.energy.clone().into_pyarray(py)
    }

    /// Energy per incident ion per nm, eV.
    #[getter]
    fn density<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        self.density.clone().into_pyarray(py)
    }

    #[getter]
    fn underflow(&self) -> f64 {
        self.underflow
    }

    #[getter]
    fn overflow(&self) -> f64 {
        self.overflow
    }

    fn __len__(&self) -> usize {
        self.energy.len()
    }

    fn __repr__(&self) -> String {
        format!(
            "EnergyHistogram({} bins in nm, underflow={}, overflow={})",
            self.energy.len(),
            self.underflow,
            self.overflow
        )
    }
}

impl EnergyHistogram {
    /// Edges and densities as `output::energy_csv` computes them.
    fn from_lib(h: &WeightedHistogram, histories: u64) -> Self {
        let b = &h.binning;
        let w = b.width() / NM;
        Self {
            edges: (0..=b.bins).map(|i| b.edge(i) / NM).collect(),
            energy: h.sums.clone(),
            density: h
                .sums
                .iter()
                .map(|&e| energy_density(e, histories, w))
                .collect(),
            underflow: h.underflow,
            overflow: h.overflow,
        }
    }
}

/// The result of `Run.run()`.
///
/// Histograms are `Histogram` objects: `depth` (stopped primaries by depth),
/// `lateral_y`, `lateral_z` and `radial` (stopped primaries by lateral
/// position and radial distance), `vacancies`, `interstitials` and
/// `replacements` (cascade defects by depth), `damage_by_element` (the same
/// defects per species, keyed by species index) and `primary_knock_ons`
/// (target atoms displaced by a beam particle, by depth), `energy_profile`
/// (energy by depth), `energy_split` (the same, split into the energy lost
/// by the beam particles and by the recoils) and `escapes` (energy and
/// polar-angle spectra of every escaping species). `summary()` is the
/// command's `summary.json` as a dict; `ions` holds the final state of every
/// primary as arrays (or `None` if `Tally.per_ion` is false).
///
/// The arrays are copies; the result is read-only.
#[pyclass(module = "lindhard", frozen)]
#[derive(Debug)]
pub struct RunResult {
    resolved: Resolved,
    sim: Simulation,
}

impl RunResult {
    pub fn new(resolved: Resolved, sim: Simulation) -> Self {
        Self { resolved, sim }
    }

    fn lib_hist(&self, h: &LibHistogram, py: Python<'_>) -> PyResult<Py<Histogram>> {
        Py::new(
            py,
            Histogram::from_lib(h, self.sim.report.histories, NM, 1.0, "nm"),
        )
    }
}

#[pymethods]
impl RunResult {
    /// Primary histories run.
    #[getter]
    fn histories(&self) -> u64 {
        self.sim.tally.summary.histories
    }

    /// Stopped-primary depth histogram, nm (the CLI's `depth_profile.csv`).
    #[getter]
    fn depth(&self) -> Histogram {
        let s = &self.sim.tally.summary;
        let w = s.bin_width_m / NM;
        let n = s.histories as f64;
        let last = s.depth_hist.len() - 1;
        let edges = (0..=s.depth_hist.len())
            .map(|i| {
                if i > last {
                    f64::INFINITY
                } else {
                    i as f64 * w
                }
            })
            .collect();
        let density = s
            .depth_hist
            .iter()
            .enumerate()
            .map(|(i, &c)| {
                if i == last {
                    f64::NAN
                } else {
                    c as f64 / (n * w)
                }
            })
            .collect();
        Histogram {
            edges,
            counts: s.depth_hist.clone(),
            density,
            underflow: 0,
            overflow: 0,
            unit: "nm",
        }
    }

    /// Stopped primaries by lateral position `y`, nm.
    #[getter]
    fn lateral_y(&self, py: Python<'_>) -> PyResult<Py<Histogram>> {
        self.lib_hist(&self.sim.report.range.lateral_y_histogram, py)
    }

    /// Stopped primaries by lateral position `z`, nm.
    #[getter]
    fn lateral_z(&self, py: Python<'_>) -> PyResult<Py<Histogram>> {
        self.lib_hist(&self.sim.report.range.lateral_z_histogram, py)
    }

    /// Stopped primaries by radial distance from the beam axis, nm.
    #[getter]
    fn radial(&self, py: Python<'_>) -> PyResult<Py<Histogram>> {
        self.lib_hist(&self.sim.report.range.radial_histogram, py)
    }

    /// Vacancies (displacements minus replacements) by depth, nm.
    #[getter]
    fn vacancies(&self, py: Python<'_>) -> PyResult<Py<Histogram>> {
        self.lib_hist(&self.sim.report.damage.vacancy_histogram, py)
    }

    /// Interstitials by depth, nm.
    #[getter]
    fn interstitials(&self, py: Python<'_>) -> PyResult<Py<Histogram>> {
        self.lib_hist(&self.sim.report.damage.interstitial_histogram, py)
    }

    /// Replacements by depth, nm.
    #[getter]
    fn replacements(&self, py: Python<'_>) -> PyResult<Py<Histogram>> {
        self.lib_hist(&self.sim.report.damage.replacement_histogram, py)
    }

    /// Where the beam's energy went, by depth: a dict of `EnergyHistogram`s
    /// with keys `electronic` (electronic loss of all particles), `lattice`
    /// (energy left in the lattice, including the energy of every particle
    /// where it stopped) and `recoil` (transfer to primary knock-on atoms,
    /// already inside the other two). Sums equal the energy budget, as in
    /// `energy_profile.csv`.
    #[getter]
    fn energy_profile<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let e = &self.sim.report.energy;
        let n = self.sim.report.histories;
        let d = PyDict::new(py);
        for (k, h) in [
            ("electronic", &e.electronic),
            ("lattice", &e.lattice),
            ("recoil", &e.recoil),
        ] {
            d.set_item(k, Py::new(py, EnergyHistogram::from_lib(h, n))?)?;
        }
        Ok(d)
    }

    /// Where the beam's energy went, by depth and by who lost it: a dict
    /// of `EnergyHistogram`s with keys `electronic_by_ions`,
    /// `electronic_by_recoils`, `lattice_by_ions` and `lattice_by_recoils`
    /// (electronic loss and lattice energy of the beam particles, and of
    /// the recoils), as in `energy_split_profile.csv`. Each pair sums to
    /// the all-particle profile of `energy_profile` up to rounding.
    #[getter]
    fn energy_split<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let s = self
            .sim
            .report
            .energy
            .split
            .as_ref()
            .ok_or_else(|| errors::run(&"the report has no ion/recoil energy split"))?;
        let n = self.sim.report.histories;
        let d = PyDict::new(py);
        for (k, h) in [
            ("electronic_by_ions", &s.electronic_by_ions),
            ("electronic_by_recoils", &s.electronic_by_recoils),
            ("lattice_by_ions", &s.lattice_by_ions),
            ("lattice_by_recoils", &s.lattice_by_recoils),
        ] {
            d.set_item(k, Py::new(py, EnergyHistogram::from_lib(h, n))?)?;
        }
        Ok(d)
    }

    /// The cascade defects of each species by depth, as in
    /// `damage_by_element_profile.csv`. The dict is keyed by the integer
    /// species index from `summary()["results"]["escapes"]["species"]`.
    /// Each entry has `species`, `symbol`, `z`, `beam` and the `Histogram`s
    /// `displacements`, `vacancies` (displacements minus replacements),
    /// `interstitials` and `replacements`. The beam has index 0 and empty
    /// histograms, even when it shares a symbol with a target species.
    /// `None` for a report saved before the defects were tallied per element.
    #[getter]
    fn damage_by_element<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyDict>>> {
        let Some(e) = self.sim.report.damage.by_element.as_ref() else {
            return Ok(None);
        };
        let d = PyDict::new(py);
        for s in &e.species {
            let entry = PyDict::new(py);
            entry.set_item("species", s.species)?;
            entry.set_item("symbol", symbol(s.z))?;
            entry.set_item("z", s.z)?;
            entry.set_item("beam", s.beam)?;
            for (k, h) in [
                ("displacements", &s.displacements),
                ("vacancies", &s.vacancies),
                ("interstitials", &s.interstitials),
                ("replacements", &s.replacements),
            ] {
                entry.set_item(k, self.lib_hist(h, py)?)?;
            }
            d.set_item(s.species, entry)?;
        }
        Ok(Some(d))
    }

    /// Primary knock-on atoms (target atoms displaced by a beam particle) by
    /// depth in nm, of every element together: the `primary_knock_ons`
    /// column of `damage_by_element_profile.csv`. `None` for a report saved
    /// before they were counted by depth.
    #[getter]
    fn primary_knock_ons(&self, py: Python<'_>) -> PyResult<Option<Py<Histogram>>> {
        let Some(e) = self.sim.report.damage.by_element.as_ref() else {
            return Ok(None);
        };
        self.lib_hist(&e.knock_on_histogram, py).map(Some)
    }

    /// Escape spectra: a list of dicts with keys `z`, `symbol`, `beam`
    /// (whether the species is the beam species), `face` (`"front"` or
    /// `"back"`), `energy` (eV) and `polar` (degrees from the outward
    /// normal), the last two `Histogram`s.
    #[getter]
    fn escapes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        let out = PyList::empty(py);
        let n = self.sim.report.histories;
        for s in &self.sim.report.escapes.species {
            for (face, f) in [("front", &s.front), ("back", &s.back)] {
                let d = PyDict::new(py);
                d.set_item("z", s.z)?;
                d.set_item("symbol", symbol(s.z))?;
                d.set_item("beam", s.beam)?;
                d.set_item("face", face)?;
                d.set_item(
                    "energy",
                    Histogram::from_lib(&f.energy_histogram, n, 1.0, 1.0, "eV"),
                )?;
                d.set_item(
                    "polar",
                    Histogram::from_lib(
                        &f.polar_histogram,
                        n,
                        1.0,
                        180.0 / std::f64::consts::PI,
                        "deg",
                    ),
                )?;
                out.append(d)?;
            }
        }
        Ok(out)
    }

    /// Final state of every primary, by history index, as a dict of arrays:
    /// `index` (`uint64`), `fate` (`uint8` codes into `lindhard.FATE_NAMES`),
    /// `position_nm` and `direction` (`(n, 3)`), `energy_ev` and `layer`
    /// (`uint64`). `None` if the tally was configured with `per_ion=False`.
    #[getter]
    fn ions<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyDict>>> {
        let t = &self.sim.tally;
        if !t.per_ion {
            return Ok(None);
        }
        let n = t.finals.len();
        let flat = |f: &dyn Fn(&lindhard_cli::tally::FinalState) -> [f64; 3]| {
            let v: Vec<f64> = t.finals.iter().flat_map(f).collect();
            v.into_pyarray(py).reshape([n, 3])
        };
        let d = PyDict::new(py);
        d.set_item(
            "index",
            t.finals
                .iter()
                .map(|f| f.index)
                .collect::<Vec<_>>()
                .into_pyarray(py),
        )?;
        d.set_item(
            "fate",
            t.finals
                .iter()
                .map(|f| f.fate.code())
                .collect::<Vec<_>>()
                .into_pyarray(py),
        )?;
        d.set_item("position_nm", flat(&|f| f.pos.map(|x| x / NM))?)?;
        d.set_item(
            "energy_ev",
            t.finals
                .iter()
                .map(|f| f.energy_ev)
                .collect::<Vec<_>>()
                .into_pyarray(py),
        )?;
        d.set_item("direction", flat(&|f| f.dir)?)?;
        d.set_item(
            "layer",
            t.finals
                .iter()
                .map(|f| f.layer as u64)
                .collect::<Vec<_>>()
                .into_pyarray(py),
        )?;
        Ok(Some(d))
    }

    /// The per-element voxel tally (`Tally.voxel`) in the damage-export
    /// layout as a dict of NumPy arrays, or `None` without a voxel tally.
    /// See "Damage export" in `docs/python.md`. The arrays equal what
    /// `read_damage_export` returns for the written `damage_export.csv`.
    fn damage_export<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyDict>>> {
        let Some((r, p)) = output::damage_export_parts(&self.resolved, &self.sim.tally) else {
            return Ok(None);
        };
        crate::damage::to_dict(py, &r, &p).map(Some)
    }

    /// The command's `summary.json` as a dict: counts, yields, energy budget,
    /// range moments and Pearson fits, damage, sputtering, escapes and the
    /// models in use. Everything except the `run` block (thread count and
    /// timings) is a pure function of the input.
    fn summary<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let text = self.summary_json()?;
        py.import("json")?.call_method1("loads", (text,))
    }

    /// The command's `summary.json` text, exactly as it writes it.
    fn summary_json(&self) -> PyResult<String> {
        let s = &self.sim;
        output::summary_json(
            &self.resolved,
            &s.table,
            &s.tally,
            &s.report,
            &s.crystals,
            s.info,
        )
        .map_err(|e| errors::run(&e))
    }

    /// Write `summary.json` and the CSV profiles into `out_dir` (created if
    /// missing), the same files and bytes the `lindhard run` command writes
    /// (apart from the timing block of `summary.json`). Like the command, it
    /// removes the previous `summary.json` before replacing any CSV, removes a
    /// stale `ions.csv` when per-ion output is off, and writes the new
    /// `summary.json` last. Raises `OSError` naming the path on failure.
    fn write(&self, out_dir: PathBuf) -> PyResult<()> {
        let s = &self.sim;
        std::fs::create_dir_all(&out_dir).map_err(|e| {
            pyo3::exceptions::PyOSError::new_err(format!("{}: {e}", out_dir.display()))
        })?;
        // Serialize first, then follow the CLI's lifecycle: the previous
        // summary is removed before any CSV changes, `ions.csv` is reconciled
        // with `per_ion`, and the new summary is published last.
        let summary = self.summary_json()?;
        let export = output::damage_export_csv(&self.resolved, &s.tally);
        lindhard_cli::publish::publish_static_ion(&out_dir, summary, &s.tally, &s.report, export)
            .map_err(|e| pyo3::exceptions::PyOSError::new_err(format!("{e:#}")))?;
        Ok(())
    }

    fn __repr__(&self) -> String {
        let s = &self.sim.tally.summary;
        format!(
            "RunResult({} ions: {} stopped, {} backscattered, {} transmitted, {} sputtered)",
            s.histories, s.primaries_stopped, s.backscattered, s.transmitted, s.sputtered
        )
    }
}

// The 2-D reshape above needs this trait in scope on some numpy versions.
#[allow(unused_imports)]
use PyArray2 as _;
