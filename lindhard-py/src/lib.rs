//! Python bindings for `lindhard`.
//!
//! The classes here are thin value wrappers over the library's own input
//! schema ([`lindhard::input`]); a run is the CLI's run
//! ([`lindhard_cli::sim::simulate`]) and the summary and CSV text are the
//! CLI's ([`lindhard_cli::output`]). Nothing about the physics or the TOML
//! schema is duplicated here, so a configuration can go to the command line
//! and back, and a result matches the command's for the same input and seed.

mod build_id;
mod damage;
mod dynamic_result;
mod electron;
mod errors;
mod exposure;
mod resolve;
mod result;
mod run;
mod spec;
mod stopping_table;

use pyo3::prelude::*;

/// The compiled module `lindhard._lindhard`; the `lindhard` package
/// re-exports its contents.
#[pymodule]
fn _lindhard(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", lindhard::VERSION)?;

    build_id::record(m);
    errors::register(m)?;
    m.add_class::<spec::Element>()?;
    m.add_class::<spec::Material>()?;
    m.add_class::<spec::Layer>()?;
    m.add_class::<spec::Target>()?;
    m.add_class::<spec::Beam>()?;
    m.add_class::<spec::Physics>()?;
    m.add_class::<spec::Tally>()?;
    m.add_class::<spec::Crystal>()?;
    m.add_class::<run::Run>()?;
    m.add_class::<stopping_table::StoppingTable>()?;
    m.add_class::<stopping_table::StoppingTableResult>()?;
    m.add_class::<stopping_table::StoppingTableSeries>()?;
    m.add_class::<electron::ElectronRun>()?;
    m.add_class::<electron::ElectronRunResult>()?;
    m.add_function(wrap_pyfunction!(damage::read_damage_export, m)?)?;
    m.add_class::<result::Histogram>()?;
    m.add_class::<result::EnergyHistogram>()?;
    m.add_class::<result::RunResult>()?;
    m.add_class::<dynamic_result::DynamicRunResult>()?;
    m.add_function(wrap_pyfunction!(exposure::exposure_dose, m)?)?;
    m.add_function(wrap_pyfunction!(exposure::exposure_dose_grid, m)?)?;
    m.add_function(wrap_pyfunction!(exposure::exposure_direct, m)?)?;
    m.add_function(wrap_pyfunction!(exposure::area_dose, m)?)?;
    m.add_function(wrap_pyfunction!(exposure::iso_contours, m)?)?;
    m.add(
        "FATE_NAMES",
        lindhard_cli::tally::Fate::ALL.map(|f| f.as_str()),
    )?;
    Ok(())
}
