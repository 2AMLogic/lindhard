//! Input resolution shared by the Python bindings.

use std::ffi::CString;
use std::path::Path;

use pyo3::exceptions::PyUserWarning;
use pyo3::prelude::*;

/// Resolve relative data paths from the working directory when no base is set.
pub(crate) fn base_dir(base: Option<&Path>) -> &Path {
    base.unwrap_or(Path::new("."))
}

/// Emit resolver warnings in order, stopping if a Python filter raises one.
pub(crate) fn warn_all(py: Python<'_>, warnings: &[String]) -> PyResult<()> {
    for warning in warnings {
        let message = CString::new(warning.as_str()).unwrap_or_default();
        PyErr::warn(py, &py.get_type::<PyUserWarning>(), &message, 1)?;
    }
    Ok(())
}
