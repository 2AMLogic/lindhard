//! The table-cache build identity of the loaded extension module.
//!
//! [`BuildId::current`] hashes the running executable, which inside Python is
//! the interpreter and does not change when lindhard is rebuilt. The code that
//! builds the tables is linked into the extension module, so its bytes are
//! hashed instead.

use std::path::{Path, PathBuf};
use std::sync::OnceLock;
use std::time::SystemTime;

use lindhard_cli::table_cache::BuildId;
use pyo3::exceptions::PyOSError;
use pyo3::prelude::*;

/// The module file as it was when imported: path, length and modification
/// time.
static IMPORTED: OnceLock<(PathBuf, u64, SystemTime)> = OnceLock::new();
static BUILD: OnceLock<BuildId> = OnceLock::new();

fn stamp(path: &Path) -> std::io::Result<(u64, SystemTime)> {
    let m = std::fs::metadata(path)?;
    Ok((m.len(), m.modified()?))
}

/// Records the module's file at import. A failure is not an import error: it
/// surfaces when a table cache is asked for.
pub(crate) fn record(m: &Bound<'_, PyModule>) {
    let Ok(path) = m.filename().and_then(|f| f.extract::<PathBuf>()) else {
        return;
    };
    if let Ok((len, modified)) = stamp(&path) {
        let _ = IMPORTED.set((path, len, modified));
    }
}

/// The identity of the loaded extension, hashed once per process. Raises
/// `OSError` if its file cannot be read, or was replaced since the import (the
/// bytes on disk would then not be the running code).
pub(crate) fn extension() -> PyResult<BuildId> {
    if let Some(b) = BUILD.get() {
        return Ok(b.clone());
    }
    let (path, len, modified) = IMPORTED.get().ok_or_else(|| {
        PyOSError::new_err("table_cache: cannot locate the lindhard extension module file")
    })?;
    let build = BuildId::of_file(path).map_err(|e| PyOSError::new_err(format!("{e:#}")))?;
    // Checked after the read, so a replacement during it is seen too.
    if stamp(path).ok() != Some((*len, *modified)) {
        return Err(PyOSError::new_err(format!(
            "table_cache: {} changed since it was imported; restart Python",
            path.display()
        )));
    }
    Ok(BUILD.get_or_init(|| build).clone())
}
