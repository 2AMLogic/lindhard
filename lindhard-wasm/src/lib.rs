//! WebAssembly front end for `lindhard`: the steppable [`Simulation`] session
//! behind the static simulator page in `web/`, the [`DynamicSimulation`]
//! session for fluence-dependent `[dynamic]` runs, [`ElectronSimulation`] for electron beams, plus the element table
//! ([`elements_json`]) and the library version.
//!
//! [`Simulation`] is plain Rust (it resolves an ordinary `lindhard` input and
//! drives the library's ion transport one engine chunk at a time), so the
//! native tests exercise exactly the code the browser runs. The
//! `#[wasm_bindgen]` items below only marshal arguments and results.
//!
//! The library itself stays front-end agnostic: this crate depends on
//! `lindhard` and `wasm-bindgen`, and nothing else gains a WASM dependency.
//! It does not use `lindhard-cli`, whose run driver times itself with
//! `std::time::Instant`, which is unavailable on `wasm32-unknown-unknown`.

mod electron;
mod session;

pub use electron::ElectronSimulation;

pub use session::{elements_json, DynamicSimulation, Simulation, MAX_IONS};

use wasm_bindgen::prelude::*;

/// The `lindhard` version this module was built from.
#[wasm_bindgen]
pub fn version() -> String {
    lindhard::VERSION.to_owned()
}

/// Whether a bound optical file contains the synthetic ELF shipped with the electron examples.
#[wasm_bindgen]
pub fn is_example_optical_elf(bytes: &[u8]) -> bool {
    bytes == include_bytes!("../../examples/electron/synthetic_plasmon_elf.toml")
}

/// Parse a run description for the page's engine selection and file pickers.
/// Only the original TOML is passed to the simulation constructor.
#[wasm_bindgen]
pub fn parse_input_json(text: &str) -> Result<String, JsError> {
    let input: serde_json::Value =
        toml::from_str(text).map_err(|e| JsError::new(&e.to_string()))?;
    serde_json::to_string(&input).map_err(|e| JsError::new(&e.to_string()))
}

/// A steppable simulation session for the in-browser simulator: the full
/// engine behind a handle that a Web Worker drives in small chunks. The
/// methods marshal to [`Simulation`], where the behaviour is documented.
#[wasm_bindgen(js_name = Simulation)]
#[derive(Debug)]
pub struct WasmSimulation(Simulation);

#[wasm_bindgen(js_class = Simulation)]
impl WasmSimulation {
    /// Resolve the TOML run description `input_toml` and prepare the run.
    /// Throws a JavaScript `Error` with the library's message on invalid
    /// input.
    #[wasm_bindgen(constructor)]
    pub fn new(
        input_toml: &str,
        record_histories: u32,
        max_points: u32,
    ) -> Result<WasmSimulation, JsError> {
        Simulation::new(input_toml, record_histories, max_points)
            .map(WasmSimulation)
            .map_err(|e| JsError::new(&e))
    }

    /// Resolve `input_toml` and start primaries at `(x_nm, y_nm, z_nm)` inside
    /// a target solid.
    #[wasm_bindgen(js_name = withEntryNm)]
    pub fn with_entry_nm(
        input_toml: &str,
        x_nm: f64,
        y_nm: f64,
        z_nm: f64,
        record_histories: u32,
        max_points: u32,
    ) -> Result<WasmSimulation, JsError> {
        Simulation::new_at_entry_nm(input_toml, [x_nm, y_nm, z_nm], record_histories, max_points)
            .map(WasmSimulation)
            .map_err(|e| JsError::new(&e))
    }

    /// Supply the bytes of a data file (a mesh, a stopping table) referenced
    /// by the TOML. The registry is the one `ElectronSimulation` uses.
    #[wasm_bindgen(js_name = setDataFile)]
    pub fn set_data_file(path: &str, bytes: &[u8]) {
        ElectronSimulation::set_data_file(path, bytes);
    }

    /// Release the registered file bytes after constructing sessions.
    #[wasm_bindgen(js_name = clearDataFiles)]
    pub fn clear_data_files() {
        ElectronSimulation::clear_data_files();
    }

    /// Run the next `count` histories; returns the histories done so far.
    pub fn step(&mut self, count: u32) -> Result<u32, JsError> {
        self.0.step(count).map_err(|e| JsError::new(&e))
    }

    /// True once all `run.ions` histories have run.
    pub fn done(&self) -> bool {
        self.0.done()
    }

    /// The ion tally's report of everything run so far, as JSON.
    pub fn report_json(&self) -> Result<String, JsError> {
        self.0.report_json().map_err(|e| JsError::new(&e))
    }

    /// The trajectories recorded since the last call, as JSON; forgets them.
    pub fn take_trajectories_json(&mut self) -> String {
        self.0.take_trajectories_json()
    }

    /// The resolver's warnings.
    pub fn warnings(&self) -> Vec<String> {
        self.0.warnings()
    }
}

/// A steppable simulation session for the in-browser simulator: the full
/// engine behind a handle that a Web Worker drives in small chunks. The
/// methods marshal to [`ElectronSimulation`], where the behaviour is documented.
#[wasm_bindgen(js_name = ElectronSimulation)]
#[derive(Debug)]
pub struct WasmElectronSimulation(ElectronSimulation);

#[wasm_bindgen(js_class = ElectronSimulation)]
impl WasmElectronSimulation {
    /// Resolve the TOML run description `input_toml` and prepare the run.
    /// Throws a JavaScript `Error` with the library's message on invalid
    /// input.
    #[wasm_bindgen(constructor)]
    pub fn new(
        input_toml: &str,
        record_histories: u32,
        max_points: u32,
    ) -> Result<WasmElectronSimulation, JsError> {
        ElectronSimulation::new(input_toml, record_histories, max_points)
            .map(WasmElectronSimulation)
            .map_err(|e| JsError::new(&e))
    }

    /// Supply the bytes of a data file referenced by electron TOML.
    #[wasm_bindgen(js_name = setDataFile)]
    pub fn set_data_file(path: &str, bytes: &[u8]) {
        ElectronSimulation::set_data_file(path, bytes);
    }

    /// Release the registered file bytes after constructing sessions.
    #[wasm_bindgen(js_name = clearDataFiles)]
    pub fn clear_data_files() {
        ElectronSimulation::clear_data_files();
    }

    /// Run the next `count` histories; returns the histories done so far.
    pub fn step(&mut self, count: u32) -> Result<u32, JsError> {
        self.0.step(count).map_err(|e| JsError::new(&e))
    }

    /// Primary histories the run asks for (`run.histories`).
    pub fn total(&self) -> u32 {
        self.0.total()
    }

    /// True once all `run.histories` histories have run.
    pub fn done(&self) -> bool {
        self.0.done()
    }

    /// The electron tally's report of everything run so far, as JSON.
    pub fn report_json(&self) -> Result<String, JsError> {
        self.0.report_json().map_err(|e| JsError::new(&e))
    }

    /// The trajectories recorded since the last call, as JSON; forgets them.
    pub fn take_trajectories_json(&mut self) -> String {
        self.0.take_trajectories_json()
    }

    /// The resolver's warnings.
    pub fn warnings(&self) -> Vec<String> {
        self.0.warnings()
    }
}

/// A steppable fluence-dependent (`[dynamic]`) run for a Web Worker. The
/// methods marshal to [`DynamicSimulation`], where the behaviour is
/// documented.
#[wasm_bindgen(js_name = DynamicSimulation)]
#[derive(Debug)]
pub struct WasmDynamicSimulation(DynamicSimulation);

#[wasm_bindgen(js_class = DynamicSimulation)]
impl WasmDynamicSimulation {
    /// Resolve the TOML run description `input_toml`, which must have a
    /// `[dynamic]` section. Throws a JavaScript `Error` on invalid input.
    #[wasm_bindgen(constructor)]
    pub fn new(input_toml: &str) -> Result<WasmDynamicSimulation, JsError> {
        DynamicSimulation::new(input_toml)
            .map(WasmDynamicSimulation)
            .map_err(|e| JsError::new(&e))
    }

    /// Run one accepted fluence step; returns the steps accepted so far.
    pub fn step(&mut self) -> Result<u32, JsError> {
        self.0.step().map_err(|e| JsError::new(&e))
    }

    /// Primaries used by the accepted steps so far.
    pub fn ions_done(&self) -> u32 {
        self.0.ions_done()
    }

    /// Primaries the run asks for (`run.ions`).
    pub fn total(&self) -> u32 {
        self.0.total()
    }

    /// True once all `run.ions` primaries have been used.
    pub fn done(&self) -> bool {
        self.0.done()
    }

    /// The resolver's warnings.
    pub fn warnings(&self) -> Vec<String> {
        self.0.warnings()
    }

    /// The per-step and per-slab tables of everything run so far, as JSON.
    pub fn snapshot_json(&self) -> Result<String, JsError> {
        self.0.snapshot_json().map_err(|e| JsError::new(&e))
    }

    /// The current fluence step and its slab profile, in snapshot format.
    pub fn latest_step_json(&self) -> Result<String, JsError> {
        self.0.latest_step_json().map_err(|e| JsError::new(&e))
    }
}

/// The element table of the library as JSON (see [`elements_json`]).
#[wasm_bindgen(js_name = elements_json)]
pub fn elements_json_js() -> String {
    session::elements_json()
}
