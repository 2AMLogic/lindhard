# lindhard-wasm

WebAssembly front end for [lindhard](../README.md): the steppable `Simulation`
session behind the static simulator page in [`web/`](web/simulator.html) — the
page's Web Worker drives the session in small steps, and the range calculator
is the same page in its Quick range state. The library crate stays
front-end agnostic; this crate is a thin layer over it (using `wasm-bindgen` and
Serde) and is never published to
crates.io. The page ships with the book (see
[the user-guide chapter](../book/src/guide/range-calculator.md)).

## Simulation session

`Simulation` is the full engine behind a handle that a Web Worker drives in
small steps (the in-browser simulator). It is plain Rust in
[`src/session.rs`](src/session.rs) with a thin `#[wasm_bindgen]` wrapper in
`src/lib.rs`:

```js
const sim = new Simulation(inputToml, recordHistories, maxPoints); // throws Error on bad input
while (!sim.done()) {
  sim.step(200);                       // returns the histories done so far
  const report = sim.report_json();    // IonReport of everything run so far
  const tracks = sim.take_trajectories_json(); // recorded histories since the last call
}
sim.warnings();                        // the resolver's warnings (string array)
elements_json();                       // the element table, from lindhard::elements
```

- `inputToml` is a run description as in [`docs/cli.md`](../docs/cli.md):
  compound and multi-layer targets, `tilt_deg`/`azimuth_deg`, beam divergence,
  a `[beam] spectrum` of primary energies, `physics.follow_recoils`,
  per-element energy overrides, the `[tally]` bins.
  `run.ions` is the target count, at most 1,000,000 per session.
- Targets may be amorphous or crystalline: `[[crystal]]` is accepted and
  applied, so a session transports the lattice (channeling under the beam's
  tilt and twist) exactly as the CLI does for the same input.
- `[dynamic]` composition is rejected with an error: `Simulation` transports a
  static target. Use [`DynamicSimulation`](#dynamic-session).
- `step(count)` runs at least `count` more histories, **rounded up to a whole
  engine chunk** (`chunk_size`, 64 by default; the last chunk may be shorter)
  and returns the total done. This is what makes the result independent of the
  step sizes: the tally's floating-point moments are merged chunk by chunk in
  index order, so `report_json()` and the trajectories are byte-identical for
  any sequence of step sizes (tested natively and under Node).
- Trajectories are recorded for history indices below `recordHistories`, at
  most `maxPoints` points per history. `take_trajectories_json()` returns
  `{"histories": [{"index", "truncated", "tracks": [{"species", "generation",
  "parent", "end", "points": [[x, y, z, energy_ev], ...]}]}]}` (positions in
  m) and forgets what it returned.
- `report_json()` is `IonTally::report` serialized with serde; the dual
  Pearson fit is made only if the input sets `tally.dual_pearson = true`.
- `elements_json()` lists `symbol`, `z`, `atomic_weight`,
  `weight_is_mass_number`, `density_g_cm3`, `default_displacement_ev` and
  `default_surface_binding_ev` (`null` where the table records none). The
  table has no element names, isotope masses or default binding energies.

## Dynamic session

`DynamicSimulation` runs a fluence-dependent `[dynamic]` input (sputter
erosion, retention, composition against depth) with the same setup and fluence
loop as `lindhard run`:

```js
const sim = new DynamicSimulation(inputToml); // throws Error on bad input
while (!sim.done()) {
  sim.step();                                 // one accepted fluence step; returns the steps so far
  const snapshot = JSON.parse(sim.snapshot_json());
}
sim.warnings();                               // the resolver's warnings
```

- The input must have a `[dynamic]` table (`docs/cli.md`); `run.ions` is at
  most 1,000,000.
- One `step()` runs a whole fluence step (`dynamic.ions_per_step` primaries, or
  fewer with adaptive steps, plus any rejected attempts), so choose
  `ions_per_step` for the responsiveness the worker needs. After `done()` it
  runs nothing.
- A failed step throws with the library's message and changes nothing: the
  earlier steps are still in `snapshot_json()`.
- `snapshot_json()` returns everything so far as
  `{"rejected_attempts", "steps": T, "composition": T}`, with
  `T = {"columns": [...], "rows": [[...], ...]}`. The columns and values are
  those of `dynamic_steps.csv` and `dynamic_composition.csv`; an empty CSV
  field is `null`. Natively they equal the command line's bit for bit
  (`tests/dynamic.rs`).
- `latest_step_json()` has the same columns and cumulative rejection count.
  It returns the fluence row and slab profile for the latest accepted step,
  or the initial target before the first step. The worker sends this update
  for every step so the page can combine updates between animation frames.

`ions_done()` and `total()` give the primaries used and asked for. Use them for
progress: under adaptive stepping (`dynamic.max_change`) the number of fluence
steps is not known in advance.

The simulator page runs this session for a `[dynamic]` input file.

## Electron session

Both `Simulation` and `ElectronSimulation` accept `[[target.meshes]]`: there is
no file system, so register each mesh file's bytes with `setDataFile` under the
exact name the TOML uses, before constructing the session. `[target.voxels]`
needs no files.

`ElectronSimulation` runs electron TOML on a layer stack, a
`[[target.solids]]` scene, a voxel grid or meshes. It accepts the electron models, beam profiles,
landing offsets, divergence and tallies described in [the CLI guide](../docs/cli.md#electron-runs).
Use it directly in a Web Worker. For example, with the two gallery files
served from the same directory as the worker:

```js
const path = "synthetic_plasmon_elf.toml";
const toml = await (await fetch("e_10keV_resist_on_si.toml")).text();
const bytes = new Uint8Array(await (await fetch(path)).arrayBuffer());
ElectronSimulation.setDataFile(path, bytes);
const sim = new ElectronSimulation(toml, 10, 200);
try {
  ElectronSimulation.clearDataFiles();
  const warnings = sim.warnings();
  while (!sim.done()) {
    const completed = sim.step(17);
    const report = JSON.parse(sim.report_json());
    const { histories } = JSON.parse(sim.take_trajectories_json());
    postMessage({ completed, report, histories, warnings });
  }
} finally {
  sim.free();
}
```

Register each optical ELF and each external inner-shell binding table under
the exact path string used in the TOML. The constructor reads the registered
bytes synchronously, checks UTF-8 and provenance with the CLI loaders, and
throws an `Error` naming the field for missing or invalid data. The registry
belongs to the module in that worker. Replacing a name affects subsequent
constructors. A live session owns its resolved data. Elastic and inelastic
tables are cached separately for the module lifetime using the CLI's resolved
table inputs, including the optical-file digest for inelastic tables.

- `total()` returns `run.histories`.
- `run.histories` must be 1 through 1,000,000. `step(count)` takes a
  nonnegative 32-bit integer and returns cumulative completed histories.
  Positive counts round up to whole 16-history chunks, with a shorter last
  chunk. For a fresh 257-history run, `step(17)` returns 32 and `step(250)`
  returns 256. A zero count or a call after completion returns current progress.
  On a transport error, the step throws and the previous results remain available.
- `report_json()` returns the cumulative library `ElectronReport`, including
  primary fates, energy budget (eV), deposition, charge, escape spectra and
  configured layer and depth dose. The additional `psf` field contains
  `{report: {profile, fits}, errors: [[model, message], ...]}` when a PSF is
  requested. `voxel` contains the configured voxel tally. Both fields default
  to `null`. Undefined statistics (for example a standard error with one
  history) serialize as `null`.
- `take_trajectories_json()` drains completed histories in index order as
  `{"histories":[{"index":0,"truncated":false,"tracks":[…]}]}`. It records
  indices below `recordHistories`. Zero disables recording. Each track has
  `generation` (0 for the primary), `points` and `end`. Points are the start
  and successive flight endpoints as `[x, y, z, energy_ev]`, in metres and
  eV, with x along depth. Secondaries appear in transport order. The total
  point budget per history is `maxPoints`, shared across all tracks. Dropping
  any point or track sets `truncated`. With `maxPoints = 0`, each recorded
  history has an empty track list. Each retained track reports its actual
  fate as `stopped`, `front`, `back`, `side`, `absorbed`, `trapped`,
  `polaron_trapped` or `event_cap`. A second drain before stepping returns
  `{"histories":[]}`.
- `warnings()` returns the resolver's warnings as an array of strings.

## The page's worker

`web/worker.js` drives all three sessions. Its header comment is the protocol:
`init` takes `engine` (`"ion"`, `"electron"` or `"dynamic"`) and, for an
electron run, `files` (`{path: Uint8Array}`), which it registers before the
constructor and clears afterwards whether or not the constructor throws. Pause
and Stop take effect within one `step()`: a history chunk, or one fluence step
of a dynamic run. Building an electron run's cross-section tables blocks the
worker (tens of seconds for the 10 keV presets), so the page terminates the
worker if Stop is pressed then.

The page's static ion runs come from its form (`web/toml_model.js`). Electron
and dynamic runs take an input file as text (`web/file_run.js` draws them,
`web/file_view.js` shapes the data), with presets copied from `examples/` by
`scripts/deploy-site.sh`. A new file the page fetches must be added to the
`web_files` or `presets` list in that script, which also generates the offline
cache's file list in `sw.js` from them (`web/sw.js` is a template).

The page uses `parse_input_json()` to read the engine and the decoded paths
of electron data files. It sends the original TOML to the worker so integer
seeds retain their full precision.

## Build

Needs the `wasm32-unknown-unknown` target and the `wasm-bindgen` command-line
tool at the exact version pinned in `Cargo.toml` (release `0.2.130`;
CI downloads it with a checksum, see
`.github/actions/install-wasm-bindgen/action.yml`).

```sh
rustup target add wasm32-unknown-unknown
lindhard-wasm/build.sh web    out/pkg    # ES module for the page
lindhard-wasm/build.sh nodejs out/node   # CommonJS for the Node tests
```

## Test

```sh
cargo test -p lindhard-wasm                                    # native build vs recorded result
LINDHARD_WASM_PKG=out/node node --test lindhard-wasm/tests/node/   # WASM build vs the same records
```

Both native-versus-WASM parity pairs run a fixture through `Simulation` and
compare the report against a recorded native golden:

- `tests/parity.rs` and `tests/node/parity.test.mjs` run
  `tests/b_5keV_si.toml` and check against `tests/b_5keV_si.golden.json`:
  10^4 ions of 5 keV B into Si, seed 1, reduced to `Rp`, `ΔRp` and the
  stopped count.
- `tests/session.rs` (which also holds the chunk-invariance and error tests)
  and `tests/node/session.test.mjs` run `examples/as_50keV_si_sio2.toml`
  against `tests/as_50keV_si_sio2.golden.json`, 1000 ions of the compound
  two-layer target with recoils followed.

The tolerance (one standard error) and its reason are in `tests/parity.rs`.

`tests/dynamic.rs` and `tests/node/dynamic.test.mjs` do the same for
`DynamicSimulation`, with `tests/as_dynamic.toml` and
`tests/as_dynamic.golden.json`; its tolerance is stated in `tests/dynamic.rs`.
The electron pair (`tests/electron.rs` and `tests/node/electron.test.mjs`)
uses `tests/electron.toml` and `tests/electron.golden.json`. It checks the
exact history count and incident energy, the front escape count within one
binomial standard deviation and the first layer's deposit within one measured
standard error. The total deposited energy uses the sum of the layer
standard errors, a conservative bound accounting for correlation between
layer deposits. These tolerances allow for platform math in individual cascades. Step-size and drain comparisons within each build are exact.

CI discovers every `tests/node/*.test.mjs` file and prints the size of the browser `.wasm` (raw and
gzipped) in the log of `.github/workflows/wasm.yml`.

## Notes

- `lindhard-cli`'s run driver is not used: it times itself with
  `std::time::Instant`, which panics on `wasm32-unknown-unknown`.
- rayon runs on the calling thread there, so results do not depend on the
  thread count (a tested invariant of the library).
