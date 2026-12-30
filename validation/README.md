# Validation harness

The three levels of [`docs/validation.md`](../docs/validation.md). One command
regenerates the results tables there:

```sh
validation/run.sh [--experiments] [--oracles]
```

| Path | Level | What |
|---|---|---|
| `../lindhard/tests/validation/` | 1 | Analytic and internal checks; a `cargo test` target, run in CI |
| `oracles/run.py`, `oracles/problems.json` | 2 | Runs `lindhard` and user-installed oracles (RustBCA, OpenTRIM) on matched problems |
| `oracles/run_electron.py`, `oracles/electron_problems.json`, `oracles/geant4_microelec/` | 2 | Electron comparison: runs `lindhard` and user-installed Nebula and Geant4 MicroElec (through our own Geant4 application) on matched electron problems ([docs](../docs/validation.md#electron-oracles-nebula-and-geant4-microelec-150)) |
| `oracles/summaries/` | 2 | Committed comparison summaries (scalar summary metrics only; [format](oracles/summaries/README.md)) |
| `oracle-runs/` | 2, 3 | Raw runs, regenerated locally; **gitignored** |
| `data/` | 3 | Published measurements with citations ([schema](data/README.md)); `data/digitize/` holds the scripts that digitized figures |
| `experiments/run.py` | 3 | Checks each dataset's provenance, runs `lindhard` on it with the defaults and with the stopping inputs varied; writes `experiments/results.json` |
| `experiments/backscatter.py`, `experiments/backscatter/` | 3 | Electron backscatter coefficient vs measurements (#148): checks `data/backscatter/`, runs the committed `[electron]` inputs at 1 to 30 keV and the elastic-correction sensitivity; writes `experiments/backscatter_results.json` (`run.sh --backscatter`) |
| `experiments/se_yield.py` | 3 | Secondary-electron yield δ(E) of Al, Cu, Si and Au against the measured sets of `data/se_yield/` (#149): checks them, runs `lindhard` electron runs (DHFS elastic potential), writes `experiments/se_yield_results.json`, evaluates the initial bounds (`--check`) and prints the tables spliced into `docs/validation.md` |
| `experiments/bremsstrahlung_aperture.py` | 3 | Absolute yields in the 0.00335 sr detector for Al and Ti. Build with `cargo build --release -p lindhard --example brems_point_detector`, then run `python3 validation/experiments/bremsstrahlung_aperture.py --run`. Both Born spectra run at every eligible energy. The input, optical data and executable identify each resumable case. `bremsstrahlung.py --check` verifies the complete set, energy yields, ratios and uncertainties. |
| `experiments/bremsstrahlung.py` | 3 | Thick-target bremsstrahlung ring-average yield of Al against the single-detector measurement of An et al. (2018) (#566). `--run` uses 10 million histories per energy at 5 to 25 keV for both spectra and writes `experiments/bremsstrahlung_results.json`. Partial runs and runs with fewer histories need a separate `--output`, for example `--run --energies 5000 --models elwert-born --histories 100000 --output al-5kev.json`. `--check` verifies the run IDs, history counts, common build version and executable SHA-256, and recomputes the yields and ratios from the stored polar-ring energy sums. `--run --detector` runs the point-detector comparison (release build of the example `brems_point_detector`) and writes `experiments/bremsstrahlung_detector_results.json`, which `--check` also recomputes. Its range is a sensitivity study and gives no verdict against the tolerance. `update_docs.py` splices the table into `docs/validation.md`. |
| `lib/lindhard_cli.py` | 2, 3 | Builds and drives the `lindhard` command; the run-reuse contract of "Resuming a sweep" |
| `lib/oracle.py` | 2 | The oracle-harness scaffolding both level-2 runners share: the `Oracle` base (binary resolution, the one `<PREFIX>_BIN`/`_SRC`/`_VERSION`/`_COMMIT`/`_BUILD` convention, version and commit), `NotConfigured`, `git_output` and the summary float rounding |
| `lib/dataset_checks.py` | 3 | The dataset rules every level-3 experiment shares (required text, `id` matches the file name, a row in `docs/data-provenance.md`) and the loop that applies them |
| `update_docs.py` | all | Splices the tables into `docs/validation.md` between marker comments |
| `check_manual_coverage.py` | docs | Fails if a variant of a model-selecting enum is not named in the physics manual (`book/src/models/`); run in CI |
| `book_walkthrough.py` | docs | Runs `examples/b_5keV_si.toml` once and writes (or with `--check`, compares) the output excerpts the user guide quotes; run in CI |

The harness scripts use the standard library only (Python 3.9 or newer). The
one-off digitizing scripts in `data/digitize/` also need numpy and Pillow;
the harness never runs them.

## Unit tests

Stdlib `unittest` files guard the harness itself (level-3 provenance
enforcement and the shared dataset rules, secondary-electron yield evaluation,
electron table-coverage summing and oracle identity, the run-reuse manifest
both resumable sweeps share, and the oracle scaffolding both level-2 runners
share). They need no build, simulation or third-party package. The
`validation-docs` CI job and `validation/run.sh` both run these tests before
the real-CLI comparisons. You can run the fast tests alone from the repository root.

```sh
validation/test-fast.sh
```

The runner finds its suites by file name: every `test_*.py` directly in
`experiments/`, `oracles/` and `lib/` runs, each in its own Python process,
and the first failure ends the run with a non-zero exit. A new stdlib suite
therefore needs no edit to the runner, to `run.sh` or to the CI job. A file
whose tests run the real CLI is named `integration_test_*.py` instead, so the
fast runner does not pick it up; where the real CLI is wanted it is called by
name: `experiments/integration_test_cuni_dynamic.py` (#448) and
`experiments/integration_test_sb_si_dynamic.py` (#512) in the
`validation-docs` CI job, the Sb-in-Si one also in `validation/run.sh`.

## Resuming a sweep

Two sweeps resume: the sputtering tuning sweep (`experiments/run.py`, through
`lindhard_cli.run`) and the backscatter sweep (`experiments/backscatter.py`,
through `run_one`). Both ask the one run-reuse contract in
`lindhard_cli.run_dir`: a finished run already under `oracle-runs/` is reused
instead of rerun. A git description is not a build identity (two dirty builds,
or an explicit stamp override, share one), so a run is reused only if all of
these agree:

- `manifest.json` in the run directory is a version-5 manifest marked complete;
- its recorded SHA-256 of the `lindhard` executable equals the current one
  (hashed once per sweep when `lindhard_cli.SweepBinary` is created);
- its recorded hash of the generated `input.toml` equals the current input;
- each referenced data file (same path) still has the recorded bytes: every
  stopping table for the tuning sweep, every `optical_elf` file for the
  backscatter sweep;
- the run's summary (`summary.json`, or `electron_summary.json` for the
  backscatter sweep) has the recorded hash and is complete enough to read.

A missing, malformed or obsolete manifest triggers a rerun. Versions 1 through
4 could certify a previous run's summary or a result from a different executable.
Sweeps that use the same run directory now take turns. Each holds the lock on
`.run.lock` from the reuse check until it has read the result and published
any new manifest. Runs in different directories can proceed in parallel.
Each CLI launch writes to its own temporary input and output paths, then
the driver publishes the completed output set to `out/`, removing stale
optional files of that run mode and preserving unrelated files. A CLI
surviving an interrupted driver can only write to its private paths.
Interrupted drivers may leave `.launch-*` input files beside `input.toml`
and temporary directories inside `out/` that can be removed after their
CLI has exited.
A required input that cannot be read (executable, data file) is an error.
Before a rerun, the runner deletes the old manifest and summary. It writes a
manifest only after the run succeeds and produces a fresh, readable summary.
If a data file's hash changes during the run, the runner rejects the result
and leaves the directory without a manifest.
Relative stopping table paths are resolved from the generated input's directory.
Both sweeps check the executable's file metadata around each launch and version
query. If it changes, the sweep stops and rejects any affected run.
`software.git_describe` is recorded in the manifest as provenance only.
By default, the backscatter sweep reruns each input and records each success.
Pass `--reuse` to resume it. Ion callers opt into both recording
and reuse by passing the executable's hash.

## Clean-room rules that apply here

From [`CONTRIBUTING.md`](../CONTRIBUTING.md):

- Oracles are run **unmodified**, installed by the user, and never vendored.
  Adapters write an oracle's input from its *published documentation* (paper,
  manual), never from its source code or its example inputs and test
  fixtures. RustBCA is GPL (Tier B); OpenTRIM is MIT (Tier A). Its SRIM-2013
  stopping tables are SRIM data: not used for matched runs today, and
  admissible as data with provenance.
- Raw oracle output, and the input files written for an oracle, stay in
  `oracle-runs/`. Commit only scalar summary metrics, with the oracle's name,
  version and upstream commit. Install oracles outside this tree.
- SRIM/TRIM output and the SRIM book's printed tables are data
  (CONTRIBUTING.md, Tier C and "Data"). Raw runs stay in `oracle-runs/` by
  default and summary metrics are committed; output wanted as a fixture or a
  selectable table is committed as a dataset with a provenance row naming the
  SRIM version or the book's edition and page. A comparison against data from
  the same code is a consistency check, not independent validation, and a
  model tuned to it is a named calibration (CONTRIBUTING.md, "Label what came
  from where").
- Every experimental dataset is cited to its paper and has a row in
  [`docs/data-provenance.md`](../docs/data-provenance.md).
