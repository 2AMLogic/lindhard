# Work Log

Chronological record of notable decisions and merges.

## Archives

- [2026-10](work_log/WORK_LOG_2026-10.md)

## Entries

### 2026-12-30

- **PR #1139**: refactor(python): share input file reading and error mapping
- **PR #1138**: Reuse voxel palette indices for input diagnostics and ion tuning
- **PR #1136**: build(site): generate the calculator's offline cache list from its staging list
- **PR #1135**: refactor(elastic): share ordered row building between plain and corrected solvers
- **PR #1134**: Validate Al and Ti bremsstrahlung over the measured detector aperture
- **PR #1133**: feat(validation): Al bremsstrahlung yields at the detector's angle (#566)
- **PR #1132**: feat: azimuth-binned bremsstrahlung tally and Al yields toward the detector (#566)
- **Issue #1124** (closed): Share Python input file error handling across the three TOML loaders
- **Issue #1127** (closed): Reuse voxel palette indices for input diagnostics and ion tuning
- **Issue #1129** (closed): Use the calculator staging list to generate its offline cache
- **Issue #1119** (closed): Share ordered elastic-table row building between the plain and corrected solvers
- **Issue #566** (closed): [Photon channel #548] B: bremsstrahlung generation in electron runs and emitted photon spectrum by face

### 2026-12-29

- **PR #1128**: feat(photon): opt-in Elwert factor and Al ring-average bremsstrahlung comparison
- **PR #1016**: feat(electron): opt-in bremsstrahlung channel, Al yield against data
- **PR #1126**: fix(web): make the simulator reload offline on a clean-URL host (#1125)
- **PR #1123**: fix(cli): include side escapes in the ion summary energy budget (#1121)
- **PR #1122**: Deprecate lindhard_cli::output::export_csv
- **PR #1120**: Measure ion lateral and radial results from the beam entry point
- **PR #1115**: Drive the electron and dynamic sessions from the simulator page
- **PR #1118**: Expose [target.voxels] and [[target.meshes]] target inputs for ion and electron runs
- **PR #1112**: Expose stopping_table (dE/dx and CSDA range grids) in lindhard-py with CLI parity
- **PR #1111**: Add a steppable WebAssembly session for electron transport
- **Issue #1125** (closed): Make the simulator work offline on the published site, where its browser test fails
- **Issue #1121** (closed): summary.json leaves lateral escapes out of the ion energy budget
- **Issue #1074** (closed): Simplify: remove the caller-less output::export_csv wrapper in lindhard-cli
- **Issue #1117** (closed): Ion lateral and radial moments are measured from y = z = 0, not from the beam entry point
- **Issue #1113** (closed): Drive ElectronSimulation and DynamicSimulation in the lindhard-wasm Web Worker and browser simulator UI
- **Issue #1114** (closed): Expose [target.voxels] 3-D VoxelGrid and [[target.meshes]] STL/OBJ target inputs across ion and electron TOML runs
- **Issue #1110** (closed): Expose stopping_table (electronic/nuclear dE/dx and CSDA range grids) in lindhard-py with CLI parity
- **Issue #1109** (closed): Add a steppable ElectronSimulation WebAssembly session to lindhard-wasm with chunk-invariant Node parity tests

### 2026-12-28

- **PR #1107**: chore(deps): bump serde from 1.0.229 to 1.0.230 in the cargo-minor-patch group across 1 directory

### 2026-12-26

- **PR #1104**: Drop the identity index vectors from the Python charge getters
- **PR #1102**: refactor: share resume caching between dynamic validation drivers
- **PR #1082**: chore: remove the finished lindhard-gpu-proto spike (#1076)
- **Issue #1101** (closed): Remove redundant charge-grid index vectors from Python getters
- **Issue #1097** (closed): Simplify: share one resume cache between the two dynamic-composition Runner classes
- **Issue #1076** (closed): Remove the finished lindhard-gpu-proto spike, keeping the GPU feasibility report
- **Issue #469** (closed): Live-verify the in-browser ion-implantation simulator (lindhard-wasm) in a real browser

### 2026-12-25

- **PR #1100**: Share the depth-profile row checks between the three export-srim readers
- **PR #1099**: Run fluence-dependent [dynamic] inputs in the WebAssembly session
- **PR #1098**: Simplify: remove the no-op PyArray2 import shim in lindhard-py and the unread SERIES_COUNT constant
- **PR #1095**: ci: check pip install from PyPI on Linux, macOS and Windows
- **PR #1094**: Simplify: share the duplicated BCA test helpers
- **PR #1093**: Python: electron write(dir), tally accessors and table cache
- **PR #1092**: test(e2e): let the calculator pages finish loading before clicking the wordmark
- **PR #1091**: Remove unused Python definitions, locals and imports in scripts and tests
- **PR #1090**: Add a Python Crystal class so Run can build crystalline targets
- **PR #1087**: Fix red site browser tests after the dark 2AM palette push
- **Issue #1096** (closed): Simplify: share the depth-profile row checks between the three CSV readers in export-srim
- **Issue #1080** (closed): Run fluence-dependent [dynamic] inputs in the WebAssembly session
- **Issue #1086** (closed): Simplify: remove the no-op PyArray2 import shim in lindhard-py and the unread SERIES_COUNT constant
- **Issue #959** (closed): First PyPI release: register the trusted publisher, tag, verify pip install on three platforms
- **Issue #1084** (closed): Simplify: share the duplicated test helpers between ion/bca mod.rs and setup.rs
- **Issue #1079** (closed): Python ElectronRunResult: add write(dir), PSF, charge and exposure arrays, and table cache control
- **Issue #1089** (closed): main is red: wordmark tests on the calculator pages cancel the WASM/Worker load (Book workflow, intermittent)
- **Issue #1088** (closed): Simplify: remove unused Python definitions, locals and imports in scripts and tests
- **Issue #1081** (closed): Add a Python Crystal class so Run can build crystalline targets
- **Issue #1085** (closed): main is red: site browser tests fail since the dark 2AM palette push (9b31d390)

### 2026-12-24

- **PR #1078**: docs+test: cover the lateral fate that [[target.solids]] runs write to ions.csv
- **Issue #121** (closed): docs/cli.md + CHANGELOG + test: cover the lateral fate that [[target.solids]] runs write to ions.csv
- **PR #1075**: docs: structure file, what lindhard needs to build a Stack (#1073)
- **PR #1072**: fix(ci): pin linux-x86_64 wheel runner to ubuntu-24.04 for Python 3.9
- **PR #1071**: chore: release 0.1.0
- **PR #1063**: fix: remove the CLI version pin from the Python binding
- **Issue #1073** (closed): Structure file v1: review the entry face, open layer, lateral extent and material identity for a Stack reader
- **Issue #1061** (closed): Remove the redundant CLI version pin from the Python binding before the 0.1.0 bump

### 2026-12-22

- **PR #1069**: docs: retitle a duplicate-keyed WORK_LOG bullet to unblock rotation
- **Issue #1068** (closed): Restore work-log archive rotation while preserving both #827 records
- **PR #1064**: feat: tally defects per element; write VACANCY.txt in export-srim
- **Issue #1047** (closed): Tally vacancies by target element and primary knock-ons by depth, and write VACANCY.txt in export-srim
- **PR #1038**: Bump Repo Skills 0.29.20 -> 0.29.29
- **PR #1065**: fix: parse the landing page's workspace version as TOML
- **Issue #1060** (closed): Read the workspace version with a TOML parser in assemble_site.py
- **PR #1051**: fix(validation): backscatter run reuse keys on executable bytes
- **PR #1057**: fix: read the MSRV job's rust-version through the TOML helper
- **PR #1058**: fix(examples): replace a stack panic with an error on solid targets
- **Issue #1046** (closed): Share one run-reuse manifest between the ion helper and the backscatter experiment (the backscatter copy reuses another executable's results)
- **Issue #1054** (closed): Reuse the workspace TOML reader for the MSRV CI check
- **Issue #1056** (closed): fix(examples): reject solid electron targets in layer-stack validation examples

### 2026-12-21

- **PR #1052**: feat: split the energy profiles by ion and recoil; export IONIZ.txt
- **PR #1053**: feat(electron): accept [[target.solids]] in electron inputs
- **Issue #1048** (closed): Split the energy-by-depth profiles into ion and recoil parts, and write IONIZ.txt and PHONON.txt in export-srim
- **Issue #1049** (closed): Electron runs on [[target.solids]]: TOML input for a laterally varying electron target
- **PR #1050**: docs(roadmap): add the M3 high-fluence profile to the waiting table
- **PR #1044**: docs: write the roadmap
- **PR #1043**: build(deps): bump the cargo-minor-patch group across 1 directory with 2 updates
- **PR #1042**: refactor: share ENDF-6 float parser between EADL and EPDL readers
- **PR #1041**: refactor(inelastic): reuse gas Fermi wavenumber in single-pole Penn
- **Issue #1045** (closed): Clarify the roadmap’s coverage of M3 validation blockers
- **Issue #1039** (closed): Simplify: share the ENDF-6 numeric field parser between EADL and EPDL readers
- **Issue #1040** (closed): Simplify: reuse the electron-gas Fermi wavenumber conversion in single-pole Penn

### 2026-12-16

- **PR #1035**: Bump Repo Skills 0.27.8 -> 0.29.20

### 2026-12-14

- **PR #1034**: build(deps): bump the cargo-minor-patch group across 1 directory with 2 updates

### 2026-12-10

- **PR #1032**: refactor(site): hash and stamp game assets from one list
- **Issue #1030** (closed): Use one game asset list for cache hashing and URL versioning
- **PR #1031**: docs(electron): mark internal beam_serde_module sketch as text fence

### 2026-12-08

- **PR #1029**: fix(game): bust stale JS/WASM caches and support click, button, and keyboard ion launch
- **PR #1028**: feat(site): add 3-end ion implantation curling game and lindhard.2amlogic.com routing

### 2026-12-07

- **PR #1026**: Bump the cargo-minor-patch group across 1 directory with 3 updates
- **Issue #1024** (closed): Remove the hand-kept module, subcommand and source tables from the crate READMEs: unguarded copies of the maintained lists, two months behind
- **PR #1025**: docs: replace crate README tables with pointers to the maintained lists
- **Issue #1019** (closed): Compare the whole SummaryTally in the ion thread-count determinism tests instead of two hand-kept bit lists (each omits fields the other pins)
- **PR #1022**: test: compare whole SummaryTally in ion determinism tests
- **Issue #1020** (closed): Finish #745 in the inelastic models: share the energy-loss check (3 copies) and the DIIMFP momentum limits (4 copies)
- **PR #1023**: refactor(inelastic): share the loss check and DIIMFP momentum limits
- **Issue #1011** (closed): Share the workspace version check between the CLI and wheel releases
- **PR #1014**: ci: share one version check between the CLI and wheel releases
- **Issue #1007** (closed): Share the wasm-bindgen CLI installer between the Book and WASM jobs
- **PR #1009**: ci: share one wasm-bindgen CLI installer between the Book and WASM jobs
- **Issue #1013** (closed): Discover fast validation suites by filename
- **Issue #1015** (closed): Share one bit-exact EventLog between the electron determinism tests (the two copies pin different components)
- **PR #1018**: refactor(validation): discover the fast suites by file name
- **PR #1017**: refactor(tests): share the bit-exact EventLog via tests/common

### 2026-12-06

- **Issue #177** (closed): [Epic #11] Benchmarks follow-up: quiet-machine thread scaling and Nebula CPU timings (remainder of #152)
- **Issue #1003** (closed): Discover simulator Node tests by filename in WASM CI
- **Issue #643** (closed): [Epic #630] SRIM-format output writers
- **Issue #642** (closed): [Epic #630] TRIM.IN importer
- **PR #1005**: feat(cli): convert TRIM batch inputs to lindhard TOML
- **PR #1006**: docs(benchmarks): publish electron scaling and Nebula CPU timings
- **PR #1004**: ci: discover the WASM job's Node tests by filename
- **PR #999**: feat: add export-srim, SRIM-style files from a finished run
- **PR #1000**: docs(validation): restate unmet M3 criteria and missing evidence
- **PR #631**: feat: add photon transport with EPDL2017 cross sections and per-region photon dose
- **Issue #998** (closed): M3 validation: restate the two unmet criteria and identify the missing high-fluence profile
- **Issue #562** (closed): [Photon channel #548] A: photon transport with cited attenuation data and per-layer photon dose
- **Issue #827** (closed): Live-verify the #809 prose-only CI path gate on the forge
- **Issue #195** (closed): Guard refinement: resolve builder no-op marker in an owned worktree
- **Issue #220** (closed): Guard decision review: worktree-write-confinement blocks sweep checkpoint snapshots

### 2026-12-05

- **PR #995**: docs(cli): make the exposure example run as written
- **PR #993**: docs: backfill five 0.0.1 entries missing from the changelog
- **PR #994**: docs(book): list every subcommand and drop the stale CSV count
- **PR #991**: fix(clippy): use then_some and drop double must_use for newer clippy
- **Issue #992** (closed): CLI reference: the `lindhard exposure` example fails as written (`--x0-m -5e-7` is parsed as flags)
- **Issue #989** (closed): CHANGELOG: record five user-visible features that shipped in 0.0.1 without an entry
- **Issue #990** (closed): Book guide: list the `exposure` and `stopping-table` subcommands and correct the output-page file count

### 2026-12-04

- **PR #988**: Bump Repo Skills 0.27.4 -> 0.27.8
- **PR #979**: Bump Repo Skills 0.27.3 -> 0.27.4
- **PR #985**: refactor(py): forward package stub exports from the extension stub
- **Issue #981** (closed): Forward Python package stub exports from the extension stub
- **PR #983**: test(validation): replace the oracle's live-Git case with a mocked failed exit
- **Issue #982** (closed): Remove the oracle failure test’s dependence on Git directory discovery

### 2026-12-03

- **PR #977**: docs(provenance): cite CODATA 2022 and Robertson-Wallace pages
- **Issue #975** (closed): Read the papers in the library that lindhard can use; request the ones still missing
- **PR #966**: ci: remove the scheduled advisories workflow, its reporter and tests
- **Issue #965** (closed): Remove the weekly advisories workflow; fleet scanning moves to 2am
- **PR #971**: fix: run the same fast validation suites locally and in CI
- **Issue #970** (closed): Share the fast validation test list between CI and local runs
- **PR #972**: refactor(cli): split output.rs into summary, csv and dynamic submodules
- **Issue #968** (closed): Simplify: split 1,313-line lindhard-cli/src/output.rs into sibling summary, csv, and dynamic modules
- **PR #969**: test(cli): extract table-cache cases into an examples child module
- **Issue #964** (closed): Extract the table-cache cases from the CLI examples test suite
- **Issue #199** (closed): CI: add a RustSec advisories gate to cargo-deny
- **Issue #962** (closed): Share planar target resolution between ion and electron inputs
- **PR #963**: refactor(input): share planar layer collection and stack construction
- **Issue #854** (closed): Champion's out-of-band AC gate satisfies itself: its own ac-hold notice contains a current-head loom:ac-verified marker

### 2026-12-02

- **PR #960**: perf: skip the redundant valence build in inner-shell assembly
- **Issue #930** (closed): Skip the discarded valence table build during inner-shell assembly
- **Issue #28** (closed): Epic: Python and WASM bindings
- **PR #956**: refactor: split ion::dynamic::grid2d into target and tally submodules
- **PR #954**: Bump Repo Skills 0.26.1 -> 0.27.3
- **Issue #955** (closed): Simplify: split 1,513-line ion/dynamic/grid2d.rs into sibling target and tally modules

### 2026-11-30

- **PR #952**: refactor(tally): split psf.rs into binning/model/fit/report modules
- **Issue #951** (closed): Split tally/psf.rs (1448 lines) into submodules
- **PR #949**: refactor(tally): split voxel.rs into csv and vtk submodules
- **Issue #948** (closed): Extract CSV, damage-export, and VTK text codecs from tally/voxel.rs
- **PR #936**: test: share ELF setup and typed resolution in electron input tests
- **Issue #935** (closed): Share fixture setup and resolution in electron input unit tests
- **PR #947**: refactor(ion): split bca/mod.rs into beam, types and setup submodules
- **Issue #946** (closed): Simplify: split 2,464-line ion/bca/mod.rs into sibling beam, types, and setup modules
- **Issue #945** (closed): Loom resync imports private sibling-project names into this public repo's .loom/ surfaces

### 2026-11-29

- **PR #944**: chore: resync installed Loom surfaces

### 2026-11-26

- **PR #939**: refactor(electron): split transport.rs into types/tally/sampling
- **Issue #937** (closed): Simplify: split 2,005-line electron/transport.rs into sibling types, tally, and sampling modules
- **PR #933**: test(cli): share one cross-thread output assertion across the determinism tests
- **PR #928**: docs(ci): name v1.0.6 in the crates-io-auth-action pin comment
- **Issue #932** (closed): Share the output comparison across seven CLI determinism tests
- **Issue #921** (closed): release.yml: pinned-action comment still says v1.0.5 after the v1.0.6 SHA bump
- **PR #927**: perf(py): build damage_export arrays from the prepared report, skipping the CSV round trip
- **Issue #926** (closed): Remove the in-memory CSV round trip from Python damage exports

### 2026-11-25

- **PR #920**: build(deps): Bump rust-lang/crates-io-auth-action from 1.0.5 to 1.0.6 in the github-actions group across 1 directory

### 2026-11-24

- **PR #925**: refactor(tally): split electron.rs into acc, charge and report submodules
- **Issue #924** (closed): Simplify: split 2,245-line tally/electron.rs into sibling acc, charge, and report modules

### 2026-11-23

- **PR #919**: build(deps): Bump toml from 1.1.8+spec-1.1.0 to 1.2.1+spec-1.1.0 in the cargo-minor-patch group across 1 directory
- **PR #923**: test(cli): reuse check output for stderr in invalid-input helpers
- **Issue #922** (closed): Reuse check stderr in CLI invalid-input tests

### 2026-11-22

- **PR #918**: refactor: split Input::resolve_with_sets into per-stage helpers
- **PR #916**: refactor(cli-tests): share resolve, direct engine setup and scratch dirs in common
- **Issue #917** (closed): Simplify: split 468-line Input::resolve_with_sets into per-stage helpers
- **Issue #915** (closed): Consolidate remaining duplicated helpers and scratch dirs across lindhard-cli/tests

### 2026-11-19

- **PR #914**: release: v0.0.1
- **PR #913**: ci: publish crates with crates.io trusted publishing
- **PR #911**: docs(damage-export): state v2 adds mass_kg column after deposited_ev
- **Issue #912** (closed): Publish crates with crates.io trusted publishing (CI crates publish is broken: secret never set)
- **Issue #728** (closed): Shared blocks, material schema, structure file and two interchange formats: proposals touching lindhard
- **Issue #910** (closed): docs: damage-export format doc still says "same columns" as voxel_tally.csv after the v2 mass column

### 2026-11-18

- **PR #909**: feat(tally)!: damage export v2 with neutral banner, producer key and per-voxel mass
- **PR #908**: refactor(mermin_fit): drop redundant hand equilibration before linalg::solve
- **PR #906**: feat(tally): per-voxel target mass from the geometry
- **PR #901**: refactor: share one scale-relative Gaussian-elimination solver
- **PR #905**: docs: cite standing tracker #902 from the elastic gate skip and ignore reason
- **PR #900**: refactor(bethe): drop redundant with_effective_charge setter
- **PR #899**: cli: share one RFC 4180 csv_field and drop unused to_si from stopping-table
- **PR #898**: fix(stopping-table): list user tables per pair in the JSON report
- **PR #895**: cli: scope the unused-user-table warning to the (ion, target) pair
- **PR #892**: cli: warn on unused user stopping tables in stopping-table terms
- **Issue #904** (closed): Damage export v2: neutral banner, producer key, no units key, mass column
- **Issue #907** (closed): mermin_fit's hand-rolled Jacobi equilibration is now redundant (linalg::solve equilibrates), and its comment misdescribes the shared solver
- **Issue #903** (closed): Per-voxel mass for the damage export
- **Issue #771** (closed): Consolidate the three copies of Gaussian elimination with partial pivoting (and their divergent singularity tests)
- **Issue #739** (closed): Decide whether the statistical.yml --skip for the elastic completion gate needs an open tracking issue
- **Issue #777** (closed): Trim never-called public API before 0.1.0 locks the surface: 8 items with zero references
- **Issue #897** (closed): Remove duplicate csv_field and unused to_si from stopping-table
- **Issue #896** (closed): stopping-table: a pair entry lists the user-table model even for a pair the table does not cover
- **Issue #894** (closed): stopping-table: unused-user-table warning says "this input" but is judged per (ion, target) pair
- **Issue #890** (closed): stopping-table: the unused-table warning names physics.follow_recoils, a key the input rejects
- **PR #867**: Bump wasm-bindgen from 0.2.129 to 0.2.130 in the cargo-minor-patch group across 1 directory
- **PR #650**: feat: add stopping-table subcommand for stopping and CSDA range tables
- **Issue #637** (closed): [Epic #630] `lindhard stopping-table`: stopping and range tables over an energy grid

### 2026-11-17

- **PR #887**: ci: key the python job's rust-cache on the resolved Python version
- **PR #884**: ci: key rust-cache on setup-python's resolved python version (#878)
- **PR #883**: ci: catch the hyphenated cargo-audit spelling in the no-advisories guard
- **PR #881**: fix: ban cargo audit and rustsec/audit-check spellings in no-advisories ci.yml guard
- **PR #877**: ci: match the no-advisories guard per step so env/flag indirection cannot hide a check
- **PR #875**: ci: pin the rust job's python interpreter and key rust-cache on it (#872)
- **Issue #886** (closed): CI: the `python` job's rust-cache key carries no Python version at all (#878's fix covers only the `rust` job)
- **Issue #885** (closed): CI (macOS): pyo3 resolves the image's python.org framework, not setup-python's toolcache interpreter — residual stale-cache window outside #878's key
- **Issue #882** (closed): CI: no_advisories_check misses the hyphenated `cargo-audit` invocation
- **Issue #880** (closed): no-advisories CI guard keys on the word "advisories": `cargo audit` and `uses: rustsec/audit-check` still pass
- **Issue #878** (closed): CI: rust-cache key carries only the Python minor (py-3.12) while the baked pyo3 link path is patch-specific (3.12.10)
- **Issue #876** (closed): Tighten test_ci_runs_no_advisories_check: the narrowed ban misses advisories checks spelled via env/flag indirection
- **Issue #872** (closed): CI: macOS Rust leg links lindhard-py against a cached pyo3 build-script path (-lpython3.15) the runner lacks
- **PR #874**: ci: run the .github/scripts unit-test suites in workflow-checks
- **Issue #871** (closed): CI: run the .github/scripts unit tests (test_check_wasm_bindgen_pin.py and the RustSec advisories reporter's unit tests) in workflow-checks
- **PR #870**: ci: assert the workflows' wasm-bindgen pin matches the crate pin
- **Issue #868** (closed): CI gate: assert the wasm-bindgen CLI pin in workflows matches lindhard-wasm/Cargo.toml

### 2026-11-16

- **PR #863**: ci: restate the rust cap comment across five green -O3 runs
- **Issue #861** (measured from `gh api repos/2AMLogic/lindhard/actions/runs/<id>/jobs` job start/completed timestamps; five green `-O3` runs, 2026-11-15/16): the `rust` cap comment's worst-leg and spread bullets are restated from one run snapshot to the whole matrix — runs 43770337253 @ `f18e015` (main), 43772463891 @ `e916859` and 43775944627 @ `b8a686f` (PR #860's `feature/issue-855` branch; its test tree is byte-identical to main @ `11c86ad`'s, while the two earlier main runs predate the #855 10-line straggling.rs cut), 43778248787 @ `7a0b938` (main), 43779864274 @ `11c86ad` (main). Per-leg job totals: macOS 7m48s-19m06s (swing 11m18s, 2.45x), ubuntu-24.04 10m41s-17m13s (6m32s, 1.61x), ubuntu-24.04-arm 11m41s-12m36s (55s, 1.08x). The worst leg alternates run to run (macOS, macOS, ubuntu-24.04, ubuntu-24.04, macOS), so the comment no longer names one leg from one snapshot: worst observed total 19m06s (macOS, run 43779864274 @ `11c86ad`, 2026-11-16) — the issue's predicted instability, now with the new-worst run landing after the issue was filed. The macOS-specific spread attribution is corrected: spread is whole-matrix (both x86 legs swing, the arm leg barely moves), and the ~13 min opt-level-0 bound (measured across 9 green runs 2026-11-15, pre-#859) is measured adequate at `-O3` — the largest observed swing (11m18s) stays inside it, the issue's "measured refutation" landing. Derivation inputs updated: 19m06s + ~13m ≈ 32m vs the 75-min cap, ~43 min of margin; `timeout-minutes: 75` unchanged; runner-variance hypothesis in the issue's "Suspected cause" remains untested (out of scope)
- **PR #860**: test: cut straggling_none_makes_no_draw to 300 histories; restate CI cap budget from the -O3 tree's figures

### 2026-11-15

- **PR #859**: ci: compile the test profile at opt-level 3
- **PR #858**: docs: record #851's opt-level A/B verdict in WORK_LOG (test execute half 7.56x at -O3)
- **PR #853**: docs: distinguish whole-run cancels from gate failures in prose-gate fail-closed sentence
- **Issue #850** (closed): CONTRIBUTING.md's prose-gate paragraph still describes the pre-#841 `always()` semantics
- **Issue #855** (measured: per-test isolation plus a same-load before/after pair on this host; CI figures from run 43748757639): the filed three-test critical-path hypothesis for `tests/straggling.rs` is **refuted** — run alone (`RAYON_NUM_THREADS=4`, `--test-threads 1`, debug, one test at a time), the nominally largest test is nearly the cheapest: `transmitted_variance_matches_bohr_in_a_thin_foil` 4.63s (25 000 histories on the energy-dependent free path, i.e. long flights), while the real heavy set all sits on the constant free path's ~480 flights/history: `transmitted_variance_matches_bohr_with_constant_free_path` 64.5s (3000 histories, statistical — untouched), `straggling_run_is_bit_identical_across_thread_counts` 50.4s, `straggling_none_makes_no_draw` 48.3s (4 × 500), `mean_loss_is_unbiased_with_constant_free_path` 41.1s, `crystal_lattice_flight_mean_loss_is_unbiased` 37.6s, `relativistic_variant_mean_loss_is_unbiased` 22.0s, `crystal_straggling_run_is_bit_identical_across_thread_counts` 14.4s, and the two conservation tests ≤ 0.4s each (all 10 passing; opt-level-0 figures — the whole file costs 39.96s per ubuntu leg in CI at #859's `-O3`, run 43772463891). Only the exact-assertion count moves: `straggling_none_makes_no_draw` 500 → 300 histories per run, the trade `straggling_run_is_bit_identical_across_thread_counts` already states for bit-equality assertions; same-load local pair 54.8s → 36.4s (−34% isolated ≈ −74 CPU-s ≈ −18s on the saturated ubuntu leg — real but within the minutes-scale job spread). The statistical bounds #844 documented (the ~1% and 2.6% standard-error derivations) are untouched. The cap comment in `ci.yml` keeps the #844-tree figures as history (worst green total 49m18s, ubuntu-24.04 @ run 43748757639, `tests/straggling.rs` 13.78s → 482.80s across it) but now derives from this PR's own run 43772463891 @ `e916859`, because #859's `[profile.test] opt-level = 3` landed in this PR's base between that measurement and review: worst green total 15m39s (macOS, test step 14m13s), ubuntu-24.04-arm 11m41s, ubuntu-24.04 10m41s, `tests/straggling.rs` 39.96s (10 passed, ~7% of the ubuntu test step — no longer its driver); worst + the ~13 min macOS spread, carried over from the opt-level-0 regime as an unmeasured upper bound, ≈ 29m vs the 75-min cap, ~46 min of margin; `timeout-minutes` unchanged. No local concurrent (multi-test) run was taken — the shared 8-vCPU dispatch worker sat at load 20-30 during this work, so AC2's concurrent before/after pair is CI's — but that CI pair is **not** attributable to this PR's cut: 482.80s @ 43748757639 → 39.96s @ this PR's run also carries #859's `-O3`; the reduction's own estimate stays the same-load pair above (54.8s → 36.4s, −34% isolated)
- **Issue #857** (applied; licence is #851's A/B measurement, run 43754676167 on one `macos-latest` runner, probe branch `ci-probe/851` deleted unmerged): `[profile.test]` `opt-level = 3` added to the root `Cargo.toml` — the A/B measured the equivalent env-var form (`CARGO_PROFILE_TEST_OPT_LEVEL=3`) at 7.56x on the execute half (2348.7s → 310.5s across the 76 test binaries, 76/76 green in both arms, doctests green). Caveat recorded by the curation: the A/B tree predated #844, so its `straggling.rs` ledger row covers the 4-test file, not #844's six new tests — those were first exercised at `-O3` by this PR's own CI (all three `rust` legs are the gate per the issue's Test Plan)
- **Issue #851** (measured on scratch branch `ci-probe/851` with a two-arm `zz-probe-851.yml` restored from #849's harness, run 43754676167 / job 132936049187, `macos-latest`, probe and branch deleted unmerged): `CARGO_PROFILE_TEST_OPT_LEVEL=3` — measured exactly equivalent to a root `[profile.test] opt-level = 3` — collapses the `test` step's execute half **7.56x**: the 76 test binaries ran serially in **2348.7s** at the default opt-level 0 (arm A) vs **310.5s** at -O3 (arm A′), both arms 0 failures, arm A reproducing #849's 2321.5s baseline within +1.2% on a different runner; the top 3 fall 7.27x (0.138x ratio: `examples` 528.2→87.7s, `penn_full` 301.0→44.7s, `cli_equivalence` 278.3→20.0s) and the top 10 7.8x — decision-rule branch 1 (≥2x) — with concentration roughly unchanged (top-3 share 47.2%→49.1%); no binary or label-group is materially slower under -O3 (worst ≈1.00x, on sub-2s table-cache/provenance targets); the FP constraint is cleared by the stronger detector — every golden-file / published-reference comparison binary (`golden`, `validation`, `electron_elastic_reference`, `mermin_inelastic`, `penn_inelastic_table`, `electron_bench_determinism`, `parity`, …) and every thread-count identity test's binary (`examples`, `crystal_input`, `bca`, `exposure`) green in arm A′, on aarch64 macOS, closing the x86-only caveat the curation recorded; build halves not compared by design (arm A warm ≈139s vs arm A′ cold ≈489s at -O3); the run is red only because step E (report-only) died on BSD `join`'s `-o` after both measurement steps had printed their ledgers. Application filed as #857; projects the production `test` step ≈2389s → ≈8 min
- **PR #852**: docs: record the macOS test-step build/run split and ledger in WORK_LOG
- **PR #848**: ci: raise rust job timeout 45 -> 75 min, restate stale budget comment with dated measurements
- **Issue #847** (closed): CI flake: Rust (macos-latest) cancelled by the 45-min job timeout at the cache-save step after fmt/clippy/test all passed
- **PR #846**: ci: run the prose-gated jobs under !cancelled() so a supersede cancels them
- **PR #845**: docs: record the #809 prose-gate live verification in WORK_LOG
- **PR #844**: fix: draw Bohr straggling per accumulated path segment so the mean loss stays unbiased
- **Issue #829** (closed): Straggling: the per-flight [0, E] truncation inflates the mean electronic loss 2.5-3.7x at short flights
- **PR #843**: test: say what the clamp test's upper bound actually defends
- **Issue #835** (closed): Clamp test comment still overstates its reach: the `de > 0.0` guard, not only the clamp, is what the upper bound exercises
- **PR #842**: docs: record the #831 measurement — always() defeats cancel-in-progress on the gated CI jobs
- **PR #834**: perf: hoist the Bohr straggling variance per layer beside loss_coef
- **Issue #815** (closed): Hoist Bohr variance per layer out of the per-flight path (straggling perf)
- **Issue #849** (measured, probe branch `ci-probe/849` deleted, run 43744655930): the macOS `test` step's cost is execution, not build — `cargo test --workspace --no-run` 137s (warm `rust-cache`, one-test-file delta) vs 2321.5s executing the 76 test binaries serially vs 10s doctests; reconstruction 2471s ≈ the production step's fresh 2389s @ `711fddf` (job 132896114092, same day); execute time is concentrated: the top 3 binaries (`examples` 581.1s, `penn_full` 292.7s, `cli_equivalence` 249.1s) are 48.4% of execute, the top 10 are 73.8%, and one test (`page_generated_crystal_input_gives_the_cli_report`, 256.9s) alone is 11%; the opt-level A/B follow-up is filed as #851
- **Issue #841** (measured on scratch branch `ci-probe/841` with a throwaway `zz-probe.yml`, runs 43730538826 / 43730913335 / 43731027188, probe and branch deleted unmerged): `!cancelled()` preserves the rule-6 fail-closed dispatch — the undocumented case is settled: a `needs` job that dies on its **own** `timeout-minutes` (workflow itself not cancelled) does **not** make `cancelled()` true for its dependents. Run 43730538826: `gate` concluded `cancelled` at its own 1-min timeout and the `!cancelled() && (needs.gate.result != 'success')` dependent still dispatched (log: `DISPATCHED result=cancelled`) alongside the `always()` control. Supersede check, run 43730913335 superseded by 43731027188: the `!cancelled()` dependent was killed mid-flight (`cancelled`, ~1s into a 60s sleep, never completed) while the `always()` control **started after the supersede** and ran to `success` — the same within-one-run contrast as #831's production table, so the switch reclaims the ≈130 post-supersede runner-minutes. `always()` → `!cancelled()` landed on the `rust` and `python` gates with all three legs verbatim; a manual cancel of a `push: branches: [main]` run now skips the gated jobs too (a cancelled run is no verdict). The `changes`-job invariants comment is untouched.
- **Evidence for issue #827**: live verification of #809's CI prose gate — criterion 6: prose-only scratch PR #837, run 43722391248 (gate success, `Rust (${{ matrix.os }})` + Python `skipped`, 2m20s); criterion 3: forced `exit 1` atop the classify step, run 43722764412 (gate `failure`, all four gated jobs still ran and passed, run red — rule 6 holds); criterion 5: scratch PR #838, run 43722425806 (gate success, gated jobs ran, red in `figures` at the SVG byte-check and all three Rust legs at `backscatter.rs::committed_docs_figure_is_current`); criterion 4: scratch PR #839, run 43726035282 (gate success, gated jobs ran, red in `figures` at the page byte-check and all three Rust legs at `stopping_report.rs::committed_page_is_what_the_generator_renders`); criteria 1/2/7/8 were observed off runs 43718734512, 43715171750, 43706905404, 43714952941; scratch PRs closed unmerged, branches deleted
- **Issue #831** (measured, scratch PR #836 deleted unmerged): `always()` in the prose gate's `if` **defeats `cancel-in-progress`** — on superseded run 43721980560 all four gated jobs kept running after the superseding push: `Rust (ubuntu-24.04)` `success` (+40 min), `Rust (ubuntu-24.04-arm)` `success` (+41 min), `Python bindings (lindhard-py)` `success` (+6 min), `Rust (macos-latest)` `cancelled` by its own 45-min `timeout-minutes` overrun (+43 min); ≈130 runner-minutes after the supersede, above the ~95-min ceiling #831 estimated. Second-order effect: replacement run 43722473563 sat pending ~43 min in the concurrency group — the newer push's CI did not start until the doomed run's jobs vacated. Corroborated on run 43721484232 (Python bindings ran to `success` across a supersede). `always()` stays as written for now — the rule-6 fail-closed reason stands until #841 measures whether `!cancelled()` preserves it.
- **PR #832**: test: cover crystal-path Bohr straggling and make the clamp test bite
- **Issue #830** (closed): Straggling test coverage: no committed crystal+straggling test, and the clamp test does not test the clamp
- **PR #825**: docs: collapse repeated Unreleased sub-sections in CHANGELOG.md and name the two published crates
- **Issue #814** (closed): CHANGELOG.md: collapse the repeated sub-sections under [Unreleased], and fix the "both crates" antecedent
- **PR #798**: feat(wasm): crystal controls and beam azimuth on the simulator page
- **Issue #782** (closed): Simulator page: crystal orientation controls, now that the session transports [[crystal]]
- **PR #828**: chore: gate Rust/Python CI jobs behind a fail-closed prose filter
- **Issue #809** (closed): CI: ci.yml has no path filtering, so a docs-only PR runs the full Rust matrix (~98 runner-minutes measured)
- **PR #820**: refactor: call elements::symbol at the five inline fallback copies
- **Issue #806** (closed): Five element-symbol copies survive #788: the inline copies its `fn symbol` grep could not see
- **PR #799**: feat: sample opt-in Bohr energy-loss straggling in BCA transport
- **Issue #767** (closed): Opt-in Bohr energy-loss straggling in ion BCA transport
- **PR #824**: docs: record the #768 CSG-target API change and correct stale lateral-face comments
- **Issue #819** (closed): CHANGELOG: no ### Changed entry for the breaking Resolved/IonTally ion-target API change
- **Issue #823** (closed): Remove unused rayon dependency from lindhard-py
- **Issue #821** (closed): Remove unused rayon dependency from lindhard-py
- **Issue #817** (closed): Remove unused rayon dependency from lindhard-py
- **PR #816**: chore: remove unused rayon dependency from lindhard-py
- **Issue #811** (closed): Remove unused rayon dependency from lindhard-py
- **Issue #818** (closed): IonTally::escaped's Face::Side comment is stale for [[target.solids]] targets
- **PR #805**: feat(input): CSG ion targets through TOML ([[target.solids]])
- **Issue #768** (closed): [Epic #25] TOML input for a laterally varying ion target built from CSG solids
- **PR #810**: docs: name all three synthetic SRIM coefficient fixtures in provenance record
- **Issue #775** (closed): Name the SRIM integration-test fixture in docs/data-provenance.md's SRIM section
- **PR #807**: docs: record the wasm session's crystal support and widen the changelog scope
- **Issue #781** (closed): CHANGELOG: record that the wasm session accepts [[crystal]] targets
- **PR #797**: refactor(wasm): remove the orphaned one-shot range calculator
- **Issue #789** (closed): Remove the orphaned one-shot WASM range calculator
- **PR #760**: refactor(electron): move the beam model out of transport.rs into electron::beam
- **Issue #753** (closed): Move the electron beam model out of electron/transport.rs into its own electron::beam module
- **PR #803**: refactor: hold DataFile in LoadedStoppingTable and LoadedSrimData
- **Issue #774** (closed): Fold the path/resolved_path/sha256 triple into a `file: DataFile` field
- **PR #783**: docs: repoint cstool inelastic_axis attribution at assemble.rs
- **Issue #765** (closed): THIRD_PARTY_LICENSES.md still points cstool's inelastic_axis attribution at the old file
- **PR #802**: docs: add #546 to the WORK_PLAN blocked-and-waiting table
- **Issue #786** (closed): WORK_PLAN.md: account for #546, open but listed only as done
- **PR #795**: refactor: share one hist_rows writer and one element-symbol lookup
- **Issue #788** (closed): Share the one histogram-CSV writer and the one element-symbol lookup
- **PR #796**: refactor(cli,py): share one thread-pool helper across front ends
- **Issue #787** (closed): Share one thread-pool helper across the CLI and Python crates
- **Issue #773** (closed): Finish the tests/common consolidation: 18 clusters of byte-identical test helpers remain
- **Issue #812** (closed): Remove unused rayon dependency from lindhard-py
- **Issue #813** (closed): Remove unused rayon dependency from lindhard-py
- **PR #804**: refactor: one adaptive step-size policy for the 1-D and 2-D dynamic runs
- **Issue #793** (closed): Share the adaptive step-size policy between the 1-D and 2-D dynamic runs: four rules written twice, and the 1-D/2-D equivalence #559 requires rests on them matching
- **PR #780**: refactor(electron): share one secondary-spawn tail and one Kieft-Bosch options value
- **Issue #764** (closed): Collapse the duplicated secondary-spawn tail in electron transport, and pass the Kieft-Bosch options as one value
- **PR #800**: refactor(tests): share the csg/mesh geometry helpers through tests/common
- **Issue #785** (closed): Share the 100 duplicated helper lines of tests/csg.rs and tests/mesh.rs via tests/common
- **PR #794**: refactor(electron): state the Eq. 3.145 step-transmission formula once
- **Issue #791** (closed): Call one helper for the step-transmission formula: Eq. 3.145 is written twice in electron::boundary and only the unused copy is tested
- **PR #776**: build: run the pinned clippy from package.json and guard the pin
- **Issue #763** (closed): Root package.json clippy scripts run floating stable, not the pinned CI gate toolchain

### 2026-11-14

- **PR #792**: refactor(tests): share 17 duplicated integration-test fixtures through common
- **PR #784**: refactor(validation): share the level-2 oracle scaffolding through validation/lib
- **Issue #778** (closed): Share the oracle-harness scaffolding the two level-2 runners duplicate (Oracle, NotConfigured, _git, _round, sha256)
- **PR #779**: feat(wasm): accept [[crystal]] targets in the simulation session
- **Issue #769** (closed): [Epic #28] Accept `[[crystal]]` targets in the WASM simulation session
- **PR #770**: refactor(cli): publish exposure outputs through the shared OutputSet
- **Issue #758** (closed): Collapse the duplicate output path in `lindhard exposure` into the shared OutputSet lifecycle
- **PR #759**: refactor(input): share one data-file loader and record the SRIM file's hash
- **Issue #752** (closed): Share one data-file loader across the input resolvers, and record the SRIM coefficient file's SHA-256 that is computed but never written
- **Issue #511** (closed): [Epic #22] Single-element Ar → Cu and Ar → Ni yields: store a Ni dataset and explain the 0.67 Cu ratio without tuning
- **PR #766**: docs: roadmap as of 2026-11-13
- **PR #772**: refactor(cli): build the summary target[] array in one shared place
- **Issue #761** (closed): Remove the duplicate `LayerOut` summary record in the CLI: share one with `output.rs`
- **PR #762**: refactor(electron): share one table/transport assembly with the benches
- **Issue #750** (closed): Consolidate electron table/transport assembly: the bench copy has drifted from lindhard-cli
- **PR #757**: test: move the shared crystal_si, beam and run-summary helpers into tests/common
- **Issue #751** (closed): Consolidate the duplicated crystal_si, beam and run-summary helpers across the crystal integration tests
- **PR #756**: fix(scripts): point root package.json checks at the real cargo commands
- **Issue #755** (closed): Remove the stub root package.json: four exit-0 placeholder checks and a dangling worktree-return path

### 2026-11-13

- **PR #754**: refactor(input): share the scattering table, tally binning and engine assembly via Resolved
- **Issue #747** (closed): Move the scattering-table and tally-binning assembly onto Resolved so the CLI and WASM front ends share it
- **PR #749**: refactor(inelastic): share the energy, Fermi and tolerance checks across the three models
- **Issue #745** (closed): Share the duplicated energy, Fermi-energy and tolerance checks across the three inelastic models
- **PR #746**: test: move the shared electron fixture helpers into tests/common
- **Issue #741** (closed): Share the duplicated synthetic scattering and band-structure helpers across the electron integration tests
- **PR #744**: refactor(plots): share one write-or-check driver between the two generator binaries
- **Issue #740** (closed): Share the write-or-check driver between the two lindhard-plots binaries
- **PR #743**: refactor(validation): share the level-3 dataset loader and provenance rules
- **Issue #742** (closed): Share the dataset loader and common provenance checks across the level-3 experiment scripts
- **PR #738**: refactor(geometry): share the ownership walk between mesh and CSG
- **Issue #735** (closed): Share the ownership walk between MeshGeometry and CsgGeometry (about 110 duplicated lines)
- **PR #737**: refactor(serde): share one beam_serde_module macro between the two exposure beams
- **Issue #733** (closed): Deduplicate the two exposure beam serde modules (beam_serde / exposure_beam)
- **PR #736**: test: require the four elastic reference fields and drop empty-fixture paths
- **Issue #734** (closed): Remove placeholder-fixture scaffolding and stale #93 markers from the elastic reference test
- **PR #731**: refactor(tests): call common::with_threads for the hand-built rayon pools
- **Issue #730** (closed): Use common::with_threads for the 48 hand-built rayon pools in lindhard/tests
- **Issue #33** (closed): Epic: Permissive stopping-power data library

### 2026-11-12

- **PR #724**: data: add Madsen 1953 proton stopping in Cu and Au from the paper's tables
- **Issue #483** (closed): [Epic #33] Seed measured stopping datasets from primary papers (first batch: H/He/B/P/As in Si, H/He in Cu and Au)
- **PR #721**: fix(sw): never store a redirected response in the offline cache
- **PR #720**: Bump Repo Skills 0.25.10 -> 0.26.1
- **PR #719**: feat(simulator): 3D trajectory view; fix the Setup column layout
- **PR #718**: feat(site): fold the range calculator into the simulator and run an example on load
- **PR #717**: refactor(exposure): share the electron transport beam profile and add rectangle
- **Issue #671** (closed): Decide: fold the range calculator into the simulator, and run the default case on page load?
- **Issue #608** (closed): Decide whether to collapse exposure::BeamProfile into transport::BeamProfile

### 2026-11-11

- **PR #716**: feat(site): restructure the landing page around a hero, trust rows and examples
- **PR #714**: feat(gallery): generate the quick-start figure from one wasm session
- **Issue #713** (closed): Landing hero: generate the quick-start figure (trajectories over depth profile) in gallery.py
- **Issue #665** (closed): Landing page: hero with a real figure, tools and physics as cards, a scannable trust section
- **PR #711**: test: cover the layer stack drawing at tilt 0 and with a long layer name
- **PR #710**: fix: reset hidden species on run start and make empty trajectory bounds 1:1
- **PR #706**: test: consolidate duplicated test helpers into tests/common
- **PR #705**: feat(simulator): trim plot axes, integer count ticks, species colours, radial plot, Rp marker
- **PR #704**: feat(simulator): readable trajectory cascades with axes, 1:1 scale and species toggles
- **PR #703**: test: assert stopping-residuals tables fit at 768 px
- **PR #700**: test: assert Setup's visible controls fit 1440x900, skipping closed details
- **PR #687**: feat(site): shared header, footer and design tokens across all site surfaces
- **PR #685**: feat(simulator): two-column desktop layout, single run bar, result tiles and plot grid
- **Issue #712** (closed): Simulator empty state: layer drawing may not span its row (flex-grow in metres)
- **Issue #708** (closed): Simulator trajectory view: reset hidden species per run; fix empty-segment lateralScale
- **Issue #699** (closed): Consolidate duplicated integration-test helpers into tests/common (with_threads, rel, simpson_log, close)
- **Issue #698** (closed): Simulator Setup: one-layer target ends 1333 px down at 1440x900; fit the 900 px viewport
- **Issue #696** (closed): docs: check stopping-residuals tables at 1440/768/390 px after #688
- **Issue #692** (closed): Simulator: "Add element" button throws ReferenceError; 1440 px single-screen layout not met
- **Issue #677** (closed): Simulator trajectory view: readable cascades, true aspect ratio, real axes
- **Issue #676** (closed): Simulator plots: axes that follow the data, integer count ticks, consistent species colours
- **Issue #667** (closed): Simulator: sharp, responsive canvases; axes that follow the data; a readable trajectory view
- **Issue #666** (closed): Simulator: one workspace on desktop, a single Run button, result tiles, and plots in a grid
- **Issue #664** (closed): One shared header, footer and visual system across the landing page, the book and the browser tools
- **PR #693**: fix: export el for the simulator's Add element button; add e2e tests
- **PR #701**: docs: regenerate screen_oxide gallery table and curve after ZBL constant change
- **PR #697**: docs: turn the exposure output-files table into a list and drop the last wide-table exception
- **Issue #695** (closed): Follow-on from PR #686: screen_oxide gallery numbers drift from the committed results
- **Issue #691** (closed): Simulator Setup: fix Add element ReferenceError; finish one-screen layout at 1440 px
- **Issue #663** (closed): Book: tables that need content changes to fit (output and input guides, stopping residuals, validity)
- **PR #690**: docs: reflow example band tables and shorten Pearson IV excerpt
- **PR #688**: docs: readable titles and summary table for the stopping-residuals page
- **PR #686**: docs(book): collapsed sidebar, readability stylesheet, dark-aware gallery figures
- **PR #683**: feat(simulator): size canvases from CSS box and pixel ratio, redraw on resize and theme change
- **Issue #675** (closed): Book: gallery and first-run code lines overflow the page
- **Issue #674** (closed): Simulator canvases: sharp at any pixel density, redraw on resize and theme change
- **Issue #673** (closed): Book: stopping-residuals page — shorter headers, summary table, readable headings
- **Issue #669** (closed): Book readability: collapsible sidebar with the user guide first, line length and heading rhythm, code blocks, gallery figures in dark mode
- **PR #689**: feat: compact simulator setup form with layer stack drawing
- **PR #684**: docs: turn long-prose book tables into lists and add header to coefficient tables
- **PR #682**: feat(wasm-calculator): fix dark mode, ticks, freeze, form and escaped-ion count
- **PR #681**: fix(wasm): label unfollowed-recoil energy and correct damage-plot note in quick mode
- **PR #680**: feat(book): style tables and display equations to fit their column
- **PR #679**: fix: link the shipped simulator from the landing page and fail the build if it is missing
- **Issue #672** (closed): Book: hand-written tables to definition lists (output, input, validity, potentials)
- **Issue #670** (closed): Simulator quick mode: the damage plot contradicts its note, and the energy partition reads as wrong
- **Issue #668** (closed): Simulator Setup: fields sized to their content, clearer layer controls, and a drawn layer stack
- **Issue #662** (closed): Book: tables do not fit their content, and equations pan the page sideways on a phone
- **Issue #661** (closed): Range calculator: unreadable in dark mode, and other small defects
- **Issue #660** (closed): Landing page says the trajectory simulator is "planned" although it is published
- **PR #617**: validation: attribute the pure-Cu sputter shortfall and compare engine Ni with stored sets
- **Issue #544** (closed): [Epic #22] Attribute the Ar → Cu 0.67 yield ratio and add the engine-Ni row, without tuning (split from #511, part 2)

### 2026-11-10

- **PR #657**: feat: add service worker for offline calculator use
- **PR #656**: fix(web): give Si and SiO2 presets an illustrative Si displacement energy
- **PR #655**: test(site): Playwright browser tests of the site, run in CI before and after publishing
- **PR #652**: feat: add stopping = "srim" model reading a cited coefficient file
- **PR #649**: feat: report electronic, lattice and recoil energy by depth
- **PR #648**: feat: tally NRT and Kinchin-Pease displacements by PKA depth
- **PR #647**: feat: weighted primary-energy spectrum for [beam]
- **PR #646**: feat: add ideal-gas material spec with a gas phase flag
- **PR #645**: docs: record that BCA transport does not sample straggling
- **Issue #654** (closed): Simulator: adding a Si, SiO2 or GaAs preset layer leaves the setup unrunnable until a displacement energy is typed
- **Issue #653** (closed): Simulator page does not work offline after its first load
- **Issue #641** (closed): [Epic #630] PKA-spectrum primaries (neutron-recoil style cascades)
- **Issue #640** (closed): [Epic #630] Quick-calculation mode: K-P/NRT damage without cascades (verify, expose)
- **Issue #639** (closed): [Epic #630] Ionization, phonon and energy-to-recoil depth profiles (verify, add missing)
- **Issue #636** (closed): [Epic #630] Gas targets: density from pressure and temperature, gas-phase flag
- **Issue #632** (closed): [Epic #630] `stopping = "srim"`: SRIM-book electronic stopping as a selectable model
- **PR #635**: docs: data is not licensed, code is; admit cited data from any source (#629)
- **Issue #629** (closed): Data policy: admit SRIM data (book and srim.org), including computed tables; rewrite the CLAUDE.md rule and README positioning
- **PR #627**: refactor: consolidate duplicated [f64; 3] helpers into a vec3 module
- **Issue #625** (closed): Simplify: consolidate duplicated 3-vector helpers (dot/cross/norm/normalize) into one module
- **PR #584**: feat: add per-layer dose, depth-dose and interface transmission tallies for electrons
- **Issue #547** (closed): Electron engine: dose to named buried layers, depth-dose near interfaces, and transmission through a stack
- **PR #624**: refactor: split ElectronInput::resolve_in into per-stage helpers
- **PR #623**: feat: direct Monte Carlo exposure mode compared with the PSF convolution
- **PR #621**: test: add density-free Al2O3 sum-rule integrals and gap rows
- **PR #585**: feat: add multi-shot exposure dose, iso-dose contours and lindhard exposure command
- **Issue #622** (closed): Simplify: split 630-line ElectronInput::resolve_in into per-stage helpers
- **Issue #618** (closed): Al2O3 optical ELF: sum rules and IMFP comparison
- **Issue #555** (closed): Direct Monte Carlo exposure of a small shot list, to check the PSF convolution on non-uniform targets
- **Issue #552** (closed): Sourced optical energy-loss functions and band parameters for more metals, nitrides, dielectrics and resists
- **Issue #551** (closed): Pattern exposure from the point-spread function: dose from a shot list, iso-dose contours, direct Monte Carlo check
- **PR #615**: feat: position-dependent PSF scan over voxel targets
- **PR #614**: feat: electron voxel damage map table and damage_export for electron runs
- **PR #612**: feat: report pure-Ni yield against stored Ar -> Ni sets
- **PR #611**: docs: record SiCOH and SiCN optical ELF as gaps
- **PR #610**: refactor: share Gaussian and disc beam offset helpers across transport and exposure
- **PR #609**: refactor: unify electron Face with geometry::Face via re-export
- **PR #607**: docs: record HfO2 optical ELF as a gap with routes tried
- **PR #604**: docs: record Si3N4 optical ELF as a gap with routes tried
- **PR #603**: test: per-species (He, Ne, Ga, Xe) 2-D dynamic profile runs
- **PR #601**: feat: versioned damage-export file with provenance header and NumPy round trip
- **PR #600**: docs: record SiO2 optical ELF as a gap with routes tried
- **PR #599**: docs: record full Al2O3 Table 9 second read against the scan
- **PR #596**: test: share synthetic table builder and bare-Si helper across electron tests
- **PR #595**: feat: lateral implant/damage profiles and film cut-through for the 2-D dynamic run
- **PR #593**: data: add measured Ar -> Ni sputter yields (IPPJ-AM-32 p. 103) with NIFS cross-check
- **PR #592**: docs: new fronts run alongside the 0.1.0 close-out; close-out step 2 done
- **PR #591**: fix: set empty species/defect fields in electron voxel_report
- **PR #586**: feat: split electron deposition into ionisation and lattice, add pairs and knock-on report
- **PR #579**: feat: electron beam landing point, lateral profile and divergence
- **PR #577**: data: add amorphous Al2O3 optical ELF (Hagemann 1975, Table 9)
- **Issue #602** (closed): Electron voxel damage map: input table and Python/CLI export
- **Issue #597** (closed): Regenerate the #465 Cu-Ni diagnostic now that Ar -> Ni sets are stored
- **Issue #572** (closed): [Epic #25] Position-dependent electron PSF report and buried-edge validation (part of #549)
- **Issue #568** (closed): Sourced optical ELFs: SiO2, Si3N4, SiCOH, SiCN, HfO2, Al2O3
- **Issue #549** (closed): Electron transport on 2-D/3-D voxel targets with a finite beam, and a position-dependent point-spread report
- **Issue #606** (closed): Collapse duplicate BeamProfile in tally::exposure into electron::transport::BeamProfile
- **Issue #605** (closed): Unify duplicate Face enum: electron::transport re-exports geometry::Face
- **Issue #598** (closed): data: second read of Al2O3 optical ELF rows above 20.5 eV against the DESY SR-74/7 scan
- **Issue #590** (closed): main does not compile: tally/electron.rs VoxelReport/VoxelRecord missing fields after #560/#570 merge
- **Issue #589** (closed): Consolidate duplicated synthetic-table and bare-Si helpers in electron tests
- **Issue #571** (closed): [Epic #25] Electron beam with a finite lateral profile, landing position and divergence (part of #549)
- **Issue #563** (closed): [Part of #553] Versioned damage-map export (ion and electron) with provenance header and Python round trip
- **Issue #558** (closed): [Part of #553] Electron runs: ionisation vs lattice energy, e-h pairs, and knock-on threshold report
- **Issue #553** (closed): Damage outputs: ionisation dose and knock-on threshold for electrons, per-species defect maps for ions, and a documented export
- **Issue #543** (closed): [Epic #22] Store Ar → Ni sputter-yield datasets from IPPJ-AM-32 (split from #511, part 1)
- **PR #583**: feat: add a 2-D dynamic run with finite beam, height-field surface and redeposition
- **PR #582**: feat: run electron transport on any Geometry with a per-voxel deposition tally
- **PR #581**: feat: per-element defect maps in the voxel tally, written by the CLI
- **PR #575**: docs: record TiN and TaN optical-data gaps in the provenance inventory
- **PR #573**: docs: record W, Ta, Ti, Co and Ru optical-data sources as gaps
- **Issue #588** (closed): CI flake: Wheel and CLI (linux-x86_64) fails pulling manylinux image from quay.io (504)
- **Issue #570** (closed): [Epic #25] Electron transport on any Geometry (voxel targets) with a 3-D energy-deposition tally (part of #549)
- **Issue #564** (closed): Sourced optical ELFs: TaN and TiN
- **Issue #560** (closed): [Part of #553] Ion runs: per-element vacancy, interstitial and replacement maps per voxel, written by the CLI
- **Issue #559** (closed): [Epic #22] Focused ion beams, part 1: 2-D dynamic voxel target with finite beam, local-angle yield and redeposition
- **Issue #556** (closed): Sourced optical ELFs: metals Co, Ru, W, Ta, Ti
- **Issue #10** (closed): Epic: M0, amorphous ion core, validated
- **PR #580**: feat: exposure statistics for small volumes via compound-Poisson tally
- **PR #578**: feat: tally stopped electrons and holes per layer and cell with an exact charge balance
- **PR #574**: docs: record HSQ as a sourced-ELF gap in the optical inventory
- **Issue #569** (closed): Sourced optical ELFs: PMMA and hydrogen silsesquioxane (HSQ)
- **Issue #550** (closed): Exposure statistics: distribution of energy deposited in a small volume by a finite number of electrons

### 2026-11-09

- **PR #542**: docs: record operator rulings on 0.1.0 scope and publishing
- **PR #539**: chore(deps): bump rizzma from 1.13.7 to 1.14.1 in the cargo-minor-patch group across 1 directory
- **Issue #536** (closed): Universal screening length: use the 0.8853 prefactor printed in the SRIM book's Eq. 2-73
- **PR #538**: fix: use the Thomas-Fermi constant for the universal screening length
- **PR #541**: docs: roadmap refresh — close out and release 0.1.0
- **PR #540**: docs: verify Molière constants and TRIM-chapter formulas against the SRIM book
- **PR #537**: docs: verify ZBL constants against the SRIM book, Ch. 2
- **PR #535**: docs: tidy SRIM book wording (follow-up to #534)

### 2026-11-08

- **PR #534**: docs: allow SRIM as a comparison reference, never as model input

### 2026-11-07

- **PR #527**: ci: report RustSec advisories weekly via a tracking issue
- **PR #533**: Bump Repo Skills 0.25.1 -> 0.25.10

### 2026-11-06

- **Issue #531** (closed): Consolidate copy-pasted Si/SiO2 Material test fixtures into tests/common
- **PR #532**: test: share Si and SiO2 material fixtures via tests/common
- **Issue #529** (closed): Dedupe the Si-Si ZBL ScatteringTable test helper copied across 15 integration tests
- **PR #530**: test: share Si-Si ZBL table helper across integration tests
- **Issue #192** (closed): Test: malformed and hostile input values must error, never panic or hang
- **PR #528**: test(input): add subprocess-contained malformed-input corpus; cap elastic grid size
- **Issue #157** (closed): Auditor Capability Request: Rust and Python toolchains unavailable on auditor host
- **Issue #193** (closed): Auditor process proposal: check current main for conflicts before review handoff
- **Issue #525** (closed): Add the H and He water/polystyrene compound points to the stopping residual report
- **PR #526**: feat(validation): add water and polystyrene compound points to the stopping residual report

### 2026-11-02

- **Issue #522** (closed): lindhard.org: public demo site (landing, in-browser WASM calculator, gallery, validation) on Cloudflare Pages
- **PR #523**: feat(site): Cloudflare Pages build script, CI job and validation/status/about pages
- **PR #524**: chore(deps): bump sha2 from 0.11.0 to 0.11.1 in the cargo-minor-patch group across 1 directory

### 2026-11-01

- **PR #519**: feat: add live distribution plots and CSV/JSON/PNG exports to the simulator Run view
- **PR #521**: Bump Repo Skills 0.24.7 -> 0.25.1

### 2026-10-31

- **Issue #512** (closed): [Epic #22] Run the Sb-in-Si high-fluence profile comparison against the stored Titze et al. SIMS data (criterion b)
- **PR #520**: validation: compare the fluence-dependent engine with the Sb-in-Si implant profile
- **Issue #513** (closed): [Epic #12] Step 22: impact-parameter-dependent electronic stopping (Oen–Robinson local term), calibrated per ion/crystal from primary sources
- **PR #517**: test: record channeled vs random electronic loss for B in Si
- **Issue #514** (closed): [Epic #12] Step 23: amorphous overlayers (native / screen oxide) over a crystalline substrate with exact interface handling
- **PR #518**: test: check crystal interface identity and per-layer bookkeeping in mixed targets
- **PR #510**: feat: add live counters, trajectory view and ion cap to the simulator Run view
- **PR #506**: feat(wasm): simulator page with layered-target setup, TOML round-trip and worker run

### 2026-10-30

- **Issue #498** (closed): [Epic #33] Digitize compound-target stopping plots (water, polystyrene, hydrocarbons, polymers)
- **PR #508**: data(stopping): count-check report and hand check for the srim.org compound figures
- **Issue #496** (closed): [Epic #33] Digitize per-pair stopping plots for Li and heavier ions
- **PR #509**: data(stopping): per-plot count check for the Li per-pair plots
- **Issue #495** (closed): [Epic #33] Digitize measured projected-range plots (B, P, As in Si; He in air)
- **PR #507**: data(ranges): count-check report and hand check for the srim.org range figures

## 2026-10-07

- `lindhard-py` (#29): Python bindings with pyo3 and maturin. The classes
  wrap the library's own input structs (`lindhard::input`), so the TOML schema
  has one definition and `Run.from_toml()` / `Run.to_toml()` round-trip with
  the CLI. To make results identical by construction, `lindhard-cli` gained a
  library target (`sim::simulate`, the tally and the summary/CSV writers) that
  both the binary and the bindings call. `Run.run()` releases the GIL. The
  `numpy` crate is BSD-2-Clause and `target-lexicon` (a pyo3 build
  dependency) is Apache-2.0 WITH LLVM-exception; both are added to the
  `deny.toml` allow list.

## 2026-10-04

- Project started: a clean-room, MIT-licensed Rust engine for ion
  implantation and low-energy electron transport. The repo stays private until
  M0. The starting survey is in `docs/prior-art.md`.
- Milestone order: M0 amorphous ion core → M1 electron engine → M2
  crystalline implant → M3 reach (operator may reorder).
- Made public the same day (operator), ahead of the original "after M0"
  plan: private-repo Actions minutes were blocked by the org's billing
  limit, and public repos run standard runners free. A leak-pattern scan of
  the tree, the full history and the issues was clean before the flip. CI now
  runs on Linux x86-64, Linux arm64 and macOS, as fasterhenry's does.
