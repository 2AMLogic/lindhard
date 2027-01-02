# Changelog

All notable user-visible changes to this workspace's crates are recorded here.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and
the crates use [Semantic Versioning](https://semver.org/) (`lindhard` and
`lindhard-cli` share one version).

## [Unreleased]

### Deprecated

- `lindhard_cli::output::export_csv` is deprecated; it still works and will be removed in a later breaking release. To migrate, pass the same five arguments to `lindhard_cli::output::prepare_export`, then call `report.to_export_csv(&provenance)` on the returned pair; the text is byte-identical (#1074).

### Fixed

- A flight in a `[[target.solids]]` target that starts on the surface of its own region and heads out of it now leaves that region at once, as in a voxel grid. Before, when that region was listed before its neighbour, or the neighbour was vacuum, the particle stayed in it and could stop outside the target. This matters for a run whose beam enters exactly on an edge or a corner between two solids. A beam leaving through the side of a film counts as a lateral exit unless a surface barrier reflects it. Where patterns touch at a corner, the geometry chooses a normal that sends a reflected beam back into the solid so it can travel past the corner (#434).
- The ion `summary.json` energy budget now includes the side escapes: `results.energy_budget_ev_per_ion.lateral`, the energy in eV carried out of side faces by primaries and recoils, divided by all primary histories. It is zero for a layer stack, so the listed terms add up to `incident` for every target; before, a `[[target.solids]]`, `[target.voxels]` or `[[target.meshes]]` run fell short by that energy. Python's `RunResult.summary()` and `summary_json()` have the same field. The console line of `lindhard run` and the `repr` of `RunResult` count the lateral primaries (#1121).
- The lateral and radial results of stopped ions are measured from the axis through the point where primaries start, as documented, not from `y = z = 0`. This changes `results.range.lateral_y`, `lateral_z`, `radial`, `lateral_profile.csv` and the `export-srim` lateral and radial ranges for a target or run whose entry point is off that axis (an off-centre `[[target.solids]]` scene, a voxel grid or mesh, `Bca::with_entry_point`); layer-stack results are unchanged. `ions.csv` and the voxel tally stay in geometry coordinates. The axis is recorded in `summary.json` as `results.range.beam_axis_nm`; `export-srim` leaves the lateral and radial values out for an older run of a target that is not a layer stack. **Breaking for library callers**: `RangeReport` has a new field, `beam_axis`. `BcaTally` has a new method, `primary_start`, with an empty default; a tally that wraps another must forward it (#1117).

### Added

- `lindhard import-layout LAYOUT --stack STACK --region L,B,R,T --base RUN --out INPUT` builds a `[[target.solids]]` target from a window of a GDSII or OASIS layout and a process stack (films front to back, each a blanket or patterned by one `(layer, datatype)` with a `mask` or `etch` rule and an optional `fill`), and writes it with a base run description as one input file. The layout is read by `klayout-tools` (`klt polygons`, release pinned in `tools/klayout-tools.pin`, now 0.10.15), never by lindhard. The importer rejects any other tool release, an unsupported `schema_version`, a truncated export, an unmapped layer, an invalid stack, a shifted beam entry point or an electron point beam that lands in vacuum before publishing the input ([`docs/cli.md`](docs/cli.md), the book's "Layout cross-section import" page, example in `examples/layout/`) (#434).
- `ElectronTally::photon_collision` reports the incident state at each bremsstrahlung photon interaction. The finite-detector validation example uses it to score scattering into the measured aperture for Al and Ti (#566).
- Validation (part of issue #566): a point-detector score of the bremsstrahlung toward the measuring detector (example `brems_point_detector`, `bremsstrahlung.py --run --detector`). With `elwert-born` the Al point yields are 0.76 to 0.97 of the measurement; their range quantifies sensitivity along the central ray.
- `PhotonOutcome::Escaped` gains `uncollided`, true when the photon left without any interaction. **Breaking for library callers** that construct the variant or match it without `..`. Outputs are unchanged.
- `[electron.tally.photon] azimuth_bins` (library: `PhotonSpectrumConfig::azimuth`; part of issue #566): opt-in bins of the exit azimuth that split the joint polar-energy spectrum of the bremsstrahlung photons, adding `azimuth_deg` to its rows; without it the output is unchanged. **Breaking for library callers**: `PhotonSpectrumConfig`, `PhotonSpectrumSpec` and `PhotonSpectrumBin` gain a field. `bremsstrahlung.py --run --sector` uses it for the Al yields toward the detector.
- `[electron.bremsstrahlung] coulomb_correction = "elwert"` (library: `KramersBrems::with_elwert`, `energy_cross_section_at`; part of issue #566): an opt-in Elwert factor on the Born spectrum, run metadata `elwert-born`. For Al at 5 to 25 keV the simulated ring-average yields are 0.88 to 0.97 of the single-detector measurement (0.46 to 0.61 with the default Born spectrum). The ring averages over all azimuths. Default outputs are unchanged. `BremsSpec` gains the `coulomb_correction` field, so struct literals need it ([`docs/validation.md`](docs/validation.md)).
- Bremsstrahlung channel of the electron engine (opt-in; part of issue #566): `[electron.bremsstrahlung]` with `cutoff_ev` (default 1000 eV, the lowest energy of the photon table) generates photons as a competing event of the electron's free flight from the Kramers spectrum (nonrelativistic Born approximation, unscreened nucleus; `lindhard::photon::KramersBrems`), takes each photon's energy from the electron and follows the photon with `lindhard::photon`'s transport. `Transport::with_bremsstrahlung` in the library; `ElectronTally::bremsstrahlung` hook; `ElectronReport::photons` (`PhotonEmission`: photons generated, energy radiated, photon-borne deposits per layer and by channel, spectrum by face) and `ElectronEnergyBudget::bremsstrahlung_ev`; `[electron.tally.photon]` and `electron_photon_spectra.csv`. Off by default: every existing output is unchanged, and bit-identical across thread counts with it on. Validation: the Kramers energy integral is 0.80 to 1.51 of the NIST ESTAR radiative stopping power (C to Pb, 10 to 50 keV; a consistency check, not a validation); the Al comparison with An et al. (2018) used 10 million histories at each of five beam energies from 5 to 25 keV. The simulated ring-average yield is 0.46 to 0.61 of the single-detector measured energy per steradian, below the 0.75 numerical lower bound for reproduction (`docs/validation.md`). The dataset of that measurement (Al, Ti, Zr, Mo, W; its aluminium windows leave out 7 to 9 keV, an instrumental line) is committed with its provenance; the finite-aperture comparison above adds Ti.
- `[target.voxels]` and `[[target.meshes]]`: ion and electron inputs can describe a voxel grid (up to 10 000 voxels, vacuum or periodic lateral faces, a material palette with a flat `cells` array and box fills) or closed STL/OBJ triangle meshes (with an explicit `unit_nm`; each file's SHA-256 is recorded in `physics.mesh_files`). `lindhard check`/`run`, Python's `from_toml_file` and the WebAssembly `Simulation` and `ElectronSimulation` accept both; in WebAssembly, mesh files are registered with `setDataFile`. A voxel target's `damage_export.csv` has `mass_kg`. **Breaking for library callers**: `Target` and `assemble::Engine` have `Voxels` and `Mesh` variants, `TargetSpec` has `voxels` and `meshes` fields, and `Resolved` and `ResolvedElectron` have `mesh_files` (#1114).
- Python exposes `lindhard stopping-table` through `StoppingTable`. Results include NumPy stopping and CSDA range columns for each ion and target, a summary dict, and the CLI's CSV and JSON files via `write(out_dir)` (#1110).
- WebAssembly callers can run electron TOML with `ElectronSimulation`, supply optical and binding data from memory, step a seeded beam in 16-history chunks, and read cumulative tallies, PSF fits and bounded primary and secondary trajectories (#1109).
- WebAssembly: a `DynamicSimulation` session runs `[dynamic]` inputs one fluence step at a time and returns the columns of `dynamic_steps.csv` and `dynamic_composition.csv` as JSON. The setup of a dynamic run moved from `lindhard-cli` into the library (`ion::dynamic::{DynamicSetup, StepSeries, StepRow, SlabRow, dynamic_steps_table, dynamic_composition_table}`, `DynamicRun::new_owned`), shared with the command line and Python; their output is unchanged. `Simulation`'s error for a `[dynamic]` input now names the new session (#1080).
- Python: `ElectronRunResult.write(dir)` writes the files of `lindhard run`; new accessors `psf`, `charge_cartesian`, `charge_cylindrical` and `exposure_histogram`; `ElectronRun.run(table_cache=DIR)` reuses built cross-section tables, keyed on the compiled extension module. Library: `PsfModel::tag()`, `publish::publish_electron` and `table_cache::BuildId::of_file` (#1079).
- Python: a `Crystal` class for the `[[crystal]]` table, and a `crystal` argument and property on `Run`, so a crystalline-target run (a tilt or wafer-rotation scan, say) no longer has to start from TOML text. Example: `examples/python/crystal_tilt_scan.py` (#1081).
- The fourth fate of a primary, `lateral`, is recorded: `ions.csv` `fate` and Python's `lindhard.FATE_NAMES` (4 entries: `stopped`, `backscattered`, `transmitted`, `lateral`) include `lateral`, a primary that leaves a `[[target.solids]]` target through a side face. It has been written since 0.0.1, but no release note named it. `docs/cli.md` lists it with the state its row holds, and a CLI test pins it on the masked example narrowed to ±5 nm in `y` and `z` (#121).

### Changed

- **Breaking for library callers** (the bremsstrahlung channel): `PhotonTransportError::EnergyOutOfRange` gains `min_ev` and `max_ev`; `ElectronReport`, `ElectronEnergyBudget`, `ElectronTallyConfig`, `RunMetadata`, `SummaryTally`, `ElectronSpec`, `ElectronTallySpec` and `ResolvedElectron` gain fields, so struct literals and exhaustive patterns need them; `ElectronAssemblyError` and `ElectronTallyError` gain variants.

## [0.1.0] - 2026-12-24

### Changed

- **Breaking for library callers**: `BcaTally::lattice` takes the generation of the particle whose collision left the energy in the lattice, after the kind and the energy (0 for the beam particle, the displacing particle's generation for the binding energy of a recoil). Every implementor of the public trait adds the parameter; the energy budget and every histogram of the built-in tallies are unchanged (#1048).

### Added

- The cascade defects of an ion run per target element, and the primary knock-on atoms by depth: `damage_by_element_profile.csv`, listed under `files` in `summary.json`, holds on the depth grid a column group per target element (`displacements_<i>_<El>`, `vacancies_<i>_<El>`, `interstitials_<i>_<El>`, `replacements_<i>_<El>`, with the species index of `results.escapes.species`) and `primary_knock_ons`, with their per-ion-per-nm densities and an underflow and an overflow row; summed over the elements, each defect is the matching column of `damage_profile.csv`, and the knock-ons over all rows are `results.damage.nrt.pka_count`. A replacement is attributed to the element of the atom whose site was filled, as in the voxel tally. `DamageReport::by_element` holds `Some(ElementDamageReport)` for new runs and reads as `None` for older saved reports. Python's `RunResult.damage_by_element` and `RunResult.primary_knock_ons` expose the same histograms. The tally is always on: no input key, and every file a run wrote before is unchanged (#1047).
- `lindhard export-srim` writes `VACANCY.txt` in the layout of Table 9-16 (p. 9-30): the primary knock-ons of the beam and one vacancy column per target element per ion per Å, one row per depth bin, with the run's per-ion totals in the header. It comes from `damage_by_element_profile.csv`; a run made before that file existed lists none in its summary, and the file is left out and named (#1047).
- The energy profiles of an ion run split by who lost the energy: `energy_split_profile.csv`, listed under `files` in `summary.json`, holds the electronic loss and the lattice energy of `energy_profile.csv` each in a column for the beam particles (`*_by_ions_ev`) and one for the recoils (`*_by_recoils_ev`), on the same depth grid and layout; in every row, with the underflow and overflow, the two parts add up to the all-particle column up to floating-point rounding. `EnergyProfileReport::split` holds `Some(EnergySplitReport)` for new runs and reads as `None` for older saved reports. Python's `RunResult.energy_split` exposes the four histograms. The split is always on: no input key, and every file a run wrote before is unchanged (#1048).
- `[[target.solids]]` in an electron run: an `[electron]` input may describe a laterally varying target as CSG solids (cuboid, cylinder and half-space under union, intersection and difference), with the schema, the priority order and the beam-entry rule of the ion input and the same resolver. The scene runs through `Transport::on_geometry`, so with solids `electron.transport.boundary` must be `"transparent"` (the surface barrier needs the face normal of a layer stack; any other choice is refused at `check`, naming `electron.transport.boundary`) and `[electron.tally.dose]` is refused naming its key (dose is per layer of a stack); `[[target.solids]]` together with `[[target.layers]]` or `target.substrate` is refused naming `target.solids`, where before the solids were dropped without a message and the run went on the stack alone. `lindhard check` prints the solids, `lindhard run` names the regions where a stack has layers (`physics.target`, the per-region reports), and side escapes are in the energy budget. `lindhard exposure --direct` and the Python `exposure_direct` take such a target, which the convolution of a laterally uniform film cannot describe. **Breaking for library callers**: `ResolvedElectron::stack` is `ResolvedElectron::target` (a `Target`, a stack or a CSG scene; `ResolvedElectron::stack()` returns the stack when the target is one), and `input::electron::assemble::transport` returns `assemble::Engine`, the `Transport` on either target (`run`, `run_beam`, `tally`, `geometry`). Code constructing `ElectronState` or geometry `Exit` literals must supply the event's `region` or departing `from_region`, respectively. Each primary's energy must exceed the stopping threshold of the material it lands in, including in direct exposure. Solids reject the compound-Poisson exposure tally, which assumes a laterally uniform target. New example `examples/electron/e_10keV_si_masked.toml`; a one-cuboid electron target follows the equivalent layer stack history for history at the same seed (#1049).
- `lindhard import-trim TRIM.IN` converts a TRIM batch input to validated lindhard TOML and reports unmapped fields with their source lines (#642).
- `lindhard export-srim RUN_DIR`: SRIM-style text files reshaped from a completed ion run's own output directory, in the layout that chapter 9 of the SRIM book describes (`docs/srim-export-format.md`): `RANGE.TXT`, the ion range distribution with the range statistics, and with `tally.per_ion = true` the lateral spread by depth in `LATERAL.txt` and the kinetics files `BACKSCAT.txt` and `TRANSMIT.txt`. `IONIZ.txt`, the ionization by depth in the layout of Table 9-14, is written from `energy_split_profile.csv` (a run made before that file existed leaves it out and names it). A quantity the run does not hold is left out and named in one note, never zero-filled, so `PHONON.txt` and `SPUTTER.txt` are not written today: the lattice energy of a run is not the chapter's phonon energy (`docs/srim-export-format.md`). Nothing is simulated: the export is a function of the run directory alone and byte-identical at any thread count (#643).
- `lindhard::photon`: photon transport through any `Geometry` (layered `Stack` or `VoxelGrid`) with photoelectric absorption, incoherent and coherent scattering, from the committed table (`PhotonTable::standard()`, Z=1..92, 1 keV to 1 MeV: cross sections generated from NIST XCOM output, the form factor and scattering function used for the scattering angle from EPDL2017; sources and terms in `docs/data-provenance.md`), and `tally::PhotonTally` with photon-borne energy per region, escape by face and an energy-balance check. Photoelectrons are deposited locally. Library-only and opt-in: no input key, and every existing output is unchanged (#562).

## [0.0.1] - 2026-11-19

First release, published to crates.io as `lindhard` and `lindhard-cli`.

The entries for `stopping-table` (#637), `stopping = "srim"` (#632), `gas` (#636), `nrt_profile.csv` (#640) and `[beam] spectrum` (#641), and the breaking `BeamSpec.energy_ev` change, were added after the release to complete the record.

### Changed

- **Breaking: damage export format version 2** (`docs/damage-export-format.md`). The banner is now the neutral `# damage export v2`, `format_version` is 2, and a new `producer` header key names the writing program (`lindhard`). The fixed `units` key is gone (per-column units are in the document) and a `mass_kg` column (target mass in each occupied voxel, kg; empty when unavailable, as for a mesh or CSG target) follows `deposited_ev`. All other keys and column names are unchanged. `VoxelReport::read_export_csv`, `lindhard.read_damage_export` and the CLI refuse a version 1 file or any unknown version with an unsupported-version error; regenerate old files with `lindhard run`. `ExportProvenance` gains a `producer` field, `output::export_csv` takes the report and geometry, and the Python dict gains `mass_kg` and `provenance["producer"]`. The standalone `voxel_tally.csv` and VTK schemas are unchanged.
- **Breaking for library callers**: `BeamSpec.energy_ev` is now `Option<f64>`. With `[beam]` `spectrum` a primary takes its energy from a weighted list of lines, so the field carries the incident energy only without a spectrum; exactly one of `energy_ev` and `spectrum` is given (#641).

### Added

- `lindhard stopping-table input.toml --out dir/`: electronic, nuclear and total stopping and the CSDA range of ions in targets on an energy grid (a list or a generated log or linear grid), as `stopping_table.csv` and `stopping_table.json`, with every ion of `[[ions]]` combined with every target of `targets`. No transport is run and a rerun is byte-identical; `physics.stopping`, `[stopping]` tables and `[materials]` mean here what they mean in `run`. The range column (`csda_range`, the mean path length of continuous slowing down, not the projected range) is written by default (#637).
- The simulator page gains crystal controls: a setup can transport chosen stack layers on a cubic lattice (Si, Ge, GaAs, 3C-SiC) with the surface normal (hkl), the in-plane reference [uvw], the wafer rotation, an optional lattice temperature, and the beam azimuth as the twist; the page now emits and loads `[[crystal]]`/`[crystal.thermal]` and `beam.azimuth_deg`, refuses orientations the engine would reject (zone law, zero triples, bad layer indices), keeps `p_max_nm`/`q_max_nm`/`search_length_nm` rejected by name, and documents that a crystal run costs about 17 times more per ion on WASM (#782).
- Opt-in electronic energy-loss straggling in ion BCA transport: `[physics] straggling = "none" | "bohr" | "bohr-relativistic"` (default `"none"`, results unchanged) draws the fluctuation of the nonlocal electronic loss once per accumulated path segment — each flight still loses its mean, and the segment closes (one deviation drawn, clamped to `[-mu_acc, E]`, applied on the closing flight) when its accumulated mean loss reaches 4 of its accumulated standard deviations, or the particle stops, escapes or reflects. Bohr's variance is linear in path length, so the segment's variance is exactly the Bohr variance of its path, and at the closing criterion the Gaussian sits far enough above zero (`Phi(-4) ~ 3.2e-5` truncation probability) that the clamp is essentially inactive and the mean loss unbiased; sampling per free flight instead had left-censored the short-flight Gaussians (the constant free path, crystal lattice flights) into a mean electronic loss measured 2.5-3.7x too high with a transmitted variance of about 0.42 of the Bohr value, and that bias is what the segment cadence removes. The draw comes from the history's own stream (deterministic at any thread count); `lindhard check` warns about beam energies below Bohr's `v >> v0 Z1^(2/3)` validity floor, where the Bohr variance itself is an overestimate. See the `ion::stopping::straggling` module docs and `lindhard/tests/straggling.rs`, which pins the Bohr transmitted-energy variance with the constant free path, the unbiased mean loss in amorphous C, amorphous Si and a crystal Si foil (both variants), energy conservation across layer boundaries and at history-end segment closes, and thread-count determinism.
- CSG targets through TOML: `[[target.solids]]` describes a laterally varying ion target as constructive solid geometry — solids of `cuboid`, `cylinder` and `half_space` shapes (combinable with `union`, `intersection` and `difference`), each with a material, in nm. Listing order is priority order (the first listed solid owns an overlap), so a mask listed before a substrate cuts into it; `lindhard check` prints the solids, and `lindhard run` writes the usual outputs (side escapes count in the energy budget but not in `escape_spectra.csv`). Not combinable with `[[target.layers]]`, `target.substrate`, `[[crystal]]` or `[dynamic]` (#768).
- `lindhard-wasm`: the `Simulation` session accepts `[[crystal]]` targets and applies every assignment, so an in-browser run transports the lattice — channeling under the beam's tilt and twist — and gives the same report as the CLI for the same input. A crystal run cut into steps is still byte-identical, and `[dynamic]` composition is still rejected (#769).
- The exposure tally takes the electron beam profile type, so `[electron.tally.exposure]` gains `beam = { model = "rectangle", width_y_nm, width_z_nm }`; the `model = "disc"` spelling is accepted beside the historical `kind = "uniform-disc"`, and exposure outputs and landing-offset draws are unchanged (#608).
- Energy by depth for ion runs: `energy_profile.csv`, `IonReport::energy` (`EnergyProfileReport`, built on the new `WeightedHistogram`) and the Python `RunResult.energy_profile` give the electronic loss, the lattice energy and the energy transferred to primary recoils on the depth grid; each sums to the matching energy-budget total (#639).
- `physics.stopping = "srim"`: SRIM-data-sourced stopping, the published five-coefficient fit evaluated with coefficients read from the file named by `stopping.srim_data` (format `lindhard-srim-coefficients/1`, one `[[row]]` per (ion, target element) pair, each with a non-blank `citation`). A pair with no row, or an energy outside the row's `e_min_kev_per_u..e_max_kev_per_u`, is an error, never an extrapolation, and `summary.json` has `physics.srim_data` with the file's `path`, `resolved_path` and `sha256`, so a result identifies the exact coefficients it was produced from. `srim_data` is required with, and only with, this choice, and no coefficient data is in the crate (the full data belongs to issue #633); until then supply a file. User `tables` still take precedence for the pairs they declare, and agreement with SRIM is consistency, not independent validation. The default is unchanged (`"lindhard-scharff"`) and `physics.srim_data` is absent without the choice (#632).
- Ideal-gas materials: a material may give `gas` with `pressure_pa`, `temperature_k` and an optional `molar_mass_g_mol` in place of `density_g_cm3`, in both the ion and the electron input. The mass density is the ideal-gas value `rho = P M / (N_A k_B T)`; give `molar_mass_g_mol` (the mass of a molecule) for anything but a monatomic gas, as it defaults to the mean atomic weight. `gas` together with `density_g_cm3` is an error, as is a non-finite or non-positive pressure, temperature or molar mass. The material reports `Phase::Gas` (`Material::phase()`), which the stopping model can read; nothing in the stopping model changes yet. A material without `gas` is unchanged (#636).
- `[beam]` `spectrum`: a weighted list of primary energies (a recoil/PKA spectrum) as an alternative to `energy_ev`, for a cascade started from a recoil rather than from a mono-energetic beam. Each `[[beam.spectrum]]` line has an `energy_ev` and a `weight`, normalised over the list, and each history picks its line with one uniform draw from a copy of its own random stream, so the choice does not depend on the thread count and no other draw of the history moves; a one-line spectrum is bit-identical to the same run with `energy_ev`. Give exactly one of `energy_ev` and `spectrum`; static ion runs only (an error with a `[dynamic]` target, and `[electron]` runs have no such key). The summary's `physics.beam_spectrum` records the lines with normalised weights. Without the key nothing changes (#641).
- `nrt_profile.csv`: the NRT and Kinchin-Pease displacement model estimates by depth of the primary knock-on atom, on the depth grid. They are the per-PKA terms of `results.damage.nrt`, placed at the PKA depth (no cascade spread), separate from the event counts of `damage_profile.csv`, and their column sums over all rows equal `results.damage.nrt.nrt_displacements` and `kinchin_pease_displacements`; the library exposes `DamageReport::nrt_histogram` and `DamageReport::kinchin_pease_histogram`. Written with the other CSVs of an ion run and listed under `files` in `summary.json` (#640).
- 2-D dynamic run: lateral implanted-species and displacement-damage profiles on a `VoxelTallyGrid` at chosen fluences (`DynamicRun2d::with_profiles`, `ProfileSnapshot` CSV export), a film cut-through run mode (`run_until_cut_through`) that reports the fluence bracket and the damage left in the substrate, and `compare_profile` for comparing a milled profile with published points (RMS depth difference, tolerance, per-point discrepancies). No published trench cross-section is committed yet (#561).
- `lindhard exposure`, `lindhard::exposure`, `lindhard::contour` and the Python
  functions `exposure_dose`, `exposure_dose_grid`, `area_dose` and `iso_contours`:
  the dose of a multi-shot exposure from a fitted Gaussian-sum point-spread
  function (analytic, with beam blur and shaped spots), iso-dose contours and
  the area and centroid of each exposed feature (#551).
- A versioned **damage export** file (`docs/damage-export-format.md`): the voxel
  map of either engine with a provenance header (engine, version, seed,
  input hash, units). `lindhard run` writes `damage_export.csv` for ion runs
  with `[tally.voxel]`; the library has `VoxelReport::write_export_csv` /
  `read_export_csv`; Python has `RunResult.damage_export()` and
  `lindhard.read_damage_export()`, returning NumPy arrays that equal the run's
  bit for bit.
- Electron runs report the deposited energy split into **ionisation** and
  **lattice** channels, per layer and per cell of both deposition grids
  (`ionisation + lattice = deposited_ev`; the residual of sub-cutoff electrons
  is placed in ionisation by convention), electron-hole pairs per primary from a
  per-material `e_pair` input that must carry a citation (no default), and a
  knock-on report per layer and element (`T_max`, `E_d`, whether the beam can
  displace the atom, and the threshold beam energy; elements without `E_d` show
  "not set"). New `results.damage` in `electron_summary.json`, new
  `ionisation_ev` and `lattice_ev` columns at the end of the two electron
  deposition CSVs, and `lindhard::electron::knock_on` (#558, part of #553).
- Per-element vacancy, interstitial and replacement maps: `VoxelTally::with_species`
  adds per-species defect counts to every voxel (same replacement rule as the 1D
  cascade tally, equal to its totals exactly), voxel CSV/VTK format v2 carries them
  (v1 files still read), and the CLI writes `voxel_tally.csv` and `voxel_tally.vtk`
  for a `[tally.voxel]` table (#560, part of #553).
- Electron runs: `[electron.tally.exposure]` gives the distribution of the energy a
  small volume (cylinder or box, with a lateral offset) receives from a finite number of
  electrons. The per-electron deposit histogram (with the exact mass at zero) goes
  to `electron_exposure_histogram.csv`; `results.deposition.exposure` in `summary.json`
  holds `E[X]`, `E[X^2]` with standard errors and, for a Poisson mean number of
  electrons `lambda` and a point, Gaussian or uniform-disc beam, the compound-Poisson
  mean, variance, quantiles and `P(S < a)`, `P(S > b)` with a binning bracket, for each
  volume (a neighbour is another volume). `ElectronTallyConfig` gains `exposure` and
  is no longer `Copy`. (#550)
- `lindhard-wasm`: the simulator's Run view gains live distribution plots (ion
  range with the Pearson IV overlay, lateral and radial, damage versus depth,
  escapes by species with energy and polar-angle spectra), CSV per plot, the full
  report as JSON, the trajectory view as PNG, and the statistical-error, models
  and validation caveats (part of #469, child 2 of #467).
- `lindhard-wasm`: the simulator's Run view gains live counters (straggle,
  backscatter, transmission, sputter yield, vacancies per ion, energy partition),
  a trajectory view (side and end-on, layers shaded, species and generation with
  non-colour cues) and an interactive cap of 100 000 ions (part of #469, child 2
  of #467).
- `lindhard-wasm`: the simulator page (`simulator.html`), first slice: a Setup
  view (ion, layered target with compositions, densities and energies,
  calculation mode, physics choices), a live lindhard TOML input file with
  Download and Load, and a minimal Run view driven by a Web Worker. A page-
  generated input is checked to give the same report under the CLI driver
  (part of #469, child 2 of #467).
- `lindhard-wasm`: a steppable `Simulation` session (`new`, `step`, `done`,
  `report_json`, `take_trajectories_json`, `warnings`) and `elements_json()`,
  exposing compound and multi-layer targets, the full ion report and recorded
  trajectories to a Web Worker. A run cut into steps gives byte-identical
  results; the WASM build is checked against a native golden record in CI,
  which also logs the module size (#479, part of #467).
- `lindhard run`: an optional `[electron.materials.<name>.inner_shells]` table
  (`subshells` of K, L1, L2, L3, and an optional `binding` file) adds
  hydrogenic inner-shell ionisation channels (`penn-single-pole` only) to every
  layer of that material. Without `binding` the embedded EADL2017 table is
  used; a table without a provenance, or without an element or subshell the
  material needs, is refused. The summary records the table (path, SHA-256,
  provenance, or the embedded one) and the channel model. A run without the
  table is unchanged (#156).
- `lindhard-wasm`: a WebAssembly build of the ion engine and a static
  range-calculator page (species, energy and target in; `Rp`, `ΔRp` and a depth
  profile out), published with the book. CI builds it on every pull request
  that touches the library or the new crate and compares it with the native
  build for the same seed (#432).
- A generated page in the book, `models/stopping-residuals.md`, with the
  per-system residuals of the electronic-stopping models against every
  committed measured dataset (points, mean and rms residual, relative rms,
  energy span, citations, skipped points) and, for single-element systems,
  the held-out residuals of a fitted per-pair correction beside the
  uncorrected ones. Regenerate with
  `cargo run -p lindhard-plots --bin lindhard-stopping-report`; CI runs it
  with `--check` in the job that checks the figures (#431).
- Cu–Ni comparison of the fluence-dependent engine with measurement (#448,
  part of #22): Ho et al. (1976) row `t2-r4` and the 22 Betz (1980) markers,
  both relaxation conventions, `validation/experiments/cuni_dynamic.py` with
  committed results and a reduced-statistics CI test. The engine is outside the
  fixed tolerances (20 % surface fraction, 30 % total yield) and the section in
  `docs/validation.md` says so; the high-fluence implant-profile criterion is
  still a gap.
- Sb-in-Si high-fluence implant comparison of the fluence-dependent engine
  with measurement (#512, part of #22): the stored Titze et al. (2021) profile
  (50 keV Sb, 5×10¹⁶ ions/cm²) against both relaxation conventions,
  `validation/experiments/sb_si_dynamic.py` with committed results,
  side-by-side sensitivities and a reduced-statistics CI test. Peak depth and
  shape (the data are max-normalized) are outside the 25 % tolerance and the
  section in `docs/validation.md` says so; nothing was tuned.
- Diagnosis of the Cu–Ni shortfall without tuning (#465, part of #22): static
  pure-Cu and pure-Ni yields against the stored Ar → Cu data, the binary at
  fixed composition, and the Ho/Betz data conventions, in the `diagnostics`
  part of `cuni_dynamic.py` and `docs/validation.md`. The total-yield shortfall
  is the pure-Cu one (0.67 of measured); the weak Cu depletion is a
  binding-energy-only preference (1.24 against the 1.70 the AES ratio implies).
  No Ar → Ni data is stored. The engine is unchanged; both comparisons still
  fail their fixed tolerances.
- Example `si_backscatter_shells` (`lindhard-cli/examples`): the Si
  backscatter coefficient with K and L inner-shell channels against a matched
  single-pole control, with the committed baseline reproduced bit for bit
  (#449, part of #148; results in `docs/validation.md`).
- `tally::VoxelTally`, a sparse 3D tally of implanted atoms, displacements and
  deposited energy (electronic, lattice and rest) on a regular grid, for voxel,
  mesh and CSG targets, with CSV and legacy ASCII VTK export and readers for
  both (`VoxelReport`). Deterministic at any thread count; totals over all
  voxels equal the 1D tallies of the same run on a laterally uniform target.
  Book page `guide/voxel-tallies.md`; example files in `examples/voxel-tally`
  (#433).
- Level-1 validation group `mask` (#435): a masked implant (2 keV B into Si,
  ideal edge mask) run on a voxel target with the sparse voxel tally and
  compared to the analytic error-function edge profile whose width is the
  lateral straggle of the 1D profile. The measured straggle is reported with
  its statistical uncertainty beside the 1D value.
- Retention limit for implanted species in dynamic runs (#436):
  `[dynamic.retention_limit] <Sym> = f` caps the atom fraction of that element
  a slab may hold, re-emitting the excess (removed from the slab and the
  target), and `DynamicRun::with_retention`, `StepRecord::re_emitted_m2`. The
  steps file gains `cum_re_emitted_atoms_per_cm2_<Sym>` columns with a limit
  set. Off by default, and then results and output are unchanged; no numeric
  default is supplied.
- `ion::stopping::correction`: a per-pair multiplicative correction of an
  electronic-stopping model, fitted to a `StoppingDataset` (seeded, applied
  only inside the energy span of the data), with a bootstrap band that is
  bit-identical across seeds and thread counts and held-out residuals of the
  base and corrected model side by side. First real stopping dataset:
  `validation/data/stopping/bader1956_p_cu.csv` (Cu for protons, Bader et al.
  1956) (#430).
- An examples gallery in the book (`book/src/gallery`): an implant through a
  screen oxide, a sputtering-yield sweep over the incidence angle, and
  electron deposition in a resist layer on Si (synthetic electron data). New
  inputs `examples/sputtering_ar_cu_angle.toml` and
  `examples/electron/e_10keV_resist_on_si.toml`; the figures and tables are
  generated by `validation/gallery.py` (#426).
- Python: `ElectronRun` and `ElectronRunResult` run an input with an
  `[electron]` table in-process (TOML-first: `from_toml`, `from_toml_file`,
  `to_toml`, `validate`, `run`), returning the shared electron summary as a
  dict, escape spectra and Cartesian/cylindrical deposition grids as NumPy
  arrays (#398).
- Python: `Run.run_dynamic()` runs an input with a `[dynamic]` section and
  returns an immutable `DynamicRunResult` (step series, per-step slab
  composition, `summary()`, `write(dir)`), equal to the CLI's dynamic output
  for the same input and seed (#397). `lindhard_cli::publish::publish_dynamic`
  is the shared publication helper.
- `[physics] stopping = "none"`: no electronic stopping (nuclear loss only),
  for like-for-like comparisons with codes run with electronic stopping off
  and for nuclear-only studies. Echoed in `summary.json` and listed in
  `physics.models`; `[stopping]` tables still serve the pairs they declare.
  Library: `ion::stopping::none::NoStopping`. Level-2 problems
  `b_5keV_si_nuclear`, `as_50keV_si_nuclear` and `ar_1keV_cu_nuclear`, with
  OpenTRIM and RustBCA summaries (#58, #89).
- `validation/oracles/run.py --threads N` caps the worker threads of
  lindhard and both oracles; the summary records the cap.
- Validation: `validation/oracles/run_electron.py` and
  `validation/experiments/se_yield.py` keep the collision-cap diagnostics
  (primary caps, capped secondary tracks, affected histories, cap energy) in
  their summaries, pool them across batches, annotate truncated results and
  read missing values as unknown, never zero (#369). No transport change.
- `docs/validation.md`, "Why Si δ doubled after #241": a bisect of the Si
  δ(E) rise of #364. The rise is the band-bottom inelastic axis of #241,
  ×2.0 to ×2.4, plus +4.7 to +10.3 % from the rate refinement of #339. It is
  explained as the removal of loss events that the transport clamped at
  the Fermi level, events that cost a Si electron the band gap each time.
  The new values are the consequence of cstool's minimum-excitation
  convention, not a defect (#379). There are no code or results changes.
- `FullPenn::loss_function_evaluation` (`LossFunctionEvaluation`): one
  evaluation of the full Penn loss function with the work of its `ω_p`
  integral and whether it converged; `OMEGA_P_INTERVAL_BUDGET`;
  `DiimfpGrid::unconverged_profile_panels` and
  `DiimfpGrid::largest_unconverged_profile_error` (#298).
- `FullPenn::diimfp_evaluation` (`DiimfpEvaluation`) and
  `FullPenn::imfp_and_stopping_evaluation` (`ImfpEvaluation`): the direct
  full Penn DIIMFP with the number of its loss evaluations whose `ω_p`
  integral did not converge, and the IMFP and stopping power with the
  unconverged cells of their outer `ω_p` integral, from one evaluation.
  `diimfp_per_m_ev`, `imfp_and_stopping` and `imfp_unconverged` delegate to
  them; every value they return is unchanged, bit for bit. The
  `penn_full_build_time` example prints the counts in its `grid` and `imfp`
  modes (#368).
- `electron_psf_parameters.csv` gains `converged` (1/0) and `iterations` rows per
  fit, so the standalone CSV shows whether a fit hit its iteration budget (#347).
- `InelasticTableOptions::rate_refinement` (`RateRefinement`, #339, part
  of it): rows added to one band-bottom inelastic table from the Fermi
  level upward. Every grid cell overlapping `E - E_F` = 2 to 20 eV is
  bisected at its midpoint while the linear interpolation of the exact rate
  misses it by more than 1 % at the cell's quartiles, midpoint or estimated
  error peak (the vertex of the parabola through the largest sampled error
  and its neighbours); more than `max_rows` added rows is an
  error, and so is a failing cell bisected down to rounding (a step in the
  rate), each naming the cell. The grid is the same on any thread count. Off by default, and
  refused on the model's own axis.
  `RATE_TOLERANCE` and `RATE_WINDOW_EV` (the #291 gate, moved from the
  example into `electron::inelastic::table`) are its defaults. The `rate`
  mode of `lindhard-cli/examples/inelastic_low_energy.rs` also evaluates
  each coarse table refined (`docs/validation.md`, "Table grid above the
  Fermi level"); every refined table there passes the 1 % gate.
- `[electron.materials.<name>.mermin_fit]` (#306): per-material options of
  the `mermin-melf` oscillator fit, `oscillators` (1 to 16, default 3),
  `weighting` (`"relative"`, the default, or `"uniform"`) and
  `relative_floor` (`(0, 1]`, default 0.01, relative weighting only). The
  table is an error with any other inelastic model. Without it the fit is
  `MerminFitOptions::default()` as before, so existing inputs give the same
  results. `ResolvedElectronMaterial::mermin_fit` holds the resolved options.
  The table-cache key now includes them (`KEY_VERSION` 3), so tables cached
  by an earlier build are rebuilt once.
- Inner-shell ionisation channels in the electron transport (#273), library
  only (no CLI input yet; that is #156). `build_shell_channel_tables` builds
  the valence table and one `ShellChannelTable` per shell of a
  `ShellResolvedChannels` (single-pole Penn per channel, no exchange);
  `Transport::with_inner_shells` adds them to a layer. A channel is chosen
  by its inverse IMFP and the loss drawn from that channel's table; a shell
  event under the Kieft-Bosch model liberates an electron of energy
  `E_F + ω - B` and leaves `B - E_F` in the solid. New `ElectronTally::inner_shell`
  hook, `SummaryTally::inner_shell_events` / `inner_shell_loss_ev`, and
  `LayerMetadata::inner_shells` (serialized only when a layer has shells).
  `ShellChannelTable` files carry the shell, its binding energy and that
  energy's provenance, with their own format version
  (`SHELL_CHANNEL_FORMAT_VERSION`); the `CrossSectionTable` cache format is
  unchanged. Layers without shells give bit-identical results.
- `BcaTally::partner` (#250): a tally hook, a no-op by default, that reports
  every collision partner's impact parameter and the number of partners of
  its collision step, before the collision changes the particle. The
  amorphous model reports its hard and weak collisions, the crystal flight
  model every simultaneous partner. Results are unchanged.
- `FullPenn::diimfp_grid` and `electron::inelastic::DiimfpGrid` (#256): the
  full Penn DIIMFP tabulated once for the energies of one table. The `q`
  integrand of each loss node is stored as the panels of its adaptive
  quadrature and integrated over each energy's momentum window; between
  nodes the window integrals are interpolated in `ln p` against `ln ω`,
  with nodes added until the interpolation is within the model tolerance
  (relative, or relative to the row's mean density in `ln ω` where the
  DIIMFP is below it). Built in parallel, bit-identical on any thread count.
  `DiimfpGrid::unresolved_cells` and `unresolved_loss_range_ev` report the
  cells left failing the check and their loss range; the grid does not
  answer inside those cells, so the table builder uses the direct model
  there rather than an unchecked interpolation. Near such a cell a row's
  loss-density panels are not split below the grid's narrowest cell width
  (1e-4 in `ln ω`): the model switch at the cell edges is a step that the
  width-invariant split test would otherwise bisect to floating-point
  resolution and pad up to `MAX_NODES` direct evaluations. Rows away from
  unresolved cells, and models without a grid, are unchanged. New
  `table::loss_density_node_count` reports a row's node count. New example
  `penn_full_build_time` (build time and accuracy checks).
- Hydrogenic L-subshell ELFs (#245): `hydrogenic_shell_elf` and
  `hydrogenic_shell_elfs` now also build L1 (2s) and L2 / L3 (2p), from the
  bound-free cross sections of Karzas and Latter, Astrophys. J. Suppl. 6, 167
  (1961), eqs. (36) and (37), reduced for `n = 2` and checked against the
  Gaunt factors of that paper's Table 1. L2 and L3 use the same 2p formula,
  each with its own binding energy and occupancy. New public
  `hydrogenic_2s_oscillator_strength_density_per_ev` and
  `hydrogenic_2p_oscillator_strength_density_per_ev`. K-shell results are
  unchanged; the M shell and above are still an error (with a new message).
- Ion beam divergence in transport (#285): the optional `[beam.divergence]`
  input table (`model = "gaussian"` with `sigma_deg` per plane, or
  `"uniform-cone"` with `half_angle_deg`; widths in `[0, 10]` degrees; static
  ion runs only), the opt-in `Bca::with_divergence` engine setter,
  `Bca::primary_direction`, `Bca::divergence_metadata`, and `Beam`-level
  Python arguments `divergence_model` / `divergence_deg`. Each primary's
  direction is sampled once about the nominal direction on a dedicated
  segment of its own stream (word `2^65`) and conditioned on pointing into the
  target (bounded rejection, error `BcaError::BeamDivergence` on exhaustion).
  Without it results are unchanged. The summary gains
  `physics.beam_divergence` (no `format.version` bump). `Bca::history` and
  `history_in` now return the new `HistoryError` (wrapping `StoppingError`)
  and `BcaError` gains the `BeamDivergence` variant. An input capability, not
  a validated channeling prediction. Example:
  `examples/b_5keV_si_crystal_divergence.toml`.
- `geometry::CsgGeometry`, `geometry::Csg` and `geometry::Primitive`:
  constructive-solid-geometry targets of box, capped-cylinder and half-space
  primitives combined by nestable union, intersection and difference, one
  region per top-level solid, each tagged with a material. Rays are
  classified by span combination (Roth 1982), with the overlap,
  surface-ownership and tolerance rules of the mesh target, so a CSG box gives
  the same events as the equivalent `VoxelGrid` and `MeshGeometry` (tested).
  Every top-level solid must be bounded (a half-space only inside an
  intersection or difference that bounds it), else the new
  `GeometryError::CsgUnbounded`; a bad primitive or an empty operator is the
  new `GeometryError::CsgInvalid`. `GeometryError` is not `non_exhaustive`, so
  an exhaustive `match` on it must add the two variants. Not yet reachable
  from the CLI or TOML input (#194).
- Electron event-cap diagnostics (#268): how many secondary tracks the
  collision cap (`max_events`) cut off, and how many primary histories had
  the primary or any secondary cut off (each history counted once). New
  public `tally::EventCapCounts` (`secondary_tracks`, `affected_histories`)
  and field `ElectronReport::event_caps` (so `results.event_caps` in
  `electron_summary.json`); reports written before it read back with zeros.
  New public field `SummaryTally::secondaries_event_capped` in
  `electron::transport`. Both are new public struct fields, so code that
  builds `ElectronReport` or `SummaryTally` with a struct literal must add
  them (`SummaryTally` derives `Default`). `FateCounts` still counts one
  fate per primary, and the `event_cap_ev` energy accounting, the random
  number sequence and every other result are unchanged.
- Electron table-coverage diagnostics (#253): per layer and per channel
  (elastic, inelastic), how many rate evaluations of the transport read the
  cross-section table inside its energy grid (endpoints included) and how
  many used the constant continuation below or above it, with the grid
  bounds, primaries and secondaries together. New `ElectronTally::table_lookup`
  hook (no-op default, so existing tallies compile unchanged),
  `electron::transport::{TableChannel, GridCoverage}`,
  `Transport::layer_tables`, and `tally::table_coverage`
  (`TableCoverageTally`, `LayerTableCoverage`, `TableCoverageCounts`).
  `ElectronReport::table_coverage` (and so `results.table_coverage` in
  `electron_summary.json`) carries the counts; reports written before it
  read back with an empty list. `validation/oracles/run_electron.py` sums
  them over its batches into the lindhard summary. These are evaluation
  counts, not collision counts. Counting draws no random number and changes
  no result.
- Validation and run metadata for the local Oen-Robinson electronic loss
  (`ElectronicLoss::EquipartitionLsOr`) in the crystal flight model (#226).
  The model was already in place: each lattice partner within `p_max` takes
  the local loss at its closest approach. New public
  `CrystalMetadata::electronic_constants_unverified`, `true` for crystal runs
  that use the local loss while the Oen-Robinson constants are not verified
  against the 1976 paper. It follows the new constant
  `ion::stopping::oen_robinson::OR_CONSTANTS_UNVERIFIED`, and a `false`
  value is left out of the serialised metadata. The new tests are in
  `tests/crystal_electronic.rs` and measure `R = E_local / E_nonlocal`
  (Ar 20 keV into Si). Along <110> and <100>, R is 0.26 and 0.60 times the
  off-axis value. Along the fixed off-axis direction 30/17 the crystal R is
  7.6 % above the amorphous one at the same `p_max`, outside the 5 % that
  #226 asked for. #250 traced this to the directions, not to the counting:
  averaged over all beam directions the crystal R is 0.990 of the amorphous
  one (the rule of angular averages of Lindhard, Mat. Fys. Medd. Dan. Vid.
  Selsk. 34, no. 14 (1965), section 5), and the channeling directions lie
  below that average. The 5 % criterion is now asserted on the direction
  average, and the 30/17 quotient is a recorded value. The module docs no
  longer call impact-parameter-dependent stopping in crystals a later step.
  Results are unchanged.
- Cited electron band defaults (#115): `electron::boundary::BAND_DEFAULTS`,
  `band_defaults`, `BandDefaults`, `BandKind`, `CitedValue`, `BandFill`,
  `BandDefaults::complete` and `BandStructure::from_defaults`. The table
  cites the Si band gap (1.1 eV) and electron affinity (4.05 eV) and the
  SiO2 band gap (9 eV) to Robertson and Wallace (2015), by table or figure
  and page. Parameters with no source that could be opened (the work
  function and Fermi energy of Al, Cu, Au and W, the valence band width of
  Si and SiO2, and the affinity of SiO2) have no number. `complete` takes
  them from the caller with their provenance.
- Electron table cache (#168): `lindhard run --table-cache DIR` reads the
  elastic and inelastic cross-section tables from `DIR` when it holds them
  for exactly this run's physics, grid and executable, and stores the tables
  it builds otherwise, so a series of runs builds its tables once. Entries are
  named by the SHA-256 of a key document covering every input of the build;
  a file that does not match its key is refused, never silently reused.
  Outputs are bit-identical with and without the cache; the summary records
  each table's `source` (`built` or `cache`) and its cache file (`path`,
  `sha256`, `key_sha256`) under `physics.materials`.
  `validation/oracles/run_electron.py` uses it across batches.
- Table cache integrity (#249): each entry now also stores the SHA-256 of
  the table file (`<kind>-<hash>.sha256`), and a lookup refuses a table whose
  bytes do not match it (or whose hash file is missing), naming the file,
  before parsing it. The elastic key includes `electron.elastic.model`
  (`ElasticChoice::model`, `ElasticModelChoice::label`), and the key version
  is 2, so entries written before this change are rebuilt.
- Inner-shell ELFs built in the engine (#135): `electron::inelastic::shell_elf`
  builds the optical ELF of a K shell from Stobbe's hydrogenic
  photoionization formula (dV2022 eq. (2), edge and occupancy from a
  `SubshellBindingTable`), ready for `ShellResolvedChannels::new`. New public
  `hydrogenic_shell_elf`, `hydrogenic_shell_elfs`,
  `hydrogenic_k_oscillator_strength_density_per_ev` and `ShellElfGrid`.
  Other subshells are still caller-supplied.
- Radial PSF tally in the electron CLI (#165): `[electron.tally.psf]` (depth
  slab, log radial bins, `fits`, `normalization`) writes
  `electron_psf_profile.csv` and `electron_psf_parameters.csv` and adds
  `results.psf` and `files.psf_profile` / `files.psf_parameters` to
  `electron_summary.json`. A failing fit is reported in `results.psf.fit_errors`
  without stopping the run. `ResolvedElectron` gains `psf_fits` and
  `psf_normalization`; `ElectronTallySpec` gains `psf`. Without the table,
  output is unchanged.
- Sputter erosion in dynamic runs (#234): `[dynamic] erosion = true` removes
  sputtered atoms from the front of the target (slab 0 first) instead of the
  slab where they were displaced, and the surface recedes. New public fields
  `DynamicConfig::erosion`, `StepRecord::{recession_m, recession_total_m}`,
  `Particle::origin_layer` and `DynamicRun::recession_m()`; `recession_nm` in
  `dynamic_summary.json` totals (erosion on only). With erosion off, results
  are bit-identical to before.
- The Salvat et al. (1987) DHFS screening table (Table I, Z = 1..92, #130):
  `SalvatDhfs::for_element` now returns the published coefficients (two-term
  potentials for the asterisked rows, `SalvatDhfs::from_two_terms`), so
  `potential = "salvat-dhfs"` runs instead of failing.
- Release workflow (`.github/workflows/release.yml`): tag-triggered `lindhard`
  CLI archives for five targets, `SHA256SUMS`, a GitHub Release, and a
  crates.io publish gated on a protected environment; see "Releasing" in
  `CONTRIBUTING.md`.
- Thermal vibration in the crystal flight model (#181): `CrystalTarget::thermal`
  / `with_thermal(Thermal { temperature_k, debye_temperature_k,
  include_zero_point })` displaces every lattice site the particle meets by an
  uncorrelated Gaussian of the Debye amplitude (`ion::crystal::debye`), drawn
  once per encounter from a dedicated segment of the history's random stream.
  Static crystals (`thermal: None`) and amorphous runs are bit-identical to
  before; `T = 0` without the zero-point term reproduces the static lattice bit
  for bit. The target temperature and the per-species amplitudes are in the
  new run metadata, `Bca::crystal_metadata` (`CrystalMetadata`, serialisable).
  B 5 keV along <110> in Si: the tail beyond twice the amorphous Rp falls from
  0.876 (0 K) to 0.833 (300 K) and 0.758 (600 K). At 7 degrees tilt, 22 degrees
  twist the dRp ratio to amorphous is 1.42 (B 5 keV) and 1.81 (As 30 keV) at
  300 K: vibration does not remove that tail.
- `Bca::with_crystal` and `CrystalTarget` (`ion::bca::crystal`): the crystal
  flight model of the BCA engine (#180). The partner model is chosen per
  region (amorphous, or sites of a `Lattice` in a given `Orientation`);
  amorphous regions and runs are bit-identical to before (a test compares
  complete reports). Partners come from the lattice neighbour search, nearest
  by path distance, with simultaneous partners merged by momentum balance
  (criterion after DISPLATH, MIT, see `THIRD_PARTY_LICENSES.md`); the lattice
  is static and perfect, with a random translation per history. B 5 keV along
  <110> reaches 6.1 times the amorphous Rp; at 7 degrees tilt and 22 degrees
  twist a static lattice keeps a channeling tail (dRp 1.25 times the
  amorphous value for B 5 keV, 1.88 for As 30 keV; Rp within 10 %). Criterion
  bench `crystal_flight`: about 17 times slower than amorphous at 7/22.
- `[physics] tuning = "none" | "<set>"`: opt-in phenomenological
  surface-binding-energy multiplier sets for static single-element ion runs
  (`input::TuningSet`). `"none"` and omission are bit-for-bit unchanged;
  `summary.json` gains `physics.tuning` (set, version, original and effective
  `E_s`) only when a set is used (#80).
- First shipped tuning set, `es-sputter-ar-v1` (#80): per-element `E_s`
  multipliers for Ar sputtering of Si, Cu, Ag and Au, a phenomenological
  calibration (not a published model value) fitted to measured yields only, by
  a deterministic grid search on training sets with a held-out evaluation
  (`validation/experiments/run.py --fit-tuning`, record in
  `validation/experiments/tuning_results.json` and `docs/data-provenance.md`).
  A tuning set now also names the beam species and energy range it was fitted
  for: other beams and unlisted target elements are rejected, an energy
  outside the range or a tilted beam is warned about. Untuned results stay the
  primary level-3 comparison; default physics is unchanged. Held-out error
  falls for all four targets, but the Ag factor sits at the fit grid's lower
  bound and the factors absorb the whole yield deficit, whatever its cause.
- `geometry::MeshGeometry` and `geometry::TriMesh`: targets of closed triangle
  solids, each tagged with a material, loaded from STL (ASCII or binary) or
  OBJ with a watertightness check (every edge shared by two consistently
  oriented triangles, no degenerate triangles, positive volume; a bad mesh is
  rejected with an error naming an edge). Ray queries use a binned-SAH BVH and
  a watertight ray-triangle test; the target implements `Geometry` with
  documented overlap, surface-ownership and tolerance rules (#27).
- `ion::crystal` hexagonal lattices (#179): `Lattice::wurtzite` (a, c and the
  internal parameter u) and `Lattice::polytype` (ideal tetrahedral stacking
  from an A/B/C sequence such as `"ABCB"`, at most 64 letters so that
  `Candidate::basis` stays a unique `u8` site index), with presets
  `Lattice::gallium_nitride()` (cited a, c; u is a documented geometric
  placeholder), `silicon_carbide_4h()` and `silicon_carbide_6h()` (measured
  sites). Four-index Miller-Bravais input: `plane_normal_hkil`,
  `direction_uvtw` and `Orientation::new_miller_bravais`, with the
  convention in the `lattice` module docs and `docs/crystal-orientation.md`.
  `LatticeSearch` now walks `Lattice::orthogonal_cell()` (the cube, or the
  orthohexagonal cell), so it works for hexagonal lattices; cubic results are
  unchanged.
- `ion::crystal::search`: `LatticeSearch`, the lattice sites within `p_max` of
  a path segment found by walking unit cells (no global atom list), each with
  its impact parameter, path distance, species and cell/basis index, ordered
  along the path with a documented closed boundary rule. Not yet used by the
  transport engine (#20).
- `ion::crystal::debye`: Debye-model RMS thermal displacement (1D and 3D, with
  the zero-point term) and per-atom Gaussian displacement sampling on the
  particle's RNG stream; Debye temperatures of Si, Ge, GaAs and 3C-SiC as
  cited defaults (#21).
- `lindhard::ion::crystal` (#19): the cubic crystal data model, not yet
  used by the transport engine. `Lattice` with diamond and zincblende
  constructors and cited presets (Si, Ge, GaAs, 3C-SiC; lattice constants
  with their temperature), Miller-index plane normals and number densities;
  `Orientation`, the lab-to-crystal rotation from tilt, twist and wafer
  rotation about an explicit in-plane reference direction; and `Divergence`,
  Gaussian or uniform-cone beam divergence drawn from the per-particle random
  stream. Conventions and a figure: `docs/crystal-orientation.md`.
- `ElectronReport.stopping_points.primaries` (`PrimaryStoppingPoints`): the
  depth and radial moments of the primaries alone that fell below the stopping
  threshold, i.e. the penetration depth of stopped primaries; written in the
  CLI's `electron_summary.json` (#150).
- Electron code-to-code comparison harness (#150):
  `validation/oracles/run_electron.py` runs lindhard, Nebula and Geant4
  MicroElec (through our own application in
  `validation/oracles/geant4_microelec/`) on 1, 5 and 20 keV electrons into Si
  and Cu, and `docs/validation.md` tabulates η, δ, the primary penetration
  depth and the 50 %-energy radius from the committed scalar summaries.
- Electron engine benchmarks (#152): Criterion benches
  (`cargo bench -p lindhard --bench electron`) for the transport rate at 1, 5
  and 20 keV into Si and Cu and, separately, the cross-section table build;
  the `electron_scaling` example (wall time, electrons/s and parallel
  efficiency on 1..N threads, with a tally-report digest check at every
  count); and `validation/oracles/bench_electron.py`, which runs them (and
  Nebula's CPU build, when configured) on the #150 matched problems and
  writes the scalar `bench-electron-*.json` summaries and the tables of
  `docs/benchmarks.md`.
- Documented gap for the PMMA optical ELF (#147): Ritsko et al. (1978) and the
  Henke tail could not be opened on 2026-10-07, so no dataset is committed;
  `docs/data-provenance.md` records what was tried and what is needed.
- Documented gap for the resist PSF validation (#151): no measured PSF of a
  stated stack and energy, and neither the PMMA nor the Si optical ELF, could
  be opened on 2026-10-08, so no comparison is run; `docs/validation.md`
  fixes the tolerance rule and limitations for when the inputs exist, and
  `docs/data-provenance.md` records the sources tried.
- Electron run mode in `lindhard-cli`: an input with an `[electron]` table
  (beam, transport cutoff and escape rule, Kieft-Bosch secondaries, step
  barrier, Mott elastic with optional exchange and correlation-polarization
  corrections, single-pole Penn, full Penn or Mermin-ELF inelastic, per-material
  optical ELF files and band, phonon and polaron parameters, tally grids) runs
  the electron transport with the full electron tally and writes
  `electron_summary.json` (the `ElectronReport`, every model choice and every
  data provenance, with file SHA-256s) and `electron_escape_spectra.csv`,
  `electron_deposition_{cylindrical,cartesian}.csv` and `electron_tables.csv`.
  Data without a provenance is refused. Schema types:
  `lindhard::input::electron`; `--histories` is an alias of `--ions`. Example:
  `examples/electron/e_10keV_si.toml` (synthetic ELF and band data). Library
  plumbing for it: `electron::inelastic::table::build_inelastic_table_for_model`
  (energy-loss tables for any `PennInelastic` model) and
  `electron::elastic::table::AtomicElastic::compute_corrected` /
  `ThomasFermiYukawa::yukawa` (elastic tables with the corrections).
- `tally::psf`: the radial point-spread function of a pencil beam. Setting
  `ElectronTallyConfig::psf` (a depth slab and log-spaced radial bins from
  nanometres to the backscatter range) makes `FullElectronTally` report a
  `RadialProfile` in `DepositionReport::psf`, with per-bin standard errors
  from per-history accumulation. `fit_psf` fits the normalised double
  Gaussian (Mao et al. (2025) eq. (1), after Chang (1975)) or triple
  Gaussian (Rosa Figueiro (2015) eq. (72)) by weighted least squares on the
  bin energies, with `E` fixed to the slab energy by default or free, and
  returns the parameters, covariance, reduced χ² and residuals. `PsfReport`
  exports the profile and fits as CSV and derives `Serialize`/`Deserialize`
  for callers to write JSON. The CLI does not expose it
  yet.
- Fluence-dependent targets: `ion::dynamic::DynamicRun`, a fluence stepping
  loop on `CompositionGrid` with fixed or adaptive steps (bounded relative
  composition change per step, with reject and retry), and `InventoryTally`,
  the adapter from transport events to inventory deltas. Each step covers a
  range of the global primary indices (`Bca::run_range`,
  `rng::run_particles_range`; `run` is unchanged and bit-identical), so a run
  is reproducible end to end and identical at any thread count. The CLI reads
  an optional `[dynamic]` table and writes `dynamic_summary.json`,
  `dynamic_steps.csv` (cumulative yields per step) and
  `dynamic_composition.csv` (slab profile per step); inputs without it run as
  before. `CompositionGrid::seed_energies` supplies the energies of elements
  that only enter the target during the run. Example:
  `examples/dynamic/as_1keV_si_film.toml`.
- `electron::inelastic::ShellResolvedChannels`: a valence channel and
  inner-shell ionization channels, each from its own caller-supplied optical
  ELF (one loss function per shell, as in de Vera et al., Int. J. Mol. Sci.
  23, 6121 (2022), eqs. (1)-(2) and (32)), with secondary energy `ω - B`,
  channel-resolved inverse mean free paths and DIIMFPs, and channel sampling.
  No partition of a single total ELF is applied.
- `electron::inelastic::ExchangeCorrection`: optional Born-Ochkur exchange for
  `SinglePolePenn` below a stated energy, off by default. The denominator is
  `T' - W` with `W = ω - B` the emitted energy (de Vera et al. (2022), eq.
  (32)) and the loss limit `ω <= (T' + B)/2`
  (`SinglePolePenn::diimfp_with_binding_per_m_ev`,
  `imfp_and_stopping_with_binding`, `born_ochkur_factor`); the plain model
  and the valence channel use `B = 0`.
- Inelastic electron tables (`electron::inelastic::table`, #94):
  `build_inelastic_table` builds a `CrossSectionTable` with
  `SamplingAxis::InelasticEnergyLoss` (inverse mean free path and the inverse
  CDF of the energy loss) from the single-pole Penn DIIMFP on a caller-chosen
  energy grid, with `stopping_power_ev_per_m` recovering `S(E)` from it to
  1e-3; `MomentumTransferSampler` draws the momentum transfer given `(E, W)`
  and gives the deflection cosine.
- Optical ELF dataset for Si (`validation/data/optical/si_elf_yang2019.toml`,
  #125): the bulk ELF of Yang et al., Phys. Rev. B 100, 245209 (2019), from
  REELS, 0.5 to 199 eV, digitized from their Fig. 7 (script and second read in
  `validation/data/digitize/`). The sum-rule test now checks a nonconductor's
  perfect-screening sum against `1 - 1/eps1(0)` (Si: 0.9135 against 0.9143);
  Si N_eff is 7.66 of 14 because the table stops before the K shell, pinned.
  The TPP 2011 IMFP check gains Si (99.5 eV to 9.9 keV, within 3.6 %).
- Optical ELF datasets for Al and Cu (`validation/data/optical/`, Hagemann,
  Gudat and Kunz 1975, read through the CC0 refractiveindex.info
  transcription and checked against the scanned tables of DESY report
  SR-74/7), with a sum-rule test gated on the linear interpolation
  `OpticalElf::elf()` serves, integrated exactly. Both materials miss a 5 %
  check there (Al N_eff +13.8 % and P_eff +9.4 %, Cu N_eff +7.3 %); the
  failures are pinned and explained in the test as the chord overshoot of
  log-spaced knots, with power-law segments kept as a labelled comparison
  (Cu passes, Al N_eff +7.5 % against the authors' own +4.5 %) (#98 in
  part). Si is a documented gap.
- `electron::phonon`: opt-in insulator channels for the electron loop.
  `FrohlichPhonon` (Fröhlich LO-phonon emission and absorption inverse mean
  free paths and angular distribution, after Llacer and Garwin (1969), as
  restated by Ding et al., Sci. Technol. Adv. Mater. 22, 932 (2021)), with a
  cited SiO₂ preset, and `PolaronTrapping` (`C exp(-γE)`, after Ganachaud and
  Mokrani (1995); `C`, `γ` are caller inputs). `Transport::with_insulator_channels`
  switches them on per layer (all layers default to none); `LayerMetadata`
  gains `phonon` and `polaron`. New `Fate::PolaronTrapped`, `PhononEvent`,
  `ElectronTally::phonon` and `ElectronTally::polaron_trapped` hooks, and
  `SummaryTally` counters for phonon events and trapped energy.
- `electron::elastic` exchange and correlation-polarization corrections
  (#91), both off by default: `solve_corrected` and `CorrectedPotential` add
  Furness-McCarthy local exchange and the Salvat (2003) correlation-polarization
  potential (Perdew-Zunger LDA correlation joined to a Buckingham
  `-alpha_d/(2(r^2+d^2)^2)` tail, Seltzer's cutoff or a caller-set `b_pol^2`)
  to a static potential at one energy. The atomic electron density is an
  explicit input (`ElectronDensity`, implemented for `SalvatDhfs` and `Yukawa`
  by their Poisson densities) and the dipole polarizability is a caller input
  with a required citation. `ElasticResult` gains a `corrections` field
  (`CorrectionMetadata`) recording which corrections, model identifiers and
  inputs were used; `solve` reports both off. `ScreenedPotential` gains
  `long_range()` (default `false`); with it the solver places the start of the
  outward integration by a WKB criterion. With both corrections off results
  are bit-identical to before.
- `geometry::Geometry`, the engine-facing target trait, implemented by `Stack`
  and the new `geometry::VoxelGrid` (regular 3D grid of material indices,
  periodic or vacuum boundaries per axis, exact 3D DDA traversal that
  truncates the free path at a material change; `Geometry::flight` also
  reports the region a flight without an event ends in, so the particle's
  region follows it across same-material voxel faces). `Bca::new` now takes any
  `&dyn Geometry` (a `&Stack` still works) and `Bca::with_entry_point` picks
  the incident point. `Face::Side` and `EnergyBudget::lateral` account for
  escapes through the lateral faces of a voxel grid; `Face` moved to
  `geometry` (still re-exported from `ion::bca`) and gained that variant;
  `kinematics::refract_out_normal` applies the surface barrier along an
  arbitrary face normal. `Particle::layer` is now the region index (layer or
  flat voxel index). Stack runs are unchanged.
- Secondary electrons and surface barriers in `electron::transport` (Kieft
  and Bosch; equations from Verduin's thesis, TU Delft 2017; kinematics and
  step ported from Nebula and the band model from cstool, BSD-3). New
  `TransportConfig` fields, all off by default so existing runs are unchanged
  bit for bit: `secondaries` (`SecondaryModel::KieftBosch`: one secondary of
  energy `E_F + W - B` per inelastic event, Ivanchenko direction model,
  pushed on the history's stack and transported in full), `boundary`
  (`BoundaryModel::StepBarrier`: quantum-mechanical transmission, refraction
  and reflection at every face by the inner-potential step, with the primary
  incident from vacuum) and `cutoff_reference` (cutoff from the band bottom
  or the vacuum level). Per-layer band parameters (`electron::boundary::
  BandStructure`: Fermi energy and work function, or valence band width, band
  gap and electron affinity, with a required provenance) go through
  `Transport::with_band_structures`; no material defaults are built in (see
  `docs/data-provenance.md`). New `ElectronTally` hooks with no-op defaults
  (`secondary`, `barrier`, `reflected`, `begin_secondary`, `end_secondary`),
  new `SummaryTally` counters, and the models and band parameters in
  `RunMetadata`. `FullElectronTally` implements the new hooks and balances
  with either model on: with a secondary model only the part of an inelastic
  loss that no secondary carries away is deposited at the event, and the
  budget gains a `fermi_sea_ev` source (the energy conduction electrons
  already had) and a `barrier_ev` term (the sum of `-ΔU` over face
  transmissions), so `incident + fermi_sea = deposited + escaped + trapped +
  barrier`. Stops are told from trapped electrons by the per-layer stopping
  threshold (new `Transport::stopping_thresholds_ev`, recorded as
  `ElectronTallyMetadata::stopping_threshold_ev`), and an electron cut off by
  the event cap is booked from its own last state, primary or secondary.
  Reports of runs with both models off are unchanged apart from the three new
  fields.
- `electron::transport`: the event-by-event electron loop (Kieft and Bosch,
  J. Phys. D 41, 215310 (2008)) over layered stacks on elastic and inelastic
  `CrossSectionTable`s. `Transport::run` goes through `rng::run_particles`
  (bit-identical at any thread count) and returns the tally with `RunMetadata`
  recording the energy cutoff and escape rule; per-event results go through
  the `ElectronTally` hook trait.
- `tally::electron`: `FullElectronTally`, an `ElectronTally` that records
  energy deposition per layer and on optional Cartesian and cylindrical
  (r-z) grids, backscatter (eta) and secondary (delta) yields split at a
  configurable energy (50 eV by default, after Chen et al., Sci. Rep. 12,
  18201 (2022); the split and its source are recorded in the report
  metadata), escape energy and polar-angle spectra per face,
  energy-weighted generation-volume moments, and the energy balance
  (deposited + escaped + trapped = incident). Its plain-data
  `ElectronReport` is serializable and bit-identical at any thread count.
  Example: `cargo run -p lindhard --example electron_tally`.
- `electron::elastic`: radial Dirac partial-wave solver for a screened central
  potential at one energy (phase shifts, differential cross section, Sherman
  function, `sigma_el`, `sigma_tr1`), with `Yukawa`, `SquareWell` and
  `SalvatDhfs` potentials. The Salvat et al. (1987) coefficient table is not
  yet in the tree (`SalvatDhfs::for_element` returns an error).
- `electron::elastic::table`: elastic `CrossSectionTable`s for any `Material`
  on a caller-chosen energy grid (default 10 eV to 50 keV, 20 points per
  decade). Elements combine by independent-atom additivity; the DCS is held
  in exact Legendre form and the shared probability grid is refined until the
  `sigma_tr1` recovered from the stored inverse CDF matches the solver's (to
  1e-3 at every grid energy, tested). The potential comes from a
  `PotentialSource`; `ThomasFermiYukawa` is a stand-in until the DHFS table is
  available, and the table's model and provenance strings say so.
- `SubshellBindingTable::eadl2017()`: the committed Z=1..92 subshell binding
  energies and occupancies (EADL as distributed in EPICS2017; D. E. Cullen,
  IAEA-NDS-224 Rev. 1), embedded in the library with its credit notice, under
  the operator ruling linked from `docs/data-provenance.md`. Its coverage test
  runs in the default test run.
- `electron::inelastic`: the single-pole Penn model (`SinglePolePenn`), built
  from a user-supplied `OpticalElf`, with the momentum-dependent loss
  function, the DIIMFP, the inelastic mean free path and the stopping power
  (nonrelativistic kinematics, stated integration tolerance); a sum-rule
  report for any optical ELF (`SumRuleReport`: f-sum `N_eff(W)`, `P_eff`,
  mean excitation energy); nonrelativistic Bethe stopping
  (`inelastic::bethe`); and an analytic Drude-Lorentz ELF with closed-form
  sum rules (`DrudeLorentz`) as a synthetic fixture. Example
  `penn_sum_rules` and bench `penn`.
- `electron::inelastic::FullPenn`: the full Penn algorithm, the optical ELF
  expanded over Lindhard dielectric functions (`LindhardGas`, with its
  plasmon and limiting-form tests), with the loss function, DIIMFP, IMFP and
  stopping power; it agrees with the single pole to 1e-3 at 10 to 50 keV on
  the synthetic Drude fixture and differs below 1 keV as documented in the
  module docs. `PennAlgorithm` / `PennInelastic` select either per material
  and give the identity string to record as a table's `model`. Example
  `penn_full_vs_single_pole`, bench group
  `penn_single_pole_vs_full_8_energies`. Penn (1987) and Lindhard (1954)
  were not opened; see `docs/data-provenance.md`.
- `electron::inelastic::MerminPenn`, `MerminGas`, `fit_mermin_oscillators`:
  the Mermin relaxation-time dielectric function (formula as in de Vera et
  al., Int. J. Mol. Sci. 23, 6121 (2022), eq. (4); γ -> 0 reproduces the
  Lindhard function to 1e-8), a deterministic MELF-GOS fit of oscillators
  (non-negative amplitudes, energies, widths) to an `OpticalElf` that reports
  the parameters, residuals, f-sum and `P_eff` (`MerminFit`), and an inelastic
  model (loss function, DIIMFP, IMFP, stopping power) on the fit.
  `PennAlgorithm::Mermin` (label `mermin-melf`) selects it beside the single
  pole and the full Penn algorithm, `PennInelastic::try_new` / `mermin` build
  it, and `model_identity` records the choice and the fitted parameters.
  Mermin (1970) was not opened and the threshold step of the MELF is not
  implemented; see `docs/data-provenance.md`.
- `Bca::history_in` and `HistoryBuffers`: `Bca::history` with caller-owned
  working memory, which allocates nothing in steady state.
- `ScatteringTable::half_angle_tan`, `kinematics::rotate_sc` and
  `kinematics::lab_projectile_sc`.
- `ElectronicStopping::sqrt_energy_coefficient` (defaulted, so existing
  implementations are unaffected), implemented by `LindhardScharff`.
- Packaging metadata for both crates: `include` allowlists, crate-local
  README, LICENSE and CHANGELOG in each archive, and a CI `package` job that
  runs `cargo package` and `cargo publish --dry-run`.

### Changed

- CSG ion targets reach the resolved input and the tally API: `Resolved`'s public field `stack: Stack` is replaced by `target: Target`, an enum of `Stack(Stack)` and `Csg(CsgGeometry)` with `geometry()` and `stack()` accessors (`Resolved` forwards both, so `r.stack` becomes `r.stack().expect(…)` — or `r.geometry()` where a `&dyn Geometry` is wanted), and `IonTally::new`'s first parameter widens from `&Stack` to `&dyn Geometry` (`IonTally::new(r.geometry(), …)`), so the one tally type describes a layer stack, a `[[target.solids]]` scene or a voxel grid alike. Both changes are breaking for out-of-tree consumers. `Csg::bounds`, a solid's conservative axis-aligned bounds, is newly public — it was private before, so this is additive, not a break (#768; PR #805).
- The universal screening length uses the Thomas-Fermi constant 0.88534 (the SRIM book, 2015, Eq. 2-73, prints 0.8853) instead of 0.8854, a 1e-4 relative shift in `a_U`; golden values regenerated.
- Assembling a resolved electron input into cross-section tables and a transport engine now lives in the library, `lindhard::input::electron::assemble` (`elastic_table`, `inelastic_table`, `shell_tables`, `rate_refinement`, `inelastic_axis`, `material_tables`, `transport`, and the new `ElectronAssemblyError`). `lindhard-cli` keeps only what is CLI-specific — the table cache, the run timings and the `anyhow` context — and re-exports `rate_refinement` and `inelastic_axis` from their old `lindhard_cli::electron` path, so the table cache key and `lindhard-py` are unaffected and `lindhard run` output is unchanged. The electron benchmark fixture (`lindhard/benches/electron_common`) held a second, hand-copied implementation that had drifted: it applied no above-Fermi-level rate refinement (#339), fitted Mermin oscillators with the default options rather than the material's (#306), built no inner-shell channels, and ignored the input's elastic corrections on the DHFS potential. `cargo bench --bench electron`, `examples/electron_scaling.rs` and `tests/electron_bench_determinism.rs` therefore timed and digested a different inelastic table from the one the CLI builds for the same input; they now build through the shared implementation, so their inelastic tables gain the rate-refinement rows. The recorded electron timings in `docs/benchmarks.md` are stale accordingly (noted there); `examples/electron_scaling.rs` output gains a `tables.shells_s` field (#750).
- The two Kieft-Bosch options travel as one value: `SecondaryModel::KieftBosch` holds a `KieftBoschOptions { instantaneous_momentum, momentum_conservation }` instead of two separate fields, and `electron::secondary`'s `kieft_bosch`, `kieft_bosch_shell` and `liberate` take that value and the primary's `ElectronState` rather than re-threading the pair and the direction and energy argument by argument, which retires their three `#[allow(clippy::too_many_arguments)]`. The spawn-and-tally tail that the valence-inelastic and inner-shell-ionisation arms of the electron loop both ended in is now one `spawn_secondary` helper, so both channels share a single `pending.push` — the queue whose order the thread-count determinism invariant depends on. A consolidation only: run metadata serializes byte for byte as before (`"model": "kieft-bosch"` beside the two flags), the RNG draw order is untouched and fixed-seed runs are bit-identical (#764).
- The collision azimuth is computed by `kinematics::sin_cos_turns`, a short
  series on the uniform draw, instead of two libm calls: about 1.04x ions/s for
  B 5 keV into Si. It uses the same random draw, so streams are unchanged and
  results stay bit-identical across thread counts; single histories differ from
  the previous version at the 1e-16 level (#424).
- The minimum supported Rust version is now 1.89 (was 1.85), for
  `std::fs::File::lock`, which the table cache's per-entry lock uses
  (#305).
- `rng::run_particles` / `run_particles_range` evaluate chunks in consecutive
  batches of 4 chunks per rayon worker and merge each batch, in chunk order,
  before the next, so partial tallies held at once are bounded by the pool
  size instead of growing with the history count (#393). Chunk boundaries,
  streams and merge order are unchanged; results are bit-identical. 200 000
  ions of `examples/b_5keV_si.toml` on 2 threads: peak RSS 119 MB to 51 MB,
  wall time unchanged within run-to-run noise.
- Validation: the lindhard side of the electron oracle comparison
  (`validation/oracles/summaries/lindhard-electron-*.json`, the
  `validation:electron-oracles` block of `docs/validation.md`) is re-run at
  `bd91a73`, with the band-bottom inelastic tables (#241), the rate
  refinement (#339) and the loss window (#342), and carries the
  collision-cap diagnostics (all six `uncapped`) (#365). Si δ roughly
  doubles (4.13 at 1 keV, against Nebula's 0.35); every other value moves by
  less than 4 %, except Si at 1 keV (primary depth +6 %, r50 +26 %). The
  Nebula and Geant4 MicroElec summaries were not re-run;
  `validation/update_docs.py` now recomputes their Δ and tolerance verdicts
  against the newer lindhard summary and marks those rows. All eight
  tolerance checks still pass; no tolerance was changed.
- Validation: the `cutoff-band-bottom` row of the δ(E) tables now runs from
  100 eV to 1 keV for all four materials: Al and Si at 600, 800 and 1000 eV
  were added at the build already in the results file (`74a5ce3`). Every
  row has an interior maximum, at the same grid energy as the `default`
  row; δ_max is 2 to 10 % higher. The points above 1 keV are not run, by
  decision (`docs/validation.md`, "Rows that are incomplete") (#380). No
  bound was changed.
- Validation: the secondary-electron yield δ(E) tables
  (`validation/experiments/se_yield_results.json`, the
  `validation:level3-se-yield` block of `docs/validation.md`) are
  regenerated at `74a5ce3`, with the band-bottom inelastic tables (#241),
  the Mermin loss window (#342) and the rate refinement (#339), and now
  carry the collision-cap diagnostics (#369) (#364). Al, Cu and Au keep
  their #149 bound verdicts; Si δ roughly doubles and its default curve now
  fails the yield bound as well as the energy bound. No bound was changed.
- `lindhard run` builds the inelastic table of every material with a `band`
  with the rate refinement (`RateRefinement::default()`, #339): rows are
  added between 2 and 20 eV above the Fermi level until the interpolated
  inelastic rate is within 1 % of the exact one. **Results of runs with a
  `band` change**; the elastic table and the tables of materials without a
  band are unchanged, bit for bit. The committed secondary-yield δ(E) tables
  (`validation/experiments/se_yield_results.json`) predate it and are stale
  until their re-run (#287). `electron_tables.csv` has a line per inelastic
  row, with an empty elastic column at the added rows (the elastic value is
  now matched by energy). The table-cache key gains `inelastic.rate_refinement`
  (`KEY_VERSION` 4), so cached tables are rebuilt once, and a cached
  inelastic table must contain the run's grid in order rather than equal it.
- `Lattice::gallium_nitride()` now uses the measured bulk-crystal cell
  `a = 3.1890 Å`, `c = 5.18500 Å` at 300 K (Melnik et al. 1997) instead of
  `3.189 Å`, `5.178 Å`; its placeholder `u` follows from the new `a`, `c`.
  `GAN_DENSITY_G_CM3` is now the measured 6.1 g/cm³ (Juza and Hahn 1938),
  replacing 6.15 (#179).
- **Electron results change for every run that uses the `mermin-melf`
  inelastic model** (#342). A Mermin table row at energy `T` now draws its
  losses from `(1e-8 T, T]`, the window its rate integral already used,
  instead of `(elf_min, T]`; the difference is material for `T` up to a few
  eV, the secondary-electron regime. Rows with `0 < T <= elf_min` are no
  longer stored empty (since #340) and now carry the model rate. Single-pole
  and full Penn tables are unchanged. Cached tables rebuild, because the
  cache key includes the executable hash.
- **Electron results change for every `lindhard run` whose materials have a
  `band`** (#241). The inelastic table of a material with a band is now
  built on the band-bottom energy axis the transport reads it on, with the
  model's Fermi energy taken from the band: the row at `E` is the model's at
  `E - E_F`, kinematics on `E`, losses below `E - E_F`. `E_F` is the band's
  minimum excitation energy, the new `BandStructure::min_excitation_ev` (the
  Fermi energy of a metal, the conduction-band bottom `W_v + E_g` of an
  insulator). This is the convention of the table compiler of Nebula
  (`compile_full_imfp_icdf` and its caller, cstool commit `0c739eb`,
  BSD-3-Clause). Before, every table was on the model's own axis with
  `[electron.inelastic] fermi_energy_ev` (default 0), its losses reached `E`,
  and the Kieft-Bosch secondary model clamped those beyond `E - E_F`, leaving
  the primary at the Fermi level (#173 measured 78 to 82 % of the Al events
  5 to 20 eV above the Fermi level in the clamp). Tables of materials
  without a band, and so runs without bands, are unchanged bit for bit, as
  are their cache keys.
  - `[electron.inelastic] fermi_energy_ev` now applies only to materials
    without a band, and a nonzero value is refused if any material has one
    (it would count the Fermi energy twice). Migration: remove the key from
    inputs that give a `band`.
  - Library: new `electron::inelastic::table::EnergyAxis`
    (`ModelFermiLevel`, the default, and `BandBottom`), new public field
    `InelasticTableOptions::axis` with `InelasticTableOptions::with_axis`
    (code that builds `InelasticTableOptions` with a struct literal must add
    the field; `InelasticTableOptions::new` sets the default), and new
    `PennInelastic::fermi_energy_ev`. A table built with the default axis is
    the table built before. The transport is unchanged: it still clamps, and
    the clamp no longer acts on a band-bottom table above its first row with
    losses.
  - The diagnostic example `lindhard-cli/examples/inelastic_low_energy.rs`
    loses its `fermi-reference` mode (now what `lindhard run` builds) and
    gains `legacy`, the table as built before.
  - The δ(E) tables of `docs/validation.md` (secondary-electron yield) and
    the committed electron oracle summaries were produced before this
    change and have not been re-run (#287).
- Faster full Penn (`penn-full`) inelastic tables (#256). A table now reads
  its rows' DIIMFP from `FullPenn::diimfp_grid` instead of the nested
  integrals, and the plasmon term and the `ω_p` integral of the model are
  cheaper (a sign test instead of a plasmon root solve per bisection step;
  the knot intervals' error checked in groups, every knot kept). The Al
  table on the #169 grid (51 eV to 30 keV, 20 points per decade) builds in
  203 s on two threads; before, one row did not finish in 15 minutes. The
  model's IMFP and stopping power change by at most 3e-8 and 2e-7 (Al, 57
  energies); table rows change within the model tolerance (the grid
  interpolation, `docs/validation.md`), so full-Penn tables built before
  and after differ in their last digits. Tables of the single-pole and
  Mermin models are unchanged. The full-Penn table's `model` string now
  says that its DIIMFP comes from the loss grid. The Si table on the #168
  grid still does not finish (isolated slow points of the `ω_p` integral,
  older than this change; #298). On the band-bottom axis (#241) the loss
  grid is built for the rows above the Fermi level only, the rows that get
  losses.
- Crystal off-axis channeling tail (#225). The 7°/22° orientation is
  2.6-2.7° from a {100} and a {110} plane, so it is no longer held to the
  #180 random-direction bound "dRp within 15 % of amorphous". Its ignored
  tests are renamed `near_planar_7_22_static_lattice` and
  `near_planar_7_22_at_300_k` and are now recorded-value regression checks;
  tolerances are three seed-to-seed standard deviations.
  - A new ignored test, `off_axis_tail_grows_with_vibration_under_both_losses`,
    records that at 7°/22° and 30°/17° the tail beyond twice the amorphous
    Rp grows at 300 K. It does so under both `NonLocal` and
    `EquipartitionLsOr`, by 5-9 σ at 16000 ions.
  - The 30°/17° check at 300 K now also asserts the 90th percentile within
    10 % of amorphous, and bounds dRp at its recorded value plus 0.12.
  - The `ion::bca::crystal` module docs record the literature search. No
    measured profile at matched conditions was usable. One published
    simulation (Bratchenko et al. 2009) found the same sign of thermal
    feeding-in, so the effect is consistent with it but not validated
    against measurement.
  - No transport code changed.
- `lindhard run` with `electron.elastic.potential = "salvat-dhfs"` now
  applies the `exchange` and `correlation_polarization` corrections the input
  asks for, solved on the DHFS Poisson density (Salvat et al. 1987,
  Eq. (12)). Before, the DHFS elastic table was built without them and the
  settings were silently ignored; DHFS runs with either correction on change
  results (#169). The stand-in path is unchanged.
- Elastic cross sections change for potentials without a polarization tail
  (static `Yukawa`, `SalvatDhfs`, `SquareWell`, and `CorrectedPotential` with
  exchange only): the radial Dirac solver now starts the outward integration
  by the WKB criterion of #91 for every potential, instead of
  `r_t exp(-60/|kappa|)`. For Au (Salvat DHFS) the change is below `1e-11`
  relative in `sigma_el` and `sigma_tr1` up to 50 keV, and `2.4e-5` in
  `sigma_tr1` at 100 keV, where the old rule was off by up to `2.5e-4` rad at
  `|kappa| = 779`. Breaking: `ScreenedPotential::long_range()` is removed; it
  no longer selected anything (#131).
- Dynamic runs: `surface_nm` is now the cumulative surface recession (always 0
  with `erosion = false`). Breaking for struct-literal construction: new public
  fields on `Particle`, `DynamicConfig` and `StepRecord` (#234).
- Lint policy is declared once in `[workspace.lints]` (`unsafe_code = "deny"`) and
  every crate opts in with `[lints] workspace = true`, so `lindhard-cli` and
  `lindhard-py` no longer lack the guard the library has (#218, supersedes #184).
- `lindhard run` into a reused output directory now removes reserved optional
  files the current run does not produce (`ions.csv` without `tally.per_ion`;
  the electron deposition CSVs without their grid), so they cannot be mistaken
  for current output; unrelated files are left alone, a failed removal is an
  error naming the path, and the summary is written last (#185).
- `ion::crystal::Lattice::temperature_k()` returns `Option<f64>` (#179): the
  4H- and 6H-SiC presets carry no temperature because the record their cell
  was read from does not state one. The cubic presets return `Some` of the
  same values as before. `ion::bca::CrystalMetadata::lattice_constant_temperature_k`
  follows it as `Option<f64>` (the JSON value of a cubic run is unchanged).
  `Bca::with_crystal` takes the per-history lattice translation, the
  nearest-neighbour distance behind the default `p_max`/`q_max` and the
  thermal amplitudes from `Lattice::orthogonal_cell()`, so a hexagonal
  crystal runs in the engine; cubic runs are bit-identical.
- Collision hot path (about 2.2 to 2.7 times the ions/s, see
  `docs/benchmarks.md`): the scattering angle is carried as `tan(theta/2)` and
  sines and cosines instead of angles, the Lindhard-Scharff coefficient is
  computed once per ion and target instead of at every flight, and
  `Bca::run` reuses its particle stack and scratch buffers across histories.
  Results are statistically unchanged but not bit-identical to 0.0.1 (the
  floating-point operations differ); they remain bit-identical across thread
  counts.
- Default elemental densities now follow the X-Ray Data Booklet, LBNL/PUB-490
  Rev. 3 (2009), Table 5-2 (from the CRC Handbook, 80th ed.). 37 values
  changed, by up to 5 % (for example Sr 2.64 to 2.54, Cs 1.93 to 1.873, Ag
  10.49 to 10.50 g/cm³), which changes the number density of a pure-element
  target that relies on the default. The full list is in
  `docs/data-provenance.md`. Si, Cu and Au are unchanged.

### Fixed

- `lindhard-cli/build.rs` now reruns when tracked sources, manifests, the active
  ref, `packed-refs` or tags change, so `git_describe` no longer keeps a stale
  clean stamp across incremental builds (including linked worktrees).
- The inelastic rate refinement (#339) no longer fails on an optical ELF
  tabulated from 2 eV or more (#357). The single-pole and full Penn rates
  are zero for `E - E_F <= elf_min` and positive above it, a step the
  refinement bisected until its cell was exhausted to rounding, an error,
  when that onset lay inside the 2 to 20 eV window. Where the onset lies at
  or above the window start, a cell is now tested only if its lower end is
  at or above it; the cell straddling the onset and those below it are left
  as given. The Mermin rate is positive below `elf_min` and has no onset, so
  its window is unchanged. Every committed ELF starts at or below 0.5 eV, so
  **refined grids and tables are unchanged, bit for bit**.
- Inelastic table rows no longer bisect a jump in the DIIMFP past
  floating-point resolution (#345). The Mermin DIIMFP is an adaptive
  integral at 1e-5, and its quadrature noise has jumps of about that size
  that the loss-density split test cannot resolve at any width; a panel was
  bisected to one ulp of `ln W` and then padded with zero-width panels up to
  `MAX_NODES` (the Si row at `T = 1000 eV`: 20 099 nodes, now 5 792). A
  panel whose midpoint rounds onto an end is now not split. The padding
  carried no integral, so **stored tables are unchanged, bit for bit**: the
  Mermin tables of the Al, Cu, Si and Au δ(E) runs to 3 keV are identical,
  and build in about half the time (33, 8, 12 and 3 of their rows had
  reached that resolution). A row that still has a failing panel at
  `MAX_NODES` is now refused with the new
  `InelasticTableError::DensityNodeLimit` instead of being stored silently;
  none of those tables has one.
- The full Penn Si table on the #168 grid (10 eV to 5 keV) builds: 224 s on
  two threads, where it did not finish in 40 minutes (#298). At isolated
  `(q, ω)` one loss-function evaluation took seconds: a narrow resonance at
  the lower end of the `ω_p` integral drove its bisection to the maximum
  depth chasing floating-point noise, and the momentum profiles of the
  DIIMFP grid did the same next to the plasmon term's jump above the end of
  the ELF. Both bisections now also accept a cell that meets the tolerance
  relative to its own integral, and have a budget of rule applications per
  segment; a cell left unconverged is counted with its error estimate, not
  reported as converged. Full Penn loss functions, IMFPs and stopping powers
  change by at most a few 1e-7 relative (most are unchanged in their
  printed digits), and full-Penn tables built before and after differ
  within the model tolerance. Single-pole and Mermin results are unchanged.
- Python `RunResult.write()` now follows the command's output lifecycle: it
  removes the previous `summary.json` before replacing any CSV, removes a
  stale `ions.csv` when per-ion output is off, and writes the summary last.
  Both callers share `lindhard_cli::publish::publish_static_ion` (#327).
- A run into a reused output directory removes its mode's previous summary
  before replacing any CSV, and publishes the new summary through a
  temporary file and rename, so a failed rerun no longer leaves an old summary
  beside replaced CSVs (#321).
- Concurrent runs sharing a `--table-cache` directory no longer build the
  same table more than once or fail on a shared temporary file name (#305).
  Each entry is locked (`<kind>-<sha256>.lock`, an OS advisory lock released
  when its holder exits or is killed) across its lookup, build and storage;
  a waiting run reads the entry the first one stored, and different entries
  never wait for each other. Temporary files have unique names and are
  removed on error. See `docs/cli.md`, "Concurrent runs". A cache the run
  can read but not write is still read: its entries are looked up without
  the lock and verified as before, and a table that is not there is an error
  naming the directory, given before anything is built (`docs/cli.md`,
  "Read-only caches").
- Dynamic runs write `dynamic_summary.json` last, after
  `dynamic_steps.csv` and the composition CSV, like ion and electron runs
  (#292). A failed CSV write no longer leaves a new summary.
