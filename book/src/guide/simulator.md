# Simulator in the browser

The [simulator](../calculator/simulator.html) runs the same engine as the
[range calculator](range-calculator.md), which is this page in its Quick range
state. It runs as
WebAssembly in a Web Worker, so the page stays responsive during a run, and it
is static: there is no server and nothing you enter leaves your machine.

The page has a **Setup** view and a **Run** view. The Run view shows live
counters, a trajectory view, the energy partition, live distribution plots and
downloads.

The page opens by running the default case (10 keV B into Si) with 1000 ions
and seed 1, in the worker, labelled "Example run: 1000 ions, seed 1." The seed
is fixed, so every visitor sees the same example. The page is usable while it
runs, and the first edit or Run replaces the label.

## Run

- **Counters**: ions done, R<sub>p</sub> and ΔR<sub>p</sub>, lateral (y, z) and
  radial spread, ions stopped, backscattered and transmitted per ion, sputtered
  atoms per ion, vacancies per ion (the followed cascade in full-cascade mode,
  the NRT estimate in quick mode), and the share of the incident energy that went
  to electrons, to the lattice, out of the target, and elsewhere. Brackets give one
  standard error.
- **Trajectories**: the paths of the first 50 ion histories, in a side view
  (depth across, lateral y down, layers shaded and named), an end-on y × z view, or
  a 3D view. The 3D view is drawn at one scale on all three axes, with the layer
  interfaces as sheets across the box; drag it, or use the arrow keys, to rotate it
  (Home, a double-click or the button resets the angle). Nearer tracks are drawn
  stronger than far ones.
  Primary paths are always drawn; recoil cascades can be switched off. Species are
  told apart by colour and by the shape of the marker at the track's end, and the
  generation by the dash pattern (solid primary, dashed first recoils, dotted later
  ones). A history cut at the per-track point limit is flagged.
- **Distributions**, updated as the run proceeds: the ion range distribution
  (total and, with more than one layer, per layer, with the Pearson IV density of
  the four depth moments drawn over it when it exists; Hofker 1975, Heinrich 2004),
  the lateral and radial distributions, damage versus depth (vacancies,
  interstitials, replacements; zero in quick mode), and escapes (counts per species
  and face, with energy and polar-angle spectra). Series are told apart by colour
  and by dash pattern, with a legend; counts that fall outside the plotted range
  are stated under each plot.
- **Downloads**: each plot's data as CSV (one row per bin per series, with the
  under- and overflow counts as rows), the full report as JSON, and the trajectory
  view as a PNG (the 3D view at the angle it is turned to). Results are shown with their statistical error, the models in use,
  and a pointer to `docs/validation.md`.
- **Limit**: the page runs up to 100 000 ions so that it stays responsive; use
  `lindhard run` for larger runs.

## Setup

- **Ion**: element, mass (the standard atomic weight unless set), energy in
  eV, keV or MeV, and the beam direction: the tilt from the surface normal
  (7° by default) and the azimuth about it, measured from the crystal
  reference direction when one is set.
- **Target layers**, surface first: a name, a thickness (Å, nm or µm) or
  "semi-infinite" for the last layer, a composition by atom fraction, a density
  and the displacement, lattice-binding and surface-binding energies of each
  element. A blank energy uses the element table's value, shown in the field;
  a pure element takes its tabulated density; a compound needs a density.
  Layers can be added, deleted and reordered, and a preset fills one layer
  (Si, Cu, Au, SiO₂, GaAs). The preset densities are the ones recorded in
  [`docs/data-provenance.md`](https://github.com/2AMLogic/lindhard/blob/main/docs/data-provenance.md);
  the Si (15 eV) and O (20 eV) displacement energies of the Si and SiO₂ presets
  are the illustrative model parameters of `examples/as_50keV_si_sio2.toml`,
  not recommendations. The GaAs preset leaves the Ga and As displacement
  energies blank, because the element table has none: enter them before running.
- **Calculation**: "ion distribution, quick damage" (`follow_recoils = false`)
  or "full cascades" (`follow_recoils = true`), the ion count and the seed.
- **Physics**: the potential and the electronic-stopping model, each with its
  citation, and the two energy cutoffs.
- **Crystal** (off by default): transports chosen layers on the lattice — see
  Limits below for the models and the cost.

## The input file

The page shows the [TOML input](input.md) its setup produces, with Download and
Load buttons. The file runs unchanged under `lindhard run`, and gives the same
report for the same seed and ion count (checked natively in
`lindhard-wasm/tests/cli_equivalence.rs`). Loading a file fills the form. The
form exposes a subset of the input keys; a key it cannot represent (a second
`[[crystal]]` table, `mass_fraction`, and so on) is reported by name and the
file is not loaded, rather than silently dropped. `[electron]` and `[dynamic]`
files go to [their own panel](#electron-and-dynamic-runs) instead.

## Electron and dynamic runs

The form sets up static ion runs only. Electron (`[electron]`) and
fluence-dependent (`[dynamic]`) runs take a [TOML input](input.md) as it is,
under **Electron and dynamic runs** on the full simulator page (not on Quick
range). Choose a preset, or choose your own input file and, for an electron
run, the data files it names (the optical energy-loss function and any
binding-energy table), then press **Run input file**. You can select individual
files when each path has a unique filename. If two paths end in the same name,
choose the folder they are relative to. For example, if the input names
`resist/elf.toml` and `si/elf.toml`, choose the folder containing `resist`
and `si`. The page lists any unresolved paths before starting the run.
Loading such a file with the form's Load button puts it here too. Nothing is
uploaded.

**The electron presets use synthetic optical and band data.** They show what a
run reports, not how any real resist or silicon behaves, and the page labels
them and their results as synthetic. Selecting a byte-identical copy of the
example optical file also displays that warning. The presets add an
`[electron.tally.dose]` table to the shipped example for the depth plot.
Open **Material data sources** in the input panel or the results to see the
provenance supplied with each material's optical ELF and band parameters.

An electron run shows the recorded primary and secondary trajectories, the
fates of the primaries, the yields, the energy budget, deposited energy by
layer and against depth, and stopped charge against depth. The deposition
plot uses the depth-dose tally when present. Otherwise it sums over radius
in `[electron.tally.cylindrical]` or over y and z in
`[electron.tally.cartesian]` or `[electron.tally.voxel]`, in that order.
For voxel grids with more than 65,536 depth bins, the plot and CSV combine
consecutive empty bins into zero intervals. The charge plot uses the
cylindrical or Cartesian grid, which records stopped and liberated electrons.
Both profiles are per primary per nm. Building the cross-section tables takes
tens of seconds before the first history.

A dynamic run shows composition against depth, updated as the fluence builds
up, and slab inventory, sputtered atoms and surface position against fluence.
Each species' slab inventory includes its atoms in the starting film. For a
self-implant this includes both original and implanted atoms of the beam species.
Pause and Stop take effect after the current fluence step. Under adaptive
stepping the number of steps is not known in advance, so progress counts ions.

**Download report (JSON)** saves the electron report, or the dynamic run's
step and composition tables.

## Limits

Layered targets, amorphous by default. One crystal assignment transports
chosen layers (front to back, the substrate last) on a cubic lattice — Si, Ge,
GaAs or 3C-SiC — with the beam azimuth as the twist about the in-plane
reference direction, an optional wafer rotation, and optional Debye vibration
at a set temperature (a blank temperature is a static lattice). A crystal run
takes about 17 times longer per ion than an amorphous one on the WASM build
(measured on the shipped B-into-Si example, 2026-11-14: about 5.1 ms per ion
crystalline against 0.29 ms amorphous), so a crystal setup is best kept to a
few thousand ions: 2000, about 10 s, is a sensible count. The form refuses an
orientation the engine would reject — a reference direction off the surface
plane, a zero index triple, an empty or out-of-range layer list — before a
run starts. Results carry statistical error (one standard
error is shown) and the models listed on the page; the validation status is in
[`docs/validation.md`](https://github.com/2AMLogic/lindhard/blob/main/docs/validation.md).
