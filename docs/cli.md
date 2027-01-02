# The `lindhard` command

```text
lindhard check input.toml                  # parse and validate, no transport
lindhard run input.toml --out dir/         # run, write dir/summary.json and CSVs
                                           # (dir/electron_summary.json for [electron])
lindhard run input.toml --out dir/ --ions 200 --seed 7 --threads 4
lindhard run electron.toml --out dir/ --table-cache cache/   # reuse built electron tables
lindhard exposure --shots shots.csv ... -o dir/   # dose of a shot list (see "Exposure")
lindhard stopping-table input.toml -o dir/ # stopping and range table (see "Stopping tables")
lindhard import-trim TRIM.IN -o input.toml # convert a documented TRIM batch input
lindhard import-layout device.gds --stack stack.toml --region 0,0,3,3 \
         --base run.toml -o input.toml     # target from a layout window (see "Import: `lindhard import-layout`")
lindhard export-srim dir/                 # SRIM-style text files from a completed ion run
lindhard --version                         # crate version and git describe
```

An input with a top-level `[electron]` table is an electron run (see
"Electron runs" below); every other input is an ion run.

`--ions` and `--seed` override `run.ions` and `run.seed` (`--ions`, or its
alias `--histories`, overrides `run.histories` of an electron run); the override is what
the output echoes. `--threads` overrides `run.threads` and never changes the
results. `--table-cache DIR` (electron runs only) reads the cross-section
tables from `DIR` when it holds them for exactly this run's physics, grid and
build, and stores the tables it builds otherwise; it never changes the results
(see "Cross-section table cache" below). Invalid input exits non-zero with a message naming the offending key
(`target.layers[0].thickness_nm: -5 nm must be finite and positive`), and
writes no output. Warnings (for example a beam energy outside the stopping
model's advisory range) go to stderr and do not stop the run.

Examples: [`../examples/`](../examples/).

## Import: `lindhard import-trim`

```text
lindhard import-trim TRIM.IN -o input.toml
lindhard check input.toml
```

Omit `-o` to write TOML to stdout. The importer reads the batch layout shown
in Tables 8-5, 8-6 and 9-1 of the 2008 SRIM textbook. The supported layout has
separate displacement, lattice binding and surface binding energy rows after
the layer rows. The older, abbreviated example in Table 8-7 has a different
layout. Malformed or truncated input exits non-zero with a TRIM.IN line
number, before writing TOML. See the book's [chapter 8][trim-ch8] and
[chapter 9][trim-ch9].

| TRIM.IN field | lindhard TOML |
| --- | --- |
| Projectile atomic number and mass | `beam.ion` and `beam.mass_amu` |
| Energy and incidence angle | `beam.energy_ev` (keV × 1000) and `beam.tilt_deg` (degrees from the surface normal) |
| Ion count and random seed | `run.ions` and `run.seed`. A seed of zero selects TRIM's default of 716381. |
| Layer descriptions, widths, densities and stoichiometry | Named `[materials.layer_N]` tables and finite `[[target.layers]]` in input order. Widths in Å are divided by 10 for nm. Relative atom counts give `atom_fraction`. |
| Target energies in eV | Per-material element overrides `e_d_ev`, `e_b_ev` and `e_s_ev`, paired with the target atom columns |
| Calculation types 1 and 2 | Quick damage with `physics.follow_recoils = false`, or full cascades with `true` |

TRIM.IN has no lindhard cutoff fields. The importer writes a 5 eV primary
cutoff, reduced to half the incident energy for beams below 10 eV, and a
2 eV recoil cutoff. The TOML uses lindhard's default potential and stopping
model.

Warnings on stderr name the line and field for the version banner, target
description, projectile Bragg correction, autosave interval, reminders
when present, each disk output control, each plot control, target atom
masses, each compound correction and the stopping power version. Target atom
masses use lindhard's standard atomic weights. When several target atom rows
use the same atomic number, their per-layer energies are preserved. The importer
names the rows whose recoil populations lindhard combines into one species.
An atom with zero concentration in every layer warns for its atomic number
and its three energy fields. A gas phase flag warns and keeps the supplied
density as a solid layer because
TRIM.IN provides no gas state. Calculation types 3 through 7 warn and use an
ordinary full ion cascade. A zero seed produces a warning with the seed used.

The importer checks the ion count (1–9,999,999), autosave interval
(1–32,000 ions), seed (0–999,999,999) and calculation type (1–7).
The first four disk switches take 0 or 1, the collision selector takes 0–2,
and the EXYZ energy increment is non-negative. Plot types range from 0 to 5,
and the stopping power version takes 0 or 1.

[trim-ch8]: https://web.archive.org/web/20081203034906id_/http://www.srim.org:80/SRIM/SRIM%2008.pdf
[trim-ch9]: https://web.archive.org/web/20081203041140id_/http://www.srim.org:80/SRIM/SRIM%2009.pdf

## Import: `lindhard import-layout`

```text
lindhard import-layout device.gds --stack stack.toml --region 1.5,0.5,2.5,1.5 \
         --base run.toml --out input.toml \
         --klt "uvx --from klayout-tools==$(cat tools/klayout-tools.pin) klt"
lindhard run input.toml --out dir/
```

Builds a `[[target.solids]]` target (below) from a window of a GDSII or OASIS
layout and a process stack, and writes it after a copy of a base run
description as one input file. The `klayout-tools` command `klt polygons`
parses the layout and the importer reads its JSON output.
The CLI requires the exact release in
[`tools/klayout-tools.pin`](../tools/klayout-tools.pin). The book's
[Layout cross-section import](../book/src/guide/layout-import.md) page has
the fields read, the checks made and the limits.

| Argument | Meaning |
|---|---|
| `LAYOUT` | the GDSII or OASIS file. Both calls to `klt polygons` read a private copy hashed during import |
| `--stack FILE` | the process stack (below) |
| `--region LEFT,BOTTOM,RIGHT,TOP` | the window to import, in micrometres, in the top cell's frame. Its edges must lie on the layout's database-unit grid |
| `--top CELL` | the top cell, when the layout has more than one |
| `--base FILE` | a run description with no `[target]` table: the beam or `[electron]` table, materials, physics, run and tallies |
| `--out FILE`, `-o` | the input file written. Relative data paths of the base are resolved against its directory |
| `--klt COMMAND` | the `klayout-tools` command, split on whitespace. Default `klt` |

**Process stack.** A TOML file of `[[stack]]` entries, one per film, listed
from the front surface into the depth, and an optional top-level `ignore`
list of `[layer, datatype]` pairs:

```toml
ignore = [[1, 1]]           # layers left out on purpose

[[stack]]                   # no `layer`: a blanket film over the window
material = "SiO2"
thickness_nm = 5.0

[[stack]]
layer = [1, 0]              # the (layer, datatype) that patterns this film
rule = "etch"               # "mask": material where the layer is drawn;
                            # "etch": material where it is not drawn
material = "Si"
fill = "SiO2"               # the rest of the film; vacuum without it
thickness_nm = 60.0
```

`material` and `fill` take the three forms of a layer's `material`.
`thickness_nm` must be finite and positive. `rule` is required with `layer`;
neither `rule` nor `fill` is allowed without it. Every layer with geometry in the
window must be named by a film or listed in `ignore`. Films are flat slabs:
film 0 starts at depth `x = 0` and each film starts where the one before it
ends.

**Frame.** Layout `X` becomes target `y` and layout `Y` becomes target `z`,
in nm from the centre of the window, so the beam enters at the window's
centre on the axis `y = z = 0`. The import fails if the generated solids
would move the entry point away from `(0, 0, 0)`. The centre may lie on an
edge or a corner of a pattern: a particle there is in the material it heads
into. A comment header records the
layout's path and SHA-256, the top cell, the database unit, the window, the
tool release and, for each layer, the merged polygon count and area.

**Errors.** The import exits non-zero without publishing an input file if
the stack is invalid, a mapped layer is absent, or a layer in the window
is neither mapped nor ignored. The message identifies the key (such as
`stack[1].thickness_nm`) or the layer (such as `1/0`). The importer also
rejects an off-grid window, a base with a `[target]` table, a target of more
than 100 000 convex pieces (counted once per film they pattern) or a generated
input that fails to resolve, including a beam entry point in vacuum. For an
electron point beam it also rejects a `landing_nm` in vacuum. It does not check
where the other electron beam profiles land: `lindhard run` stops at the first
electron that lands in vacuum.

The tool must match the pin and return a complete export with
`schema_version = 1` and `truncated = false` for the mapped layers.
The importer checks each polygon's exact grid area against its convex
pieces. It rounds each ring down to whole grid squares only when checking
the tool's reported area.

Example: [`../examples/layout/`](../examples/layout/).

## Input (TOML)

<!-- Rendered in the book (book/src/guide/input.md and output.md) between the anchors in this file. -->
<!-- ANCHOR: input -->
Units are in the key names: energies in eV (`_ev`), lengths in nm (`_nm`),
angles in degrees (`_deg`), densities in g/cm³. Every table rejects unknown
keys. The schema types are `lindhard::input` (shared with future front ends).

### `[beam]`

| Key | Default | Meaning |
|---|---|---|
| `ion` | required | Element symbol of the projectile (case-sensitive, `"As"`) |
| `mass_amu` | standard atomic weight | Projectile mass, u |
| `energy_ev` | one of `energy_ev` / `spectrum` | Incident energy, eV |
| `spectrum` | none | A weighted list of primary energies (a recoil/PKA spectrum), the `[[beam.spectrum]]` array below. Mutually exclusive with `energy_ev` |
| `tilt_deg` | 0 | Polar angle from the surface normal, `[0, 90)` |
| `azimuth_deg` | 0 | Azimuth of the incidence plane |
| `divergence` | none | Angular spread, the `[beam.divergence]` table below |

#### `[[beam.spectrum]]` (optional)

A primary-energy spectrum, for a cascade started from a recoil (a PKA
spectrum) rather than from a mono-energetic beam. Give exactly one of
`energy_ev` and `spectrum` (both, or neither, is an error naming `beam`).
Each entry is a line:

```toml
[beam]
ion = "Si"          # the beam species may be a target element (self-ion)
spectrum = [
  { energy_ev = 1000.0, weight = 3.0 },
  { energy_ev = 2000.0, weight = 1.0 },
]
```

| Key | Meaning |
|---|---|
| `energy_ev` | Line energy, eV; finite and positive |
| `weight` | Relative weight; finite and positive. Weights are normalised over the list, so `3, 1` means 75 % / 25 % |

The spectrum is discrete: no continuous or tabulated spectrum and no
interpolation. At least one line is required. Each history picks its line
with one uniform draw from a copy of its own random stream at word `2^64`,
disjoint from the transport draws and the divergence (`2^65`), thermal
(`2^66`) and lattice-shift (`2^67`) segments, so the choice does not depend
on the thread count and no other draw of the history moves. With a one-line
spectrum the run is therefore bit-identical to the same run with `energy_ev`.
Without the key nothing changes. The energy budget closes per history with
the drawn energy as the incident energy.

Checks that involve the beam energy use the lines: `physics.primary_cutoff_ev`
must be below the smallest line, and every line must lie inside the range of a
`[[stopping.tables]]` entry that serves the beam pair (the advisory stopping
validity warning fires if any line is outside). Static ion runs only: with a
`[dynamic]` target the key is an error (`beam.spectrum`); `[electron]` runs
have no such key.

**Recoil start.** A PKA enters with the beam's `tilt_deg`, `azimuth_deg` and
divergence like any primary; an isotropic or derived recoil direction, and
deriving a spectrum from a flux or cross sections, are not part of this key.
The beam species may equal a target element (e.g. Si into Si, as for the
isotopic self-ion beam under `[stopping]`); give that element's `e_d_ev`,
`e_b_ev` and `e_s_ev` under `[physics.energies]` as for any target element.

The summary's `physics.beam_spectrum` records the lines with normalised
weights and the stream segment (`stream_word`); the echoed `input.beam` is the
input as written. It is absent without the key and `format.version` stays 1
(see "Compatibility and extension").

#### `[beam.divergence]` (optional)

A finite angular spread of the ion beam about the nominal `tilt_deg` /
`azimuth_deg` direction. Absent: every primary has the nominal direction and
the run is bit-for-bit what it was before the table existed. Static ion runs
only; with a `[dynamic]` target it is an error (`beam.divergence`), and an
`[electron]` run has no such key (unknown key error).

| `model` | Width key | Meaning |
|---|---|---|
| `"gaussian"` | `sigma_deg` | Standard deviation of the angular deviation **in each of two orthogonal planes** through the nominal direction (the polar deviation is then Rayleigh distributed, with mean `sigma sqrt(pi/2)`). It is not a cone width. |
| `"uniform-cone"` | `half_angle_deg` | Directions uniform in solid angle out to the cone half-angle. |

Widths are finite and in `[0, 10]` degrees: the Gaussian law is a small-angle
(plane-angle) reading, and the inward conditioning below is documented for
small spreads only. The sampling laws are those of
`lindhard::ion::crystal::Divergence` (`docs/crystal-orientation.md`).

How it is applied. Each primary's direction is drawn once, at the entry point,
from the nominal direction and the history's own random stream, so it
applies to the primary from the start, including while it crosses an
amorphous screen layer before a crystal substrate; recoils keep their
collision-generated directions. The crystal orientation is built from the
nominal tilt and azimuth and does not move. The result is the **inward-
conditioned** distribution: a drawn direction that does not point into the
target (depth component not positive) is rejected and redrawn, at most 1000
attempts per primary, after which the run fails with an error instead of
hanging (for the accepted widths one draw is inward with probability about
one half or more, so this does not happen in practice). Near-grazing nominal
tilts and wide spreads therefore give a distribution truncated at the
surface, not the plain Gaussian or cone. The draws come from a copy of the
history's stream at word `2^65`, disjoint from the transport draws, the
thermal-vibration segment (`2^66`) and the lattice-shift segment (`2^67`), so
turning divergence on changes no other random draw, and results do not depend
on the thread count.

The summary's `physics.beam_divergence` records the resolved model, width
(`width_rad` and `width_deg`, with `width_kind` `sigma_per_plane` or
`cone_half_angle`), the incidence policy `inward-conditioned`, the attempt
bound and the stream segment; the echoed `input.beam.divergence` is the input
as written. Both are absent without the table, and `format.version` stays 1
(see "Compatibility and extension"). In Python, `Beam(...,
divergence_model="gaussian" | "uniform-cone", divergence_deg=...)` is the same
table. Example:
[`b_5keV_si_crystal_divergence.toml`](../examples/b_5keV_si_crystal_divergence.toml).

This is an input capability: it makes a finite-spread run possible and
reproducible. It is not an experimentally validated channeling prediction,
and it does not resolve the known deviations of the crystal model (#225).

### `[materials.<name>]`

Named materials, in the form of `lindhard::material::MaterialSpec`:

```toml
[materials.SiO2]
density_g_cm3 = 2.2                    # required for compounds
elements = [
  { symbol = "Si", atom_fraction = 1.0 },
  { symbol = "O", atom_fraction = 2.0, e_d_ev = 20.0, e_s_ev = 2.0 },
]
```

Each element takes `symbol` or `z`, `atom_fraction` or `mass_fraction`
(relative weights, normalised), and optional `e_d_ev`, `e_b_ev`, `e_s_ev`.
Defaults for the energies come from the element table where one is
tabulated; see `lindhard/src/material.rs`.

A gas target gives a state instead of a density:

```toml
[materials.N2]
gas = { pressure_pa = 101325.0, temperature_k = 300.0, molar_mass_g_mol = 28.0134 }
elements = [{ symbol = "N", atom_fraction = 1.0 }]
```

The mass density is the ideal-gas value `rho = P M / (N_A k_B T)`. Give
`molar_mass_g_mol` (the mass of a *molecule*) for anything but a monatomic
gas; it defaults to the mean atomic weight. `gas` together with
`density_g_cm3` is an error, as is a non-finite or non-positive pressure,
temperature or molar mass. The material reports `Phase::Gas`, which the
stopping model can read; nothing in the stopping model changes yet.

### `[target]`

```toml
[target]
substrate = "Si"            # optional semi-infinite substrate

[[target.layers]]           # finite layers, front to back
material = "SiO2"
thickness_nm = 10.0
```

A `material` (in a layer or as the substrate) is either a key of
`[materials]`, an element symbol (the pure element at its tabulated density),
or an inline material table with the same keys as `[materials.<name>]`. A
`[materials]` key wins over an element symbol of the same name. Without a
substrate the target has a back face and particles can be transmitted.

#### CSG solids: `[[target.solids]]`

Optional. Describes a laterally varying target as constructive solid
geometry: an ordered list of solids, each with a `material` (in the same
three forms as a layer's) and a `shape` selected by a `shape` key. Lengths
are in nm; `x` is depth from the front surface. `[[target.solids]]` may not
be combined with `[[target.layers]]`, `target.substrate`, `[target.voxels]`,
`[[target.meshes]]`, `[[crystal]]` or `[dynamic]`; every combination is an
error naming the key. See "Electron runs" below for the electron input rules.

```toml
[[target.solids]]
shape = "cuboid"            # the axis-aligned box [lo_nm, hi_nm]
material = "SiO2"
lo_nm = [0.0, 0.0, -500.0]
hi_nm = [40.0, 500.0, 500.0]

[[target.solids]]
shape = "cylinder"          # a finite cylinder with flat end caps
material = "Si"
base_nm = [100.0, 0.0, 0.0] # centre of the first end cap
axis = [1.0, 0.0, 0.0]      # any non-zero direction; normalised
radius_nm = 50.0
height_nm = 200.0

[[target.solids]]
shape = "half_space"        # { p : normal . p <= offset_nm }
material = "Si"
normal = [0.0, 0.0, -1.0]   # any non-zero direction; normalised
offset_nm = 100.0           # plane distance from the origin, nm
```

A `half_space` is unbounded on its own, so it must be bounded by a
combination; a lone one is an error:

```toml
[[target.solids]]
shape = "intersection"      # points inside every operand
material = "Si"
of = [
  { shape = "half_space", normal = [0.0, 0.0, -1.0], offset_nm = 100.0 },
  { shape = "cuboid", lo_nm = [0.0, -50.0, -50.0], hi_nm = [200.0, 50.0, 50.0] },
]
```

The other combinations are `union` (`of`, at least one operand) and
`difference` (`keep` and `cut`; points inside `keep` and not inside `cut`),
whose operands are the same shapes. Invalid values (a non-finite or
inverted box, a zero axis or normal, a non-positive radius or height) are
errors naming the offending key.

**Listing order is priority order.** One region is one top-level solid, in
the order listed; where solids overlap, the first listed owns the space, so
a mask listed before the block it patterns cuts into it (the
[`b_5keV_si_masked.toml`](../examples/b_5keV_si_masked.toml) example). Two
solids of the same material share one material index: crossing between them
is not an event.

**Beam entry.** The beam enters at the centre of the front face of the
scene's bounding box. If no solid contains that point, resolution is an
error naming `target.solids`; reshape the scene (or make the first solid
cover the point) to run it.

**Lateral escapes.** Unlike a layer stack, a solid target has lateral
vacuum faces, and a particle can leave through one. Such escapes count in
the energy budget (`results.energy_budget_ev_per_ion` reports the lateral
energy), but `escape_spectra.csv` records front and back escapes only; a
side escape appears in no spectrum. An electron run reports them as
`results.fates.escaped_side` and `escaped_side_ev` of its budget, and
`electron_escape_spectra.csv` likewise records front and back escapes only. Size the target so that side escapes do
not matter: make the solids wide enough that neither the beam's lateral
straggle nor a cascade reaches a side face, and check that the budget's
lateral energy is zero.

#### Voxel grids: `[target.voxels]`

Optional. A box `[0, nx hx] x [0, ny hy] x [0, nz hz]` of equal voxels, `x`
the depth from the front surface. Ion and electron runs take the same table.
It may not be combined with any other target kind, `[[crystal]]` or
`[dynamic]`; every combination is an error naming the key.

| Key | Default | Meaning |
|---|---|---|
| `dims` | required | voxel counts `[nx, ny, nz]` |
| `spacing_nm` | required | voxel edge lengths `[hx, hy, hz]`, nm |
| `boundary_y`, `boundary_z` | `"vacuum"` | `"vacuum"` (a particle leaves) or `"periodic"` (it re-enters at the opposite face). The `x` faces are always vacuum |
| `materials` | required | the palette: each entry in one of the three forms of a layer's `material` |
| `cells` | all `0` | the palette index of every voxel, `nx ny nz` entries, voxel `(i, j, k)` at `i + nx (j + ny k)` (`x` fastest) |
| `boxes` | none | `[[target.voxels.boxes]]`: `material` (palette index) for the voxel indices `lo <= (i, j, k) < hi`, painted in order over `cells` |

Every voxel holds a material; there is no empty voxel. This example is a
100 nm Si block with a carbon cap over half of it:

<!-- tested: target-voxels -->
```toml
[target.voxels]
dims = [20, 4, 4]
spacing_nm = [5.0, 25.0, 25.0]
boundary_y = "periodic"
materials = ["Si", "C"]

[[target.voxels.boxes]]     # the first two slices, in the half z < 50 nm
material = 1
lo = [0, 0, 0]
hi = [2, 4, 2]
```

**Size limit.** Every voxel is a region: it has its own accumulators in every
tally held in memory, its own entry in the per-region results and its own
record in the summary's `target[]`. A grid may have at most 10 000 voxels,
and an ion run also needs `voxels * tally.depth_bins <= 4 000 000` (with the
default 1000 depth bins, 4000 voxels). Both are checked from `dims` before any
cell is allocated, and exceeding one is an input error naming
`target.voxels.dims`.

Each voxel's records also repeat its material's names and, for an electron run,
its table identities and provenance text. Their total is bounded too (32 MiB of
material records; 128 MiB of electron table metadata), so a grid close to the
voxel limit with very long names or provenance is refused before transport.

**Beam entry** is the centre of the front face, `(0, ny hy / 2, nz hz / 2)`.
The grid starts at the origin, so lateral positions in the outputs
(`ions.csv`, the lateral and radial tallies, `[tally.voxel]` coordinates) are
in the grid's frame and are **not** measured from the entry point, unlike a
layer stack, whose beam enters at `(0, 0, 0)`. An electron run's per-region
radial scores are measured from the entry point.
An ion run's `results.range.lateral_y`, `lateral_z` and `radial` (and
`export-srim`'s lateral and radial columns) are therefore offset by the entry
point's `y` and `z`. The same holds for solids and meshes whose bounding box
is not centred on `y = z = 0`.

**Masses.** With `[tally.voxel]`, `damage_export.csv` has `mass_kg` for each
tally voxel: the sum over the materials of the volume it shares with the
target times the material's density. The two grids need not be aligned. The
volume outside the target box, periodic images included, has no mass.

#### Triangle meshes: `[[target.meshes]]`

Optional. One entry per closed triangle-mesh solid, for ion and electron
runs, with the same combination rules as `[target.voxels]`. All keys are
required:

| Key | Meaning |
|---|---|
| `material` | as a layer's |
| `file` | a `.stl` (binary or ASCII) or `.obj` file, relative to the input file's directory |
| `unit_nm` | the length of one file unit, nm (`1.0` for a file in nm, `1000.0` for µm) |

<!-- tested: target-meshes -->
```toml
[[target.meshes]]
material = "SiO2"
file = "pillar.stl"
unit_nm = 1.0

[[target.meshes]]
material = "Si"
file = "block.obj"
unit_nm = 1000.0
```

Each mesh must be watertight and consistently oriented with outward normals
(a mesh of several shells: each outer surface facing outward, each enclosed
cavity inward);
a file that is missing, does not parse or fails this is an error naming
`target.meshes[i].file` and the path. Listing order is priority order, as for
solids (above), and one mesh is one region. The beam enters at the centre of the front
face of the scene's bounding box, which must lie in a mesh. Lateral escapes
are as for solids (above). Each file's path and SHA-256 are recorded in
`physics.mesh_files` of the summary. Meshes and solids have no voxel masses:
`mass_kg` is empty.

### `[physics]`

| Key | Default | Choices |
|---|---|---|
| `potential` | `"zbl"` | `zbl`, `kr-c`, `moliere`, `lenz-jensen` |
| `screening_length` | paired with the potential | `universal`, `firsov`, `lindhard` |
| `stopping` | `"lindhard-scharff"` | `lindhard-scharff`, `bethe-bloch`, `equipartition-ls-or`, `srim`, `none` (see below) |
| `free_path` | `"constant"` | `constant`, `energy-dependent` |
| `min_cm_angle_deg` | none | Required with, and only with, `energy-dependent` |
| `straggling` | `"none"` | `none`, `bohr`, `bohr-relativistic`: electronic energy-loss straggling of the free flights (see below) |
| `weak_collisions` | 0 | `0` to `3`: weak collisions beyond `p_max` per collision step (Moller and Eckstein, IPP 9/64 (1988)); `constant` free path only. See the `ion::bca` docs, "Weak collisions" |
| `primary_cutoff_ev` | required | The primary stops below this energy |
| `recoil_cutoff_ev` | required | Recoils stop below this; keep it below the smallest `E_s` |
| `follow_recoils` | `true` | Full cascades |
| `primary_surface_binding_ev` | 0 | Surface barrier for the beam species |
| `tuning` | `"none"` | Opt-in phenomenological calibration: the name of a versioned factor set (see below) |

`stopping = "none"` switches electronic stopping off: particles lose energy
only in nuclear collisions, and the energy budget's electronic terms are zero.
It is **not a realistic setting** for any target. It exists for like-for-like
transport comparisons against codes run with their electronic stopping off
(the `*_nuclear` level-2 problems, [`validation.md`](validation.md)) and for
nuclear-only studies. It has no energy range, so no validity warning is ever
raised for it; `physics.models` lists it as `none`, with nothing for Bragg
additivity to sum unless `[stopping]` tables are given.

**`straggling` (opt-in electronic energy-loss straggling).** With the default
`"none"` every free flight loses exactly the mean electronic loss.
`"bohr"` (or `"bohr-relativistic"`) draws the fluctuation of the electronic
loss from a Gaussian with the Bohr (1948) variance, Bragg-added over the
layer's composition; the effective charge is the bare form. The draw is made
once per accumulated path segment, not per free flight: each flight still
loses its mean, and adds its mean and its Bohr variance to the particle's
pending segment, and when the segment's mean loss has grown to 4 standard
deviations (or the particle stops, escapes or reflects), one deviation of
the segment's accumulated standard deviation is drawn and applied. Bohr's
variance is linear in path length, so a segment's accumulated variance is
exactly Bohr's variance for the segment — the published result per unit
path length — while the cadence never samples the Gaussian where it does
not apply (a single flight of the constant free path, `lambda = N^(-1/3)`,
sits a small fraction of its standard deviation above zero, where a
truncated Gaussian biases the mean badly: the per-flight sampling this
replaced measured the mean electronic loss inflated about 2.5x in amorphous
C, 2.8x in amorphous Si and 3.7x on crystal Si lattice flights, with the
transmitted variance depressed to about 0.42 of the Bohr value). At the
closing criterion a draw falls below zero with probability `Phi(-4) ~
3.2e-5`, so the safety clamp of the deviation to `[-mu_acc, E]` — which
keeps every history's energy exact and non-negative — is essentially
inactive and the mean loss stays unbiased. That statement covers a segment
closed at the criterion: a history whose transport ends before its segment
does — an ion stopped in a layer thinner than the closing distance — draws
its only deviation from a partial segment that can sit closer to zero than
4 standard deviations, and there the clamp biases the history's mean loss
upward. The deviation is tallied on the
flight that closes the segment (the fluctuation is localized at the
segment's end rather than spread along it), and layer boundaries do not
close a segment, so thin layers do not reintroduce short segments. Crystal
regions sample on lattice flights through the same segments and carry no
warning of their own. Draws come from each history's own stream, so
results stay deterministic at any thread count; a default run draws
nothing and is unchanged. Bohr is a high-energy model, `v >> v0
Z1^(2/3)`, and an overestimate below about 1 MeV/u
([stopping models](stopping-models.md)); `lindhard check` warns when the
beam energy sits below that floor. Corrections beyond Bohr (Chu;
Yang-O'Connor-Wang) are declined, and models beyond Bohr stay with #638.

`[physics.energies.<symbol>]` sets `e_d_ev`, `e_b_ev` and/or `e_s_ev` for that
element in every layer that contains it, after (so overriding) the
material's own values. An element with no tabulated default and no value set
is an error naming the layer and the key to set.

**`tuning` (phenomenological calibration, not a published model choice).**
`"none"` or omission leaves the physics and the echoed input exactly as
without the key. A named set scales the surface binding energy `E_s` by a
per-element factor fitted to measured data. Rules: the factor multiplies the
*resolved* `E_s` (an explicit `[physics.energies]` or material value if given,
else the elemental default), once per layer, after overrides; the global
element table and the collision algorithm are untouched. The pilot supports
static ion runs on single-element layers only, with a beam species the set
was fitted for and target elements the set lists; compounds, `[dynamic]`
targets, other beams, unlisted elements and unknown set names are rejected
with a `physics.tuning` error. A beam energy outside the set's fitted range,
or a tilted beam, runs with a warning (an extrapolation). `summary.json` then
has `physics.tuning` with the set, its version and provenance, and per layer
the original `E_s`, the factor and the effective `E_s`. Tuned results must be
reported next to, never in place of, untuned ones.

Shipped sets (fit record and held-out scores: `docs/data-provenance.md`,
"Tuning factor sets"; a new version ships under a new name):

| Set | Beam | Elements | Fitted energies | Fitted under |
|---|---|---|---|---|
| `es-sputter-ar-v1` | Ar | Si, Cu, Ag, Au | 196 to 10020 eV, normal incidence | the matched level-3 sputter settings (`docs/validation.md`, section 3) |

The factors are a calibration of yields under those settings; other settings
(potential, `E_d`, cutoffs, weak collisions) were not part of the fit, and
the set does not claim better accuracy for them.

### `[stopping]`

Optional. Supplies user stopping tables for the electronic stopping of
particular (ion, target element) pairs.

```toml
[stopping]
tables = ["tables/b_in_si.toml", "tables/p_in_si.toml"]
```

| Key | Default | Meaning |
|---|---|---|
| `tables` | none | Paths of table files, one per pair |
| `srim_data` | none | Path of an SRIM coefficient file; required with, and only with, `physics.stopping = "srim"` |

**`stopping = "srim"`.** SRIM-data-sourced stopping: the published
five-coefficient fit (see `docs/stopping-models.md`) evaluated with
coefficients read from the `srim_data` file (format
`lindhard-srim-coefficients/1`, one `[[row]]` per (ion, target element) pair,
each with a non-blank `citation`). A query for a pair with no row, or outside
the row's `e_min_kev_per_u..e_max_kev_per_u`, is an error, never an
extrapolation. The run record's model list names the file and its citations,
and `summary.json` has `physics.srim_data` with the file's `path` (as
written), `resolved_path` (absolute where possible) and `sha256` of its bytes,
so a result identifies the exact coefficients it was produced from. The key is
absent without `stopping = "srim"`.
Agreement with SRIM is consistency, not independent validation. User
`tables` still take precedence for the pairs they declare. The full coefficient
data is entered in issue #633; until then supply a file.

Absent, the input means what it always meant (`format.version` is unchanged
and nothing is echoed).

**Table file.** The `lindhard::ion::stopping::table::StoppingTable` format:

```toml
provenance = "Author, Journal vol, page (year), Table N"   # required
ion_z = 5
ion_mass_amu = 11.0093            # optional; default: standard atomic weight
target_z = 14
energy_ev = [1.0e2, 1.0e3, 1.0e4]                 # strictly increasing, eV
stopping_ev_1e15_cm2 = [10.0, 30.0, 60.0]         # eV 1e-15 cm^2 per atom
```

Interpolation is piecewise linear in ln S versus ln E. `provenance` is
mandatory (data without an origin is not admitted). Tables from any source,
SRIM and ICRU included, are admissible; the provenance names the source (book
edition, table and page, or program, version and file).

**Paths.** A relative path resolves against the directory of the input file
(not the current directory). The echoed input keeps the path as written.

**Composition with `[physics] stopping`.** A table replaces the
`[physics] stopping` model for exactly the pair it declares (`ion_z`,
`target_z`), including recoils of that species when `follow_recoils` is on.
Every other pair uses the `[physics] stopping` model. A pair with a table is
never silently served by the model: a query outside the table's energy range,
or for a different ion mass, is an error that stops the run. Nothing is
extrapolated. Declare each pair once. A table for a pair that cannot occur
in the run (including a table for a target element's recoils when
`follow_recoils = false`) is accepted with a warning that it is unused.

**Recoil species.** Tables are keyed by (`ion_z`, `target_z`) only, so with
`follow_recoils = true` a table whose `ion_z` is a target element also serves
every recoil of that element. Recoils carry the standard atomic weight and are
followed down to `physics.recoil_cutoff_ev`, so such a table is checked up
front against both: its `ion_mass_amu` must be the standard weight, and it
must start at or below `recoil_cutoff_ev`; either failure is an error. A
consequence is that an isotopic self-ion beam (e.g. `beam.mass_amu = 27.9769`
for Si into Si) cannot take a table for its own pair while recoils are
followed: drop the table, use the standard weight, or set
`follow_recoils = false`. A recoil-species table that ends below the largest
energy the beam can transfer to that element warns. Tables cannot be combined with
`stopping = "equipartition-ls-or"` (that mode carries its own
Lindhard-Scharff/Oen-Robinson loss and would ignore them). They can be
combined with `stopping = "none"`: the declared pairs use their tables and
every other pair has no electronic stopping. That is coherent but easy to
misread, so check `physics.models` (it lists both `none` and each
`user-table`).

**Errors** name the field (`stopping.tables[0]`): an unknown key in
`[stopping]`, a missing or unreadable file, invalid table contents (including
a missing `provenance`), a duplicate pair, a table whose ion mass differs from
the beam ion's, a table whose range does not contain the beam energy, and the
recoil-species checks above. A
table that starts above `physics.primary_cutoff_ev` warns, because the run
fails if a projectile slows below it.

**Provenance in the output.** Tables are user data, so the run records them.
`summary.json` has `physics.stopping_tables`, one entry per table: `path` (as
written), `resolved_path` (absolute where possible), `sha256` of the file's
bytes, the table's `provenance` string, `ion_z`, `ion_mass_amu`, `target_z`
and the energy range. `physics.models` lists each as `user-table` with the path
and provenance as its source. The key is absent without `[stopping]`.

### `[[crystal]]` (optional)

Optional. Runs the named stack layers on an explicit cubic lattice (the
engine's crystal flight model, `Bca::with_crystal`) instead of the amorphous
random-target model. Every layer not named stays amorphous; absent, the input
means what it always meant and nothing is echoed. One entry per crystal;
several entries give different lattices or orientations in different layers.

```toml
[beam]
ion = "B"
energy_ev = 5000.0
tilt_deg = 7.0        # the crystal's tilt
azimuth_deg = 22.0    # the crystal's twist, from `reference` towards n x r

[[crystal]]
layers = [0]            # stack layer indices; the substrate is the last one
preset = "Si"           # "Si", "Ge", "GaAs" or "3C-SiC"
normal = [0, 0, 1]      # (hkl) of the surface; the inward normal
reference = [0, 1, 0]   # [uvw] in the surface plane: the zero of the azimuth
wafer_rotation_deg = 0.0

[crystal.thermal]       # optional; absent: a static lattice
temperature_k = 300.0
# debye_temperature_k = 640.0
```

| Key | Default | Meaning |
|---|---|---|
| `layers` | required | Indices into the stack, front layer first, the substrate last (the `index` of `physics.target`). Each layer may belong to one crystal |
| `preset` | required | Cubic lattice with a cited lattice constant (`docs/crystal-orientation.md`, `docs/data-provenance.md`) |
| `normal` | required | Miller indices `(hkl)` of the surface plane (inward normal), integers, not all zero |
| `reference` | required | Direction `[uvw]` in the surface plane (`h u + k v + l w = 0`). It is lab `+y` at zero wafer rotation; there is no hidden default zero for the azimuth |
| `wafer_rotation_deg` | 0 | Rotation of the wafer about the surface normal |
| `thermal.temperature_k` | none | Debye-model vibration at this temperature; sets the vibration amplitude only (no thermal expansion) |
| `thermal.debye_temperature_k` | the preset's cited value | Debye temperature |
| `p_max_nm`, `q_max_nm`, `search_length_nm` | engine defaults | Search parameters (`ion::bca::crystal`, "Choice of the search parameters"): largest partner impact parameter (nearest-neighbour distance), simultaneous-collision window (5 % of it) and search segment length (lattice constant; speed only) |

**Angles.** `beam.tilt_deg` and `beam.azimuth_deg` are the engine's tilt and
twist; there is no second beam direction. Tilt is the polar angle from the
inward surface normal, azimuth is measured in the surface plane from
`reference` towards `n x reference`; `docs/crystal-orientation.md` states the
full convention and a worked example.

**Checks (`lindhard check` and `run`, before transport).** Errors name the
key (`crystal[i].normal`, `.reference`, `.layers`, `.preset`,
`.thermal.temperature_k`, ...): a zero or non-integer index triple, a
reference not in the surface plane, a layer that does not exist or is already
assigned, a preset whose elements are not in the layer's material or whose
atom density differs from the lattice's by more than 5 %, and a non-positive
search length. Materials are checked too: `gas` together with `density_g_cm3`, and a
non-finite or non-positive `gas.pressure_pa`, `gas.temperature_k` or
`gas.molar_mass_g_mol`, are errors naming the key. Unsupported combinations are errors, never a silent amorphous
fallback: a `[dynamic]` target, an `[electron]` run, `physics.free_path` other
than `"constant"`, `physics.weak_collisions > 0`, and `physics.tuning` (the
only set was fitted for amorphous runs). `physics.stopping =
"equipartition-ls-or"` is allowed with a warning: its local Oen-Robinson loss
has constants that are not verified against the paper.

**Output.** `summary.json` gains `physics.crystal`, one object per crystal in
input order, exactly as the engine reports it (`Bca::crystal_metadata`):
`regions`, the lattice constant and its temperature, `normal_hkl`,
`reference_uvw`, `tilt_rad`, `twist_rad`, `wafer_rotation_rad`, the resolved
search parameters `p_max_m`, `q_max_m`, `search_length_m` (metres), `thermal`
(its input, the per-species RMS displacement, the search margin and the
sampling rule) and, when it applies, `electronic_constants_unverified: true`.
`physics.models` gains a `crystal transport` entry. An amorphous input gets
neither. `format.version` stays 1: the key is an addition (see "Compatibility
and extension").

**Scope and caveats.** Static, layered ion targets with the cubic presets
only; hexagonal lattices, custom cells and dose-dependent crystal damage are
not exposed (beam divergence is: see `[beam.divergence]`). This is an interface to the existing engine,
not a validation: the known deviations of its channeled ranges are tracked
separately (issue #225) and nothing here claims they are resolved.
Examples: [`b_5keV_si_crystal.toml`](../examples/b_5keV_si_crystal.toml) and
[`as_50keV_sio2_on_si_crystal.toml`](../examples/as_50keV_sio2_on_si_crystal.toml)
(an amorphous oxide over a crystal substrate); neither is a validated
prediction.

### `[dynamic]` (optional)

Makes the run fluence-dependent: the target composition is updated as the
fluence builds up (sputter erosion, build-up of implanted atoms). Without the
table nothing changes: the run, its output files and its bytes are those of a
static run. The model, its conventions and its limits are in
`lindhard::ion::dynamic` and the book chapter on dynamic composition.

`run.ions` is the number of histories of the **whole** run and
`fluence_cm2` the fluence they represent, so each ion stands for
`fluence_cm2 / run.ions` ions/cm². The ions are delivered in steps; after each
step the grid is updated from that step's events (a recoil is subtracted where
it is created and added where it stops, a stopped beam ion is added, an
escaped atom is a loss; the substrate is an immutable reservoir) and relaxed.
Primary `i` of the run always uses the random stream `(seed, i)`, whatever the
step sizes and thread count.

| Key | Default | Meaning |
|---|---|---|
| `fluence_cm2` | required | Total fluence of the run, ions/cm² |
| `ions_per_step` | required | Ions per step; with `max_change`, the largest and first step |
| `max_change` | absent (fixed steps) | Adaptive steps: largest relative composition change of a slab per step, the largest absolute change in atoms/m² of one element in one slab, divided by that slab's atoms/m². A larger step is discarded and retried from the same first ion with fewer ions, which consumes no ions of the run; the step doubles again after a step below half the bound |
| `min_ions_per_step` | 1 | Adaptive only: the smallest step. At this size a step is accepted whatever its change, and a removal beyond what a slab holds is capped at what it holds (`clamped` column). A fixed run that removes more than a slab holds fails, naming the slab: use smaller steps or `max_change` |
| `slab_nm` | one slab per layer | Split each finite layer into equal slabs at most this thick; the composition is tracked per slab |
| `relaxation` | `"ideal-mixing"` | How thickness follows inventory: `"ideal-mixing"` (additive atomic volumes) or `"fixed-number-density"` |
| `number_density_cm3` | none | Total atom density, atoms/cm³; required with `"fixed-number-density"` |
| `atomic_volume_nm3.<Sym>` | elemental solid volume from the element table | Atomic volume, nm³/atom, per element (ideal mixing). Required for an element with no tabulated solid density (a gas) |
| `energies.<Sym>` | `[physics.energies.<Sym>]`, then element defaults | `e_d_ev`, `e_b_ev`, `e_s_ev` of an element that enters the target during the run (the beam species, for example). Elements already in a layer keep that layer's energies |
| `erosion` | `false` | Sputter erosion: sputtered atoms are removed from the front of the target (slab 0 first, then deeper slabs) instead of from the slab where they were displaced, and the surface recedes. Must be a boolean |
| `retention_limit.<Sym>` | none (off) | Retention limit of an implanted species: the largest atom fraction of that element a slab may hold, in (0, 1). Atoms above it are re-emitted: removed from the slab and from the target. No default value is supplied. Written as a `[dynamic.retention_limit]` table, e.g. `As = 0.05` |

With `erosion = false` the front surface stays at `x = 0`: swelling moves the
interior interfaces and the back face of the slabs, not the front surface (the
`surface_nm` column is that fixed frame, always 0). With `erosion = true` the
lost thickness is removed from the front and the grid is re-anchored so the
current surface is again `x = 0`; `surface_nm` is then the cumulative recession
`R` in nm and a depth `x` in the output is `x + R` in the original frame. The
recession of a step is the volume of the removed atoms per area under the
chosen `relaxation` (`sum Z removed_Z v_Z`, or `sum removed / n`), and removal
equals the sputtered counts per element, so no atom is created or lost. If a
step sputters more of an element than the slabs hold, the excess is not
removed and the element is counted in the `clamped` column. With a substrate,
atoms sputtered from the substrate remove nothing from the slabs, so the
recession falls short of `Y F / n` once the film is thin.
With a `retention_limit` the excess over the limit is removed after each step
(model and assumptions: the book's dynamic-composition page); the steps file
gains `cum_re_emitted_atoms_per_cm2_<Sym>` columns, the atoms/cm² re-emitted so
far per element. Without one the output is unchanged.
`dynamic_summary.json` totals gain `recession_nm` only with erosion on. Depths
in the output are measured from the front surface of that step. A dynamic run
needs `E_d` for every element that can occur, including the beam species. The Python bindings run static inputs only.

### `[run]`

| Key | Default | Meaning |
|---|---|---|
| `ions` | required | Number of primary histories |
| `seed` | required | Run seed |
| `threads` | all cores | Worker threads; does not affect results and is not echoed |

### `[tally]`

| Key | Default | Meaning |
|---|---|---|
| `depth_bin_nm` | 1 | Bin width of the stopped-primary depth profile |
| `depth_bins` | 1000 | Number of bins; the last also collects everything deeper |
| `per_ion` | `true` | Write `ions.csv` |
| `lateral_bin_nm` | 1 | Bin width of the lateral and radial profiles of stopped primaries, measured from the beam axis (below) |
| `lateral_bins` | 100 | Bins per side of the beam axis: `y` and `z` span `[-lateral_bins * lateral_bin_nm, +lateral_bins * lateral_bin_nm)` nm, the radial distance `[0, lateral_bins * lateral_bin_nm)` nm |
| `escape_energy_max_ev` | beam energy | Upper edge of the escape-energy spectra, eV (from 0) |
| `escape_energy_bins` | 100 | Escape-energy bins |
| `escape_polar_bins` | 30 | Polar-angle bins over `[0, 90)` degrees from the outward surface normal |
| `dual_pearson` | `false` | Also fit a dual-Pearson profile to the depth histogram |
| `voxel` | absent | A `[tally.voxel]` table: also write the per-element 3D voxel tally (below) |

`[tally.voxel]` takes `origin_nm` (corner of the first voxel, `[x, y, z]`),
`spacing_nm` (voxel edge lengths) and `dims` (voxel counts), all three-element
arrays; `x` is the depth and positions are geometry coordinates, not offsets from the
beam axis (below). It is accepted for
static ion runs only. Events outside the grid are summed in the file header,
never dropped.

**Beam axis.** The lateral and radial results of stopped primaries are measured
from the line along `x` through the point where primaries start: `y = z = 0` for
a layer stack, the centre of the front face of the scene box for
`[[target.solids]]`. This covers `results.range.lateral_y`, `lateral_z` and
`radial`, `lateral_profile.csv`, and the lateral and radial ranges of
`export-srim` (`RANGE.TXT`, `LATERAL.txt`). `summary.json` records the axis as
`results.range.beam_axis_nm = [y0, z0]`. Positions stay in geometry
coordinates: `ions.csv`, the voxel tally, and the per-particle `Y(A)`, `Z(A)` of
`BACKSCAT.txt` and `TRANSMIT.txt`. A run made before the axis was recorded
exports as before for a layer stack; for another target `export-srim` leaves the
lateral and radial values out and says so.

The depth grid (`depth_bin_nm`, `depth_bins`, from the front face) is shared by
the range histogram, the dual-Pearson fit and the defect profiles. Particles
outside any grid are counted in explicit underflow and overflow entries, never
dropped. Every count and per-ion value is for the same incident ions.

### Electron runs (`[electron]`)

An input with an `[electron]` table runs the low-energy electron engine
(`lindhard::electron::transport`) instead of the ion BCA, with the full
electron tally (`lindhard::tally::FullElectronTally`). It exposes what the
library does and adds no physics; every choice and every data provenance is
written to the output, so a result can be reproduced from its own header. The
schema types are `lindhard::input::electron`. `[materials]` and `[target]`
are the ion run's tables (above); `[beam]`, `[physics]`, `[stopping]`,
`[tally]` and `[dynamic]` are not accepted. `[target]` may be a
`[[target.solids]]` scene instead of a layer stack (two rules, below).
Example: [`../examples/electron/e_10keV_si.toml`](../examples/electron/e_10keV_si.toml).

```toml
[electron.beam]
energy_ev = 10000.0

[electron.transport]
cutoff_ev = 1.0
cutoff_reference = "vacuum-level"
secondaries = "kieft-bosch"
boundary = "step-barrier"

[electron.elastic]
potential = "thomas-fermi-yukawa"

[electron.inelastic]
model = "penn-single-pole"

[electron.materials.Si]
optical_elf = "si_elf.toml"
band = { kind = "insulator", valence_band_width_ev = 10.0, band_gap_ev = 2.0, affinity_ev = 3.0, provenance = "..." }

[target]
substrate = "Si"

[run]
histories = 1000
seed = 1
```

**`[electron.beam]`**

| Key | Default | Meaning |
|---|---|---|
| `energy_ev` | required | Kinetic energy of the primaries, eV: the vacuum energy with `boundary = "step-barrier"`, the energy inside the first layer otherwise |
| `tilt_deg` | 0 | Polar angle from the surface normal, `[0, 90)` |
| `azimuth_deg` | 0 | Azimuth of the incidence plane |
| `landing_nm` | `[0, 0]` | Landing point `[y, z]` of the beam centre on the front face, nm |
| `profile` | point | `[electron.beam.profile]`, lateral profile about the landing point (below) |
| `divergence` | none | `[electron.beam.divergence]`, the same table as the ion beam's `[beam.divergence]` (`gaussian` with `sigma_deg`, or `uniform-cone` with `half_angle_deg`; at most 10 degrees) |

Primaries start on the front face (just outside it with the step barrier) at
the landing point, which defaults to `y = z = 0`. `[electron.beam.profile]`
selects the lateral profile by `model`: `point` (the default: every primary
lands at the landing point), `gaussian` (`sigma_nm`, the standard deviation of
each of `y` and `z`), `disc` (`radius_nm`, uniform in area) or `rectangle`
(`width_y_nm`, `width_z_nm`, full widths, uniform). Sizes must be positive. Each
history draws its start position, then its direction, from its own random
stream, so results do not depend on the thread count. Divergence is conditioned
on directions into the target, as for ions. The default (a point beam, no
divergence) draws no extra random numbers, so existing inputs give identical
results for a fixed seed. Through the library, use
`Transport::run_beam` with a `BeamSpread`; `Transport::run` is the point beam.
The slab has no lateral edge, so a spot is never partly off the face here.

**`[electron.transport]`** (`lindhard::electron::transport::TransportConfig`)

| Key | Default | Choices |
|---|---|---|
| `cutoff_ev` | required | An electron stops below this energy |
| `cutoff_reference` | `"band-bottom"` | `band-bottom`; `vacuum-level` (the threshold is `U + cutoff`: electrons that can no longer leave are not followed) |
| `escape_rule` | `"both-faces"` | `both-faces`; `front-only` (the back face absorbs) |
| `max_events` | 10000000 | Collision and reflection cap per electron |
| `secondaries` | `"off"` | `off`; `kieft-bosch` (Kieft and Bosch 2008) |
| `instantaneous_momentum`, `momentum_conservation` | `true` | Options of `kieft-bosch`; an error with `off` |
| `boundary` | `"transparent"` | `transparent`; `step-barrier` (inner-potential step with quantum transmission and refraction; a layer stack only, see below) |
| `quantum_transmission`, `refraction` | `true` | Options of `step-barrier`; an error with `transparent` |

**`[[target.solids]]` in an electron run.** `[target]` may name a CSG scene
(`[[target.solids]]`, above) instead of a layer stack. The schema, the
listing order (priority) and the beam-entry rule are the ion run's, and the
scene is resolved by the same code: together with `[[target.layers]]` or
`target.substrate` it is an error naming `target.solids`, and a scene whose
front-face centre lies in vacuum is an error naming `target.solids` too. The
scene runs through `Transport::on_geometry`, with the following input rules:

- `electron.transport.boundary` must be `"transparent"` (the default). The
  surface barrier is applied to the face normal of a layer stack, which the
  faces of a scene do not have; any other choice is an error naming
  `electron.transport.boundary`. The beam energy is the energy inside the
  solid where each primary lands and must exceed that material's stopping
  threshold. This check also applies to direct exposure shots.
- `[electron.tally.dose]` is an error naming `electron.tally.dose`: the dose
  is per layer of a stack (its thickness and areal mass, its interfaces),
  which a solid's region has none of.
- `[electron.tally.exposure]` shifts deposits under the assumption of a
  laterally uniform target. A solids target rejects this tally at `check`.
  Use `exposure --direct` to transport shots on the actual scene.
- `[electron.bremsstrahlung]` requires a layer stack to tally photon deposits
  per layer. A solids target reports an error naming `electron.bremsstrahlung`.

`[target.voxels]` and `[[target.meshes]]` (above) follow the same rules
in an electron run. Solids, voxels and meshes using the same material key
share its electron tables; one region is one voxel or one mesh.

Everything else is as for a stack, with the regions in place of the layers:
one region per top-level solid, in listing order. Solids using the same material
key share electron tables and retain separate tally rows. Different material
keys can carry different electron data even when their compositions match.
Radial tallies measure distance from the depth axis through the scene entry
point. The beam landing offset is relative to that point. A sampled landing or
direct shot outside the target returns an error.
`physics.target` names them (the solid's `x` extent in place of a layer's
faces; `physics.transport.layers[].front_m` and `back_m` are `null`), and
`results.deposition.per_layer_ev`, `results.damage.layers`,
`results.table_coverage` and `results.charge.per_layer` are per region. A
scene has lateral vacuum faces: an electron that leaves through one is a side
escape, in `results.fates.escaped_side` and in the energy budget
(`escaped_side_ev`), and in no spectrum. Size the scene so that side escapes
do not matter, and check the budget. Example:
[`../examples/electron/e_10keV_si_masked.toml`](../examples/electron/e_10keV_si_masked.toml).
`lindhard exposure --direct` takes such a target as well ("Direct mode").

**`[electron.elastic]`**

| Key | Default | Choices |
|---|---|---|
| `model` | `"mott"` | `mott`: Mott cross sections from radial-Dirac partial waves, independent-atom additivity (`electron::elastic::table`) |
| `potential` | required | `thomas-fermi-yukawa`: the Thomas-Fermi Yukawa **stand-in**; `salvat-dhfs`: the Salvat et al. (1987) DHFS potentials (Table I coefficients, Z = 1..92; `data-provenance.md`) |
| `exchange` | `false` | Furness-McCarthy exchange correction |
| `correlation_polarization` | absent (off) | A table: `polarizability.<Sym> = { bohr3 = ..., source = "..." }` for every target element (the source is required), optional `b_pol_squared` (absent: Seltzer's rule, which needs every table energy above 50 eV) and `outer_radius_bohr` (50) |

The corrections are solved per grid energy with the chosen potential's own
Poisson density: the stand-in's, or the DHFS density of Salvat et al. (1987)
Eq. (12) (`AtomicElastic::compute_corrected`); the elastic table's `model` and
`provenance` strings name them and every polarizability with its source.

**`[electron.inelastic]`**

- **`model`** (default `"penn-single-pole"`): `penn-single-pole`, `penn-full`, `mermin-melf` (`electron::inelastic::PennAlgorithm`). The full Penn and Mermin models integrate numerically and build tables far more slowly. The single-pole model's mean free path is much longer than the other two below about 30 eV (Al: up to 23 times), which inflates the secondary yield; see `electron::inelastic::penn`, "Low energies" (#173)
- **`fermi_energy_ev`** (default 0): Fermi energy of the model, eV, for the inelastic tables of materials **without** a `band`: the table is on the model's own axis (energy above the model's Fermi level, losses up to that energy). Must be 0 if any material has a `band` (a nonzero value is refused): see below

**Energy axis of the inelastic table.** The transport reads a table at the
electron's kinetic energy `E` above the band bottom of its layer. For every
material with a `band` the inelastic table is built on that axis, with the
model's Fermi energy taken from the band: the row at `E` is the model's at
`E - E_F`, so the kinematics use `E` and no loss exceeds `E - E_F`. `E_F` is
the band's minimum excitation energy: the Fermi energy of a metal
(`fermi_ev`, or the free-electron value), the conduction-band bottom
`valence_band_width_ev + band_gap_ev` of an insulator. Table energies at or
below it have no losses. This is the convention of the table compiler of
Nebula (`compile_full_imfp_icdf`, cstool commit `0c739eb`; see
`electron::inelastic::table`, "Energy axis", and `electron::transport`,
"Energy reference of the inelastic table"). `fermi_energy_ev` plays no part
for such a material, which is why it must be 0: adding it would count the
Fermi energy twice. A material without a `band` gets the table of the
model's own axis with `fermi_energy_ev`, read at `E` as it is.

*Migration.* Before this rule, `fermi_energy_ev` applied to every material
and tables ignored the band; losses beyond `E - E_F` were clamped by the
secondary model. An input with a `band` and a nonzero `fermi_energy_ev` now
fails, naming the key: remove the key. Results of runs with a `band` change
(see `CHANGELOG.md`).

**`[electron.tables]`**: one log-spaced energy grid shared by the elastic and
inelastic tables of every material. The inelastic table of a material with
a `band` holds extra rows besides (#339; "Grid for a material with a band",
below).

| Key | Default | Meaning |
|---|---|---|
| `min_energy_ev` | 10 | Lowest grid energy, eV |
| `max_energy_ev` | the beam energy (plus the largest inner potential with the step barrier) | Highest grid energy, eV |
| `points_per_decade` | 20 | Minimum points per decade |

The transport holds the rates of the first and last rows beyond the grid;
a grid that starts above the lowest stopping threshold or ends below the
largest possible energy warns.

*Grid for a material with a band (#291).* On the band-bottom axis the
inelastic rate is zero at `E_F` and climbs steeply above it (within the
first few eV, and for the Al single pole again at 15 to 17 eV), and the
transport interpolates it linearly between grid rows. None of 10, 20 or
40 points per decade resolves that region to 1 %; at 80 the Mermin tables
of Al and Si pass and the single poles still miss it. The largest relative
error of the interpolated `1/λ` over `E - E_F` = 2 to 20 eV (Al and Si,
400 eV inputs) is 4 to 75 % at the default 20 points per decade and 2 to
27 % at 40, depending on material and model; the single-pole model is
worse than Mermin. Full table in [`validation.md`](validation.md), "Table
grid above the Fermi level"; reproduce with
`lindhard-cli/examples/inelastic_low_energy.rs`, mode `rate`. The library
can add rows to the inelastic table from `E_F` upward
(`InelasticTableOptions::rate_refinement`, #339), which brings every one of
those tables to about 1 % at both the default grid and the grid of
`validation/experiments/se_yield.py`. **`lindhard run` uses it for the
inelastic table of every material with a `band`** (#339): every cell of the
grid overlapping `E - E_F` = 2 to 20 eV is bisected while the linear
interpolation of the rate misses the exact rate by more than 1 % at the
cell's quartiles, midpoint or estimated error peak. The table then has the
grid's rows and the added ones (a few tens: Al and Si, 5 to 25 rows at
these grids); `physics.materials.inelastic_table.energies` counts them. The
elastic table, and the inelastic table of a material without a band, keep
exactly the grid's rows. A denser grid is not needed for this region.

**`[electron.materials.<name>]`**: the electron data of each material the
target uses, keyed by the name the target gives it (a `[materials]` key or an
element symbol; an inline target material is an error in an electron run).
Every name the target uses needs an entry; an unused entry warns.

- **`optical_elf`** (default required): Path of an optical ELF file, relative to the input file's directory, in the `lindhard::electron::data::OpticalElf` TOML form (`material`, `provenance`, `energy_ev`, `elf`). It is read with that type's loader, so **a file without a provenance is refused**, as is any invalid table
- **`band`** (default none): Band parameters, required with `kieft-bosch`, `step-barrier` or `vacuum-level`: `{ kind = "metal", fermi_ev, work_function_ev, provenance }`, `{ kind = "insulator", valence_band_width_ev, band_gap_ev, affinity_ev, provenance }` or `{ kind = "free-electron-metal", valence_electrons_per_atom, work_function_ev, provenance }` (`lindhard::electron::boundary::BandStructure`; a blank provenance is refused). Either metal kind also takes an optional `valence_binding_ev`: the electron a valence loss liberates is bound that far below the Fermi level instead of at it, and a smaller loss frees none (`BandStructure::with_valence_binding_ev`; absent by default; its source belongs in `provenance`)
- **`phonon`** (default none (off)): Fröhlich LO-phonon channel, polar insulators only: `{ hbar_omega_ev, eps_static, eps_high_frequency, temperature_k, provenance }`, or `{ preset = "sio2-63mev" | "sio2-153mev", temperature_k }` (the library's cited SiO₂ values)
- **`polaron`** (default none (off)): Polaron trapping `C exp(-γE)`: `{ c_per_nm, gamma_per_ev, provenance }`
- **`mermin_fit`** (default none (the default fit)): Options of this material's Mermin oscillator fit, `mermin-melf` only: see below
- **`inner_shells`** (default none (valence only)): Inner-shell ionisation channels of this material, `penn-single-pole` only: see below
- **`e_pair`** (default none): Mean energy per electron-hole pair, `{ ev, source }`: `ev` positive, `source` a required non-blank citation (for example the Klein 1968 rule for a semiconductor, or a measured SiO₂ value). **No default is supplied.** Without it the summary reports the ionisation energy of the material's layers and no pair count. Post-processing only: transport does not read it

**`[electron.materials.<name>.mermin_fit]`** (`lindhard::electron::inelastic::MerminFitOptions`):
the `mermin-melf` model fits Drude-Lorentz oscillators to each material's
optical ELF (`fit_mermin_oscillators`) and extends them in momentum with the
Mermin dielectric function (Mermin, Phys. Rev. B 1, 2362 (1970); de Vera et
al., Int. J. Mol. Sci. 23, 6121 (2022)). This optional table sets the fit for
one material; without it the fit uses `MerminFitOptions::default()` and
results are unchanged. With any other `electron.inelastic.model` the table is
an error, since nothing would use it.

| Key | Default | Meaning |
|---|---|---|
| `oscillators` | 3 | Number of oscillators, 1 to 16 |
| `weighting` | `"relative"` | `relative`: residuals divided by `ELF + relative_floor · max ELF`, so the tails count; `uniform`: absolute residuals |
| `relative_floor` | 0.01 | The floor of `relative`, in `(0, 1]`; an error with `uniform` |

The starting point and the iteration cap of the fit are not exposed. The fit
is recorded, oscillator by oscillator, in the inelastic table's `model`
string; the fit also reports its f-sum and `P_eff` sum rules against the
table's (`MerminFit`), which are worth checking when choosing the options.
Three oscillators do not describe every ELF: the default fit of the Cu ELF
in `validation/data/optical` recovers 57 % of its f-sum and 67 % of its
`P_eff` (`docs/validation.md`, "Cu: the Mermin IMFP and the default oscillator fit"), so such a material
should use more. More oscillators can also give a very wide one, far wider
than the table's energy range, whose f-sum lies above the table (#311).
Measured on that Cu ELF (same section, "Weighting options and the wide
oscillator"): at 10 oscillators the default weighting gives one (f-sum 188
times the table's, unconverged), `relative_floor = 0.1` and `1` do not
(f-sum 0.79 and 0.87 of the table's, `P_eff` 0.98 and 1.03, converged), and
`uniform` is worse (4e4 times). At 16 oscillators none of `relative_floor`
1e-3, 1e-2, 0.1, 1 or `uniform` avoids it (31 to 3e33 times the table's
f-sum), including fits that report convergence. So, whatever the options,
**check the fit's f-sum and `P_eff` against the table's** in the fit report
(`MerminFit`); convergence alone and a plausible IMFP do not show a sound
fit. For example:

```toml
[electron.inelastic]
model = "mermin-melf"

[electron.materials.Cu]
optical_elf = "cu_elf.toml"

[electron.materials.Cu.mermin_fit]
oscillators = 6
```

The echoed input repeats the table, with its defaults filled in, only when
it is given.

No optical or band data of any real material is committed
([`data-provenance.md`](data-provenance.md)); the data files are the user's,
and their terms are the user's concern. Subshell binding-energy tables
(`SubshellBindingTable`) are read through the optional `binding` key of
`inner_shells`, below.

**`[electron.materials.<name>.inner_shells]`** adds inner-shell ionisation
channels to a material (`lindhard::electron::transport::Transport::with_inner_shells`,
attached to every layer of that material):

| Key | Default | Meaning |
|---|---|---|
| `subshells` | required | Subshells of **every element** of the material that become channels: `"K"`, `"L1"`, `"L2"`, `"L3"` (the only ones with a hydrogenic formula). An empty list, a repeat, any other label and M and above are refused |
| `binding` | the embedded EADL2017 table | Path of a binding-energy table in the TOML form of `SubshellBindingTable` (relative to the input file's directory). It is read with that type's loader, so **a table without a provenance is refused**, and so is one that lacks an element of the material or a requested subshell of it |

```toml
[electron.inelastic]
model = "penn-single-pole"

[electron.materials.Si.inner_shells]
subshells = ["K", "L1", "L2", "L3"]
# binding = "my_binding.toml"   # optional override of the EADL2017 table
```

Each channel is the shell's hydrogenic optical ELF
(`electron::inelastic::hydrogenic_shell_elfs`, atom density from the material)
tabulated with single-pole Penn on the energy axis of the material's
inelastic table (`build_shell_channel_tables`). Limits, as in the library:
single-pole Penn per channel, no exchange correction, and the material's
valence ELF must not already contain the shells (no partition rule is
applied: an ELF that covers the shell edges counts them twice). A material
with no `inner_shells` table runs exactly as before. The summary records the
subshells and the table under `physics.materials[].inner_shells`
(`binding_source` is `"file"`, with the file's `path` and `sha256`, or
`"embedded EADL2017"`, plus `binding_provenance`), the channel in
`physics.models`, and the channels per layer in `physics.transport`. The
channel tables are built on every run and are not part of the table cache.

**`[electron.bremsstrahlung]`** (`lindhard::photon::KramersBrems`; module
docs of `lindhard::electron::transport`, "Bremsstrahlung") switches on
bremsstrahlung generation for layer-stack targets. Absent (the default), no
photon is generated and every output is that of a run without the channel,
byte for byte.

```toml
[electron.bremsstrahlung]
cutoff_ev = 1000.0

[electron.tally.photon]
energy_bins = 100
polar_bins = 18
```

| Key | Default | Meaning |
|---|---|---|
| `cutoff_ev` | 1000 | Photons below this energy, eV, are not generated and their energy stays with the electron; at least 1000, the lowest energy of the photon interaction table |
| `coulomb_correction` | `"none"` | `"elwert"` multiplies the spectrum by the Elwert factor, an approximate Coulomb correction that raises the radiated energy; the run records the model as `elwert-born`. The sampler then draws at a majorant rate with null collisions, which count toward the event cap |

The generation of a photon by an electron above the cutoff is a competing event
of its free flight, at the rate of the Kramers spectrum of the elements of its layer (the nonrelativistic
Born approximation for an unscreened nucleus; its energy integral is 0.80 to
1.51 of the NIST ESTAR radiative stopping power from C to Pb at 10 to 50 keV,
[`validation.md`](validation.md)), with a dipole pattern about the electron's
direction, and each is followed through the target by the photon transport of
`lindhard::photon` (the photoelectron rule of that module: a photoelectric
absorption deposits its whole energy where it happens). Photons are emitted in
path order: an electron that falls below its stopping threshold stops at the
point of that emission. Each photon takes its energy from the electron:
`results.budget.bremsstrahlung_ev` is their energy and `results.photons`
splits it into what left the target and the photon-borne deposits. The
summary records the model (`kramers-born` or `elwert-born`), the cutoff and the photon table
under `physics.transport.bremsstrahlung`, and the models under
`physics.models`. Emission requires an electron energy in the material above
the photon cutoff. The step barrier adds the material's inner potential to the
beam energy on entry. The CLI warns when the cutoff is at or above the beam's
in-material energy bound.

**`[electron.tally.photon]`** (`lindhard::tally::PhotonSpectrumConfig`): the
spectra of the emitted bremsstrahlung photons by exit face. The defaults apply
whenever `[electron.bremsstrahlung]` is given; the table is refused without
it.

| Key | Default | Meaning |
|---|---|---|
| `energy_max_ev` | beam energy | Upper edge of the photon energy spectra (from 0), eV |
| `energy_bins` | 100 | Photon energy bins |
| `polar_max_deg` | 90 | Upper edge of the polar-angle spectra (from 0, at most 180), degrees from the outward normal; a bin holds the photon energy carried out through it |
| `polar_bins` | 18 | Polar-angle bins |
| `azimuth_bins` | none | Bins over −180° to 180° of the exit azimuth about the `x` axis, `atan2(z, y)` (the beam's `azimuth_deg` convention). Splits each bin of `joint_spectrum` in the summary and adds its `azimuth_deg` edges; the CSV is unchanged |

**`[electron.tally]`** (`lindhard::tally::ElectronTallyConfig`)

| Key | Default | Meaning |
|---|---|---|
| `se_bse_split_ev` | 50 | Escaping electrons below it are slow (secondary), at or above it fast (backscattered) |
| `escape_energy_max_ev` | beam energy | Upper edge of the escape-energy spectra (from 0), eV |
| `escape_energy_bins` | 100 | Escape-energy bins |
| `escape_polar_max_deg` | 90 | Upper edge of the polar-angle spectra (from 0, at most 180), degrees from the outward normal |
| `escape_polar_bins` | 18 | Polar-angle bins |
| `cartesian` | none | Deposition grid `{ x, y, z }`, each `{ lo_nm, hi_nm, bins }` (`x` is depth) |
| `cylindrical` | none | Deposition grid `{ r, depth }` about the beam axis, each `{ lo_nm, hi_nm, bins }` (`r.lo_nm >= 0`) |
| `psf` | none | Radial profile of the deposited energy in a depth slab and its point-spread-function fits, see below |
| `exposure` | none | Distribution of the energy deposited in small volumes by a finite number of electrons, see below |

**`[electron.tally.psf]`** (`lindhard::tally::PsfConfig`, `fit_psf`): the
energy deposited in the slab `depth_lo_nm <= x < depth_hi_nm`, binned in the
distance from the beam axis on a central disc plus log-spaced bins, with
per-history errors, and double- and triple-Gaussian fits to it.

| Key | Default | Meaning |
|---|---|---|
| `depth_lo_nm`, `depth_hi_nm` | required | The depth slab, nm (`hi > lo`) |
| `r_min_nm` | required | Outer edge of the central disc and inner edge of the first log bin, nm (`> 0`) |
| `r_max_nm` | required | Outer edge of the last bin, nm (`> r_min_nm`) |
| `bins` | required | Log bins between `r_min_nm` and `r_max_nm` (the central disc is one more) |
| `fits` | `["double", "triple"]` | Forms to fit, any subset of `"double"` and `"triple"` (may be empty) |
| `normalization` | `"slab-total"` | `"slab-total"` fixes the fit's energy scale to the slab energy; `"free"` fits it |

**`[electron.tally.dose]`** (`lindhard::tally::DoseConfig`, module
`lindhard::tally::dose`): the energy and the dose in each layer per primary, a
depth-dose profile through the stack and the electrons crossing each
interface, all with per-history standard errors. Absent, none of it is
tallied and nothing else changes. It needs a layer stack: with
`[[target.solids]]`, `[target.voxels]` or `[[target.meshes]]` it is an error
naming the key.

| Key | Default | Meaning |
|---|---|---|
| `depth_bins_per_layer` | none (no profile) | Uniform depth bins over the middle of each layer (the whole layer without refinement), at least 1 |
| `refine_width_nm` | none | Width of a refined band next to each face of each layer, nm; limited to half the layer. Needs `depth_bins_per_layer` |
| `refine_bins` | 10 | Uniform bins in each refined band |
| `substrate_depth_nm` | required with a profile and a substrate | Depth binned in a semi-infinite last layer, nm; deeper energy is `outside_ev` |
| `transmission` | `false` | Count the electrons crossing each interface, forward and back, primaries and secondaries separately, with a spectrum on the escape energy binning |

Conventions. The target is laterally infinite, so the energy deposited in a
layer per primary divided by the layer's areal mass density `ρ t` is the
absorbed dose per unit incident fluence, in Gy m² (multiply by a fluence in
m⁻²). A semi-infinite last layer has no finite areal mass and is reported as
energy only. Deposits use the tally's point convention (an inelastic loss at
the collision point, the sub-threshold remainder where the electron stops) and
are measured from the band bottom, so with a secondary model they include the
Fermi-sea energy of liberated conduction electrons and can sum to more than the
energy the beam imparted. A deposit is binned by the layer it was made in, so
the bins of a layer sum to its layer total. A crossing is counted each time an
electron crosses an interface, at its kinetic energy on the new side. The
standard error of a quantity is that of the mean of the per-history totals
(the primary and its secondaries together), `NaN` for fewer than two
histories.

**`[electron.tally.voxel]`**: the same fields as the ion `[tally.voxel]`
(`origin_nm`, `spacing_nm`, `dims`; same validation). Tallies the deposited
energy per voxel, by channel (`electronic_ev`, `lattice_ev`, `rest_ev`), and
writes it as `damage_export.csv` with `engine = electron` (see
[Damage export format](damage-export-format.md)). The voxel energies plus
`outside` sum to `results.budget.deposited_ev`. The species, defect and
displacement columns are empty or zero: the electron tally has no species
axis. Deposits are point events, so a flight is not split across voxel faces.
Without the table no file is written, and one left in a reused output
directory is removed.

**`[electron.tally.exposure]`** (`lindhard::tally::exposure`): the energy `X`
that one primary history (the primary and its secondaries) deposits in each
target volume, binned into a histogram with an exact bin at `X = 0`, and the
distribution of `S = X_1 + ... + X_N` for `N ~ Poisson(lambda)` electrons.
`E[S] = lambda E[X]` and `Var[S] = lambda E[X^2]` use the exact moment sums;
quantiles and threshold probabilities come from a Poisson-weighted n-fold
convolution of the binned `X` and are reported as `low` / `central` / `high`:
the three values with every bin at its lower edge, centre and upper edge (the
true quantile and `P(S > b)` lie in `[low, high]`, the true `P(S < a)` in
`[high, low]`; histories above `x_max_ev` are clamped into the last bin and
counted in `overflow_fraction`). Valid only for a laterally uniform target:
the landing offset of the beam is drawn per history and the volume shifted by
it. A volume extending past the film collects only the part inside it. A
`lambda` too large for the convolution gives the exact moments and a `note`
instead of the distribution.

| Key | Default | Meaning |
|---|---|---|
| `lambda` | required | Mean number of incident electrons |
| `beam` | required | `{ model = "point" }`, `{ model = "gaussian", sigma_nm }` (per axis), `{ model = "disc", radius_nm }` or `{ model = "rectangle", width_y_nm, width_z_nm }` (full widths); the same laws as `[electron.beam.profile]`. `model` is preferred; the earlier spelling `kind` is still read, with `uniform-disc` for `disc` (giving both is an error). Offsets are drawn from the tally's own stream, so exposure results do not depend on the spelling |
| `volumes` | required | Array of `{ name, shape = "cylinder", radius_nm }` or `{ name, shape = "box", half_y_nm, half_z_nm }`, each with `depth_lo_nm`, `depth_hi_nm` and `offset_y_nm`, `offset_z_nm` (default 0) from the beam axis |
| `bins` | 200 | Histogram bins on `(0, x_max_ev]` |
| `x_max_ev` | beam energy | Upper edge of the histogram, eV |
| `quantiles` | `[0.05, 0.5, 0.95]` | Probabilities whose quantiles of `S` are reported |
| `below_ev`, `above_ev` | `[]` | Thresholds for `P(S < a)` and `P(S > b)`, eV |
| `tail_tolerance` | 1e-12 | Poisson tail mass dropped from the convolution |

**`[run]`** of an electron run: `histories` (required), `seed` (required) and
`threads` (all cores; not echoed, never changes results).

<!-- ANCHOR_END: input -->

## Output

<!-- ANCHOR: output -->
### `summary.json`

- **`format`**: `{"name": "lindhard-summary", "version": 1}`
- **`software`**: Crate `version` and `git_describe` of the binary
- **`input`**: The input as run: defaults filled in, CLI overrides applied, `run.threads` removed. Deserializes back to the same `lindhard::input::Input`, so a run can be reproduced from its own header
- **`physics.models`**: Every model in use: `role`, `name`, `citation`
- **`physics.crystal`**: Only with `[[crystal]]`: the engine's metadata of each crystal (see `[[crystal]]`)
- **`physics.stopping_tables`**: Only with `[stopping]`: path, SHA-256, provenance and range of each user table (see `[stopping]`)
- **`physics.mesh_files`**: Only with `[[target.meshes]]`: `path`, `resolved_path` and `sha256` of each mesh file, in listing order. `electron_summary.json` has the same field.
- **`physics.srim_data`**: Only with `physics.stopping = "srim"`: `path`, `resolved_path` and `sha256` of the coefficient file named by `stopping.srim_data` (see `[stopping]`). Its citations are in `physics.models` (`srim`)
- **`physics.engine`**: Cutoffs, free path, weak collisions, electronic-loss mode, seed, chunk size as passed to the engine
- **`physics.scattering_table`**: Angle-table grid and its measured interpolation error
- **`physics.target`**: Each layer: extent (nm; `back_nm` is `null` for a substrate), atom density, and the fully resolved material (every `E_d`, `E_b`, `E_s`)
- **`results.histories`**: Primaries run
- **`results.primaries`**: `stopped`, `backscattered`, `transmitted`; mean and standard deviation of the stopped-primary depth, nm (`stopped_depth_mean_nm`, `stopped_depth_std_nm`; the same numbers as `results.range.depth.mean_nm` and `std_dev_nm`, the projected range and straggle, kept under their original keys)
- **`results.recoils`**: Atoms `displaced`, `sputtered` (left through the front face), `transmitted`
- **`results.yields`**: The above per incident ion
- **`results.energy_budget_ev_per_ion`**: Where the incident energy went, in eV per primary ion (the total over all histories divided by `results.histories`), and `max_relative_residual`, the largest per-history relative bookkeeping residual. `incident` is the sum of `electronic_nonlocal`, `electronic_local`, `lattice`, `surface_barrier`, `backscattered`, `sputtered`, `transmitted`, `lateral` and `rest`, up to that residual and floating-point rounding. `lateral` is the energy carried out of side faces by primaries and recoils together (see "Lateral escapes"); it is always written, and is zero for a layer stack. Summaries written by earlier versions lack it
- **`results.range`**: Where the beam particles came to rest, lengths in nm. `depth`: `n`, `mean_nm` (projected range `Rp`), `std_dev_nm` (straggle), `skewness`, `kurtosis` (`beta`, Gaussian 3) and the standard error of each (`null` below two stopped primaries). `pearson_iv`: the Pearson IV density with those moments (`m`, `nu`, `a_nm`, `lambda_nm`), or `null` with the reason in `pearson_iv_error`. `dual_pearson` (or `dual_pearson_error`): only with `tally.dual_pearson = true`; head fraction, head and tail components, chi-square of the fit and of the single Pearson IV. `beam_axis_nm`: `[y0, z0]` of the beam axis (see `[tally]`). `lateral_y`, `lateral_z`, `radial`: moments of the lateral offsets and radial distance from that axis. `layers`: `stopped` and `depth` moments by the layer where the particle stopped
- **`results.damage`**: `nrt`: Norgett-Robinson-Torrens and Kinchin-Pease displacement estimates from the primary knock-on atom damage energies (`pka_count`, `pka_energy_ev`, `damage_energy_ev`, `nrt_displacements`, `kinchin_pease_displacements`). `cascade`: defects counted event by event in the simulated cascades (`displacements`, `replacements`, `vacancies`, `interstitials`). The two are different quantities and are reported separately; see `lindhard::ion::damage` for the conventions, including the approximation used for compounds. Totals over all ions, with `per_ion` and a `layers` breakdown
- **`results.sputtering`**: `yield_per_ion` and `by_element`: target atoms leaving the front face, with `count`, `per_ion` and `mean_energy_ev` for each element
- **`results.escapes`**: `backscatter_coefficient`, `transmission_coefficient`, `energy_reflection_coefficient` (energy carried out of the front face by the beam particles, as a fraction of the incident energy), and `species`: every species (beam first) through the `front` and `back` face, with `count`, `per_ion` and `mean_energy_ev`
- **`files`**: Names of the other files written (`null` if not written)
- **`run`**: `threads`, `table_build_s`, `transport_s`, `ions_per_s`

**`software.git_describe` freshness.** The CLI's build script stamps `git describe --always --dirty`, and reruns it when a build input that the description reads changes: tracked sources and manifests of `lindhard` and `lindhard-cli` (plus the workspace `Cargo.toml`, `Cargo.lock` and `rust-toolchain.toml`), the index, `HEAD`, the branch ref, `packed-refs` and `refs/heads`/`refs/tags` of the common git directory (so linked worktrees follow shared tags and branches). A non-empty `LINDHARD_GIT_DESCRIBE` in the build environment is used verbatim (trimmed) and git is not consulted; outside a git checkout the value is `unknown`. Limitations: `-dirty` is a flag, not a fingerprint, so two different dirty builds report the same string; untracked files never affect the `-dirty` flag, while `git describe --dirty` covers the whole tracked checkout, so an edit to any tracked file (docs, tests, other crates included) marks the stamp `-dirty` whenever the script next reruns, but a tracked file outside the watched set does not by itself trigger a rerun, so the stamp can stay stale until a watched input or the index changes (for example after `git add`); and it describes the checkout at build time, not the commit of a binary built elsewhere.

### `depth_profile.csv`

`depth_lo_nm,depth_hi_nm,stopped_primaries,fraction_per_nm`: stopped primaries
per depth bin, and that count per incident ion per nm. The last row's upper
edge is `inf` (overflow) and its density is empty.

### `lateral_profile.csv`

`quantity,lo_nm,hi_nm,count,per_ion_per_nm`: stopped primaries by `y`, `z` and
radial distance (`quantity` is `y`, `z` or `radial`), for the grid set by
`lateral_bin_nm` and `lateral_bins`. Each quantity ends with an `underflow`
row (`lo_nm = -inf`) and an `overflow` row (`hi_nm = inf`) with empty density.

### `damage_profile.csv`

`depth_lo_nm,depth_hi_nm,vacancies,interstitials,replacements,` then the same
three per incident ion per nm: the cascade defect counts by depth, on the
depth grid. `vacancies` is displacements minus replacements. The last row,
with `depth_hi_nm = inf`, holds everything deeper than the grid (empty
densities). The totals equal `results.damage.cascade`.

### `damage_by_element_profile.csv`

`depth_lo_nm,depth_hi_nm,` then for each target element, named
`<count>_<species>_<symbol>` as `vacancies_1_Si`, the four count columns
`displacements`, `vacancies`, `interstitials` and `replacements`, then
`primary_knock_ons`, then the same per incident ion per nm
(`*_per_ion_per_nm`): the cascade defect counts of `damage_profile.csv` kept
apart per target element, and the primary knock-on atoms (target atoms
displaced by a beam particle) of every element, on the depth grid. `<species>`
is the species index of `results.escapes.species`; the beam species has no
columns, as a beam particle is never a displaced target atom. A replacement
belongs to the element of the atom whose site was filled. The body is
followed by an `underflow` row (`depth_lo_nm = -inf`) and an `overflow` row
(`depth_hi_nm = inf`) with empty densities. In every row, a defect's columns
summed over the elements are that column of `damage_profile.csv`
(`vacancies`, `interstitials`, `replacements`), the overflow row matching the
last row of that file; `displacements` summed over the elements and all rows
is `results.damage.cascade.displacements`, and `primary_knock_ons` over all
rows is `results.damage.nrt.pka_count`. The tally is always on: no input key.
With `physics.follow_recoils = false` the `replacements_*` columns are zero
and each element's vacancies are its primary knock-ons.

The Python `RunResult.damage_by_element` holds the same profiles as
`Histogram`s, keyed by species index, with the element symbol in each entry.
`RunResult.primary_knock_ons` holds the knock-ons.

### `energy_profile.csv`

`depth_lo_nm,depth_hi_nm,electronic_ev,lattice_ev,recoil_ev,` then the same
three per incident ion per nm (`*_ev_per_ion_per_nm`): where the beam's
energy goes, by depth, on the depth grid of `damage_profile.csv`. The `*_ev`
columns are summed over all histories. The body is followed by an `underflow`
row (`depth_lo_nm = -inf`) and an `overflow` row (`depth_hi_nm = inf`), with
empty densities. Summed over all rows, each column equals the matching energy
budget total times the histories:

| Column | Meaning | Equals |
|---|---|---|
| `electronic_ev` | Electronic loss of all particles: the nonlocal loss spread uniformly along each flight segment (by the length of the segment in each bin) plus the local loss at the collision | `electronic_nonlocal + electronic_local` |
| `lattice_ev` | Energy left in the lattice: subthreshold, weak-collision and binding-energy deposits at the collision, and the energy of each particle where it stopped | `lattice + rest` |
| `recoil_ev` | Transfer `T` to primary knock-on atoms (generation 1) at the recoil depth | `results.damage.nrt.pka_energy_ev` |

`recoil_ev` is energy the recoils later lose as electronic and lattice
energy, so it is already inside the other two columns: do not add it to them.
Energy that leaves the target (backscattered, sputtered, transmitted, surface
barrier) has no depth and is in none of the columns. The energy budget
(`results.energy_budget_ev_per_ion`) still closes: its `incident` equals the
sum of all its other terms.

Which energy-by-depth quantities the ion tally reports (traced at `355ca35`,
2026-11-10, before this file existed):

| Quantity, by depth | Reported before | Reported now |
|---|---|---|
| Electronic loss | no: run totals only (`results.energy_budget_ev_per_ion`) | yes: `electronic_ev` |
| Energy to the lattice | no: run totals only (`lattice`, `rest`) | yes: `lattice_ev` |
| Energy to recoils | no: a total over PKAs (`pka_energy_ev`) | yes: `recoil_ev` |

The Python `RunResult.energy_profile` holds the same three profiles as
arrays.

### `energy_split_profile.csv`

`depth_lo_nm,depth_hi_nm,electronic_by_ions_ev,electronic_by_recoils_ev,lattice_by_ions_ev,lattice_by_recoils_ev,`
then the same four per incident ion per nm (`*_ev_per_ion_per_nm`): the
electronic and the lattice profile of `energy_profile.csv`, each split
into the part lost by the beam particles (`*_by_ions_ev`) and the part
lost by the recoil atoms (`*_by_recoils_ev`), on the same depth grid and
in the same layout (the body, then an `underflow` row with
`depth_lo_nm = -inf` and an `overflow` row with `depth_hi_nm = inf`,
with empty densities). The split is always on; there is no input key.

| Column | Lost by | With | Equals in every row |
|---|---|---|---|
| `electronic_by_ions_ev` | the beam particles | `electronic_by_recoils_ev` | `electronic_ev` |
| `lattice_by_ions_ev` | the beam particles: its subthreshold and weak-collision transfers, the binding energy of the recoils it displaces and its rest energy | `lattice_by_recoils_ev` | `lattice_ev` |

`*_by_recoils_ev` is energy lost by recoil atoms of any generation, not
the transfer to primary knock-on atoms (`recoil_ev`). In every row,
including the underflow and overflow rows, the two parts of a profile
add up to its all-particle column up to floating-point rounding: the
three sums are kept separately, so `energy_profile.csv` keeps its bytes.
With `physics.follow_recoils = false` no recoil moves, so
`electronic_by_recoils_ev` is zero and `lattice_by_recoils_ev` holds the
whole energy of every recoil, at the depth where it was created.

The Python `RunResult.energy_split` holds the same four profiles as
arrays, keyed like the columns.
### `nrt_profile.csv`

`depth_lo_nm,depth_hi_nm,nrt_displacements,kinchin_pease_displacements,` then
the same two per incident ion per nm: the NRT and Kinchin-Pease displacement
**model estimates** by depth of the primary knock-on atom, on the depth grid.
They are the per-PKA terms of `results.damage.nrt`, placed at the PKA depth
(no cascade spread), and are separate from the event counts of
`damage_profile.csv`. The first row (`depth_lo_nm = -inf`) and the last row
(`depth_hi_nm = inf`) hold what falls before and beyond the grid (empty
densities); the column sums over all rows equal
`results.damage.nrt.nrt_displacements` and `kinchin_pease_displacements`.

**Quick damage estimate.** `follow_recoils = false` (see `[engine]`) skips the
cascades: only the beam is transported, and every PKA is tallied but its
recoil is not followed. `nrt_profile.csv` and `results.damage.nrt` are then
complete, at the cost of the cascade counts (`damage_profile.csv`, with no
replacements). Compound targets follow the convention of `lindhard::ion::damage`.

### `escape_spectra.csv`

`species_z,symbol,beam,face,spectrum,lo,hi,count,per_ion_per_unit`: the energy
(`spectrum = energy_ev`, `lo`/`hi` in eV) and polar-angle (`polar_deg`, degrees
from the outward normal) spectra of every species leaving each face (`front`
or `back`). Each spectrum ends with `-inf` and `inf` rows for entries outside
the grid, with empty densities. The density is per incident ion per eV or per
degree.

### `voxel_tally.csv` and `voxel_tally.vtk`

Written only with a `[tally.voxel]` table (and removed from a reused output
directory when the table is absent); `summary.json` lists them under `files`.
They are the library's `VoxelReport` exports (format version 2, see
[Voxel tallies](../book/src/guide/voxel-tallies.md)): per occupied voxel, the
beam atoms `implanted`, the aggregate `displacements`, the energy deposited
by channel, and for every species index of the run (0 is the beam, then the
target elements in order of first appearance) `vacancies_<i>_<symbol>`,
`interstitials_<i>_<symbol>` and `replacements_<i>_<symbol>`. The header
`# species = 0:B,1:Si,2:O` names the species. Vacancies are placed at the
displacement site and interstitials where the displaced atom stopped; the
definitions and the cutoff dependence of replacements are those of
[Displacement damage](../book/src/models/damage.md#cascade-counts). Summed over
all voxels, the header's `outside` sums and all species they equal the
`results.damage.cascade` totals exactly.

### `damage_export.csv`

Written with a `[tally.voxel]` table, removed from a reused output directory
without it, and listed under `files` in `summary.json`. The voxel map of
`voxel_tally.csv` under the versioned exchange header (producer, engine,
version, seed, SHA-256 of the input echo) with a `mass_kg` column after
`deposited_ev`; see [Damage export format](damage-export-format.md).

### `ions.csv`

`index,fate,x_nm,y_nm,z_nm,energy_ev,dir_x,dir_y,dir_z,layer`: the final
state of every primary, by history index. `fate` is `stopped`,
`backscattered`, `transmitted` or `lateral`: a primary that leaves a
`[[target.solids]]`, `[target.voxels]` (vacuum `y`/`z`) or `[[target.meshes]]`
target through a side face is `lateral` (see "Lateral escapes" under CSG
solids). For escaped primaries, `lateral` included, the
position is on the face and the energy and direction are outside the target,
pointing out of it. `x` is depth. A `lateral` primary is in none of the
`results.primaries` counts of `summary.json` (`stopped`, `backscattered`,
`transmitted`), so with side escapes those three do not add up to
`results.histories`.

### Dynamic runs (`[dynamic]`)

A run with a `[dynamic]` table writes `dynamic_summary.json`,
`dynamic_steps.csv` and `dynamic_composition.csv` instead of the static files.

`dynamic_summary.json` (format `lindhard-dynamic-summary`): the echoed
`input` (with `dynamic`), `physics`-model list `models`, the `species`,
`totals` (ions, steps, rejected attempts, fluence, slab count and thickness
before and after, yields per ion), `files` and the timing `run` object.

`dynamic_steps.csv`: one row per accepted step; step 0 is the initial target.
`step`, `first_index` (global index of the step's first ion), `ions`,
`ions_done`, `fluence_cm2` (delivered so far), `attempts` (more than 1 if the
adaptive bound rejected the step), `max_change`, `clamped`, `removed_slabs`
(slabs that emptied), `n_slabs`, `surface_nm` (cumulative surface recession
in nm; always 0 with `erosion = false`), `thickness_nm` (total of the finite
slabs), then cumulative counts since the start: `cum_backscattered`,
`cum_transmitted`, `cum_stopped_in_target`, `cum_stopped_in_substrate`, `cum_sputtered`, `sputter_yield` (atoms per ion so
far), `cum_recoils_transmitted` and `cum_sputtered_<Sym>` per element.

`dynamic_composition.csv`: the slab profile after every step (step 0 is the
initial target), one row per step and slab: `step`, `slab` (0 is the front),
`front_nm`, `back_nm`, `thickness_nm`, then per element
`atoms_per_cm2_<Sym>` and `fraction_<Sym>` (atom fraction). Slabs that
emptied are gone from later steps.

### Electron runs: `electron_summary.json` and `electron_*.csv`

An electron run writes these instead of the ion files.

`electron_summary.json` (format `{"name": "lindhard-electron-summary",
"version": 1}`):

- **`software`**: As for an ion run
- **`input`**: The input as run: defaults filled in (including `tables.max_energy_ev`, `tally.escape_energy_max_ev` and the secondary and barrier options), CLI overrides applied, `run.threads` removed. Deserializes to `lindhard::input::electron::ElectronInput`
- **`physics.models`**: Every model in use: `role`, `name`, `citation` (transport loop, elastic model and potential, corrections, inelastic model, secondaries, barrier, phonon and polaron channels, SE/BSE split)
- **`physics.transport`**: The engine's `RunMetadata`: cutoff and its reference, escape rule, event cap, secondary and boundary models, seed, histories, chunk size, the primary, and per layer its extent (m), the `model` and `provenance` strings of both tables, the band parameters, phonon and polaron channels with their provenance
- **`physics.target`**: Each layer: extent (nm), atom density and the resolved material
- **`physics.materials`**: Each material: the ELF file (`path`, `resolved_path`, `sha256`, its `material` and `provenance`, energy range and point count), `band`, `phonon`, `polaron`, and for `elastic_table` and `inelastic_table` their `model`, `material`, `provenance`, cache `format_version`, energy range and grid sizes, `source` (`"built"` or `"cache"`) and `cache` (`null` without `--table-cache`, else the table file's `path`, `sha256` and `key_sha256`)
- **`results`**: The `ElectronReport` (`lindhard::tally::ElectronReport`), lengths in m and energies in eV, summed over all histories unless named per primary: `histories`, `metadata` (split and its source, cutoff, stopping thresholds, tally settings), `fates` of the primaries, `event_caps` (see below), `budget` (the energy balance and its `relative_imbalance`; deposits are measured from the band bottom, so with secondaries in a layer with a Fermi energy `deposited_ev` includes the Fermi-sea energy of liberated conduction electrons and can exceed the energy imparted; the electron balance is `incident_ev - escaped_ev = deposited_ev + trapped_ev + barrier_ev + bremsstrahlung_ev - fermi_sea_ev - phonon_absorbed_ev`, and of the radiated `bremsstrahlung_ev`, `results.photons.deposited_ev` stays in the target and `results.photons.escaped_ev` leaves it, so the net energy imparted is `incident_ev - escaped_ev - results.photons.escaped_ev`), `yields` (`backscatter_eta`, `secondary_delta`, `total_sigma`, transmitted), `front` and `back` (counts, energies, slow and fast classes), `deposition` (`per_layer_ev`; for each grid its binning, `inside_ev` and `outside_ev`), `generation_volume`, `stopping_points` (all electrons that fell below the stopping threshold, and under `primaries` the primaries alone: the penetration depth of stopped primaries), `table_coverage` (see below). The histograms and grid cells are in the CSV files, not here
- **`results.dose`**: Only with `tally.dose`: `layers`, one entry per layer with `index`, `name`, `thickness_m`, `areal_mass_kg_m2`, `energy_ev` and `dose_gy_m2` (each `{mean, std_err}` per primary; the dose is per unit incident fluence in Gy m², `null` with the thickness and areal mass for a semi-infinite layer), and `transmission`, four entries per interface (forward and back, primary and secondary) with `interface`, `from_layer`, `to_layer`, `secondary`, `count` and `energy_ev` (`{mean, std_err}` per primary) and `energy_fraction` (of the total incident energy). The per-bin depth profile and the spectra are in the CSV files, so `results.dose.depth` and each entry's `spectrum` are omitted
- **`results.deposition.exposure`**: Only with `tally.exposure` (else `null`): `lambda`, `beam` and per volume the volume, `mean_ev`, `second_moment_ev2` with standard errors, `zero_fraction`, the histogram sums (`histories`, `zero_count`, `bin_width_ev`, `overflow_count`, `sum_x` to `sum_x4`; the per-bin counts are in `electron_exposure_histogram.csv`) and `compound` (`mean_ev`, `variance_ev2` with errors, `p_zero`, `k_max`, `truncated_mass`, `distribution` with `quantiles`, `below` and `above`, each value a `low` / `central` / `high` bracket). `electron_exposure_histogram.csv`: `volume,bin,lo_ev,hi_ev,count,fraction`, bin 0 being `X = 0`
- **`results.psf`**: Only with `tally.psf`: the profile totals (`histories`, `depth_lo_m`, `depth_hi_m`, `bins`, `total_ev` and `total_std_err_ev` of the slab, `beyond_ev` outside `r_max_nm` with its error) and per fit `model`, `source`, `normalization`, `parameter_names`, `values`, `std_errors`, `reduced_chi2`, `dof` and `converged`. A fit that fails (for example on an empty profile) is listed in `fit_errors` with the error text and does not stop the run. With `tally.psf` the per-bin profile is not repeated in the summary: the `results.deposition.psf` key is omitted. Without `tally.psf` that key is present and `null`. The per-bin profile (bin edges and centre, area, energy and its error, areal density and its error, and the fitted energy of the bin for each fit that succeeded) is in `electron_psf_profile.csv`; the fitted parameters and the `chi2`, `dof`, `reduced_chi2`, `converged` and `iterations` of each fit are in `electron_psf_parameters.csv`. Residuals are not written; the residual of a bin is `energy_ev - model_<model>_ev`
- **`results.photons`**: Only with `[electron.bremsstrahlung]` and photons generated (else the key is absent, as in every summary written before the channel): `generated` (photons) and `generated_per_primary`, `radiated_ev` (the energy the electrons gave to photons: the budget's `bremsstrahlung_ev`), `escaped_ev`, `deposited_ev` (photon-borne energy left in the target: not part of the electron-borne `deposited_ev`), `deposited_per_layer_ev`, `deposited_by_channel_ev` (`[photoelectric, Compton recoil, below the photon table's lowest energy]`), `missed_ev` (always 0), and per face with escaping photons (`front`, `back`, `side`): `count`, `per_primary`, `energy_ev` and `joint_spectrum` for occupied exit bins within both grids. Each entry gives the lower inclusive and upper exclusive edges in `polar_deg` and `energy_ev`, the photon `count` and the sum of their exit energies `sum_ev`. Empty grids omit this field. The marginal spectra are in `electron_photon_spectra.csv`. The budget gains `bremsstrahlung_ev` (absent when 0) and its balance is `incident + fermi_sea + phonon_absorbed = deposited + escaped + trapped + barrier + bremsstrahlung`
- **`files`**: Names of the CSV files (`null` if not written)
- **`run`**: `threads`, `table_build_s`, `transport_s`, `histories_per_s`

`results.damage` (electron runs; an ion run's `results.damage` is the NRT
block above) splits the deposited energy into **ionisation** (electronic
excitation, the source of electron-hole pairs) and **lattice** heating, and
tests the beam against the displacement threshold. `beam_energy_ev` is the
beam energy of the input and `residual_channel` is `"ionisation"`. Per entry of
`layers`: `layer`, `material`, `ionisation_ev` and `lattice_ev` (summed over
histories) and the same `_per_primary`; with an `e_pair` for the layer's
material also `e_pair_ev`, `e_pair_source` and `pairs_per_primary =
ionisation_ev_per_primary / e_pair_ev` (the keys are absent without `e_pair`;
the top-level `pairs_per_primary`, the sum over layers, is present only when
every layer that has ionisation energy has an `e_pair`); and `knock_on`, one
object per element: `element`, `z`, `t_max_ev = 2E(E + 2mc²)/(Mc²)` (relativistic,
free atom at rest, head-on, `M` the atomic weight times the atomic mass unit),
`e_d_ev`, `can_displace` (`T_max >= E_d`) and `threshold_beam_ev` (the beam
energy at which `T_max = E_d`). An element without `E_d` shows `"not set"` in
those three fields. `E_d` is the material's value (`[materials]` `e_d_ev`, or
the element default where the element table has one). It is a threshold test
only: no displacement cross section or dpa. For a step-barrier run `E` is the
vacuum energy of the beam.

Conventions of the split (`lindhard::tally::electron`, "The ionisation and
lattice channels"). Ionisation is the energy left in the solid at inelastic
events plus the **residual** energy of electrons that fell below the cutoff
(`budget.residual_ev`, the cutoff-dependent term; placed here by convention).
Lattice is LO-phonon emission plus polaron traps (`budget.phonon_emitted_ev +
budget.polaron_ev`; both are zero without the insulator channels). Ionisation
plus lattice equals `deposited_ev` in the budget, per layer
(`deposition.per_layer_ionisation_ev`, `per_layer_lattice_ev`) and per cell, to
floating-point rounding, and like all deposits includes Fermi-sea energy with
secondaries. Elastic nuclear recoil energy is not tallied by the electron
engine and is in neither channel. `budget.ionisation_ev` and `budget.lattice_ev`
are the totals.

`results.table_coverage` is a numerical diagnostic: one entry per layer
(`layer`), and for its `elastic` and `inelastic` table the grid bounds
`energy_min_ev` and `energy_max_ev` and the counts `below` (`E <
energy_min_ev`: the first row's rate and distribution were used), `within`
(both bounds included: interpolated, or a row read exactly) and `above` (`E >
energy_max_ev`: the last row's were used), over primaries and secondaries.
They count **rate evaluations, not collisions**: the transport evaluates both
tables of the electron's layer once before every free flight, including
flights cut short at a layer face, the flight after a face reflection and
flights with zero total rate, so the totals exceed the number of elastic and
inelastic events, and a layer's elastic and inelastic totals are equal. They
are not fractions of path length or of deposited energy either. Nonzero
`below` or `above` counts say that part of the transport used the constant
continuation of a table beyond its grid (`[electron.tables]`); they do not say
how much that changed the result. Summaries written before the key existed
lack it.

`results.event_caps` is another numerical diagnostic, of the collision cap
(`[electron.transport] max_events`): `secondary_tracks` is the number of
secondary electrons the cap cut off (one per capped track) and
`affected_histories` the number of primary histories in which the primary or
at least one secondary was cut off (each history counted once, however many
of its electrons were capped). Both are counts, not energies; the energy the
capped electrons still carried is `budget.event_cap_ev`. The primaries' own
caps stay in `fates.event_capped`, so `fates.event_capped = 0` alone does not
show that the secondary cascades ran to completion: check
`event_caps.affected_histories`. A capped track is a truncated one, not a
physical fate. Summaries written before the key existed read back with both
counts zero.

`electron_escape_spectra.csv`: `face,spectrum,class,lo,hi,count,per_primary_per_unit`.
For each face (`front`, `back`): the energy spectrum of all escaping electrons
(`spectrum = energy_ev`, `class = all`, eV) and the polar-angle spectrum of
each class (`polar_deg`, `slow` or `fast`, degrees from the outward normal).
Each spectrum ends with `-inf` and `inf` rows for entries outside the grid,
with empty densities. The density is per primary per eV or per degree.

`electron_photon_spectra.csv` (with `[electron.bremsstrahlung]`):
`face,spectrum,lo,hi,value,per_primary_per_unit`. For each face with
escaping photons: the energy spectrum of the bremsstrahlung photons leaving
it (`spectrum = energy_ev`; `value` is photons, the density per primary per
eV) and the photon energy against the polar angle from the outward normal
(`polar_deg`; `value` is eV, the density eV per primary per degree), each
with `-inf` and `inf` rows for entries outside the grid.

`electron_deposition_cylindrical.csv` (with `tally.cylindrical`):
`ir,ix,r_lo_nm,r_hi_nm,depth_lo_nm,depth_hi_nm,energy_ev,ev_per_primary_per_nm3,ionisation_ev,lattice_ev`,
one row per cell. `electron_deposition_cartesian.csv` (with
`tally.cartesian`): `ix,iy,iz,x_lo_nm,x_hi_nm,y_lo_nm,y_hi_nm,z_lo_nm,z_hi_nm,energy_ev,ev_per_primary_per_nm3,ionisation_ev,lattice_ev`.
`ionisation_ev + lattice_ev = energy_ev` per cell (the two columns are new and
last, in eV summed over histories).
Energy deposited outside a grid is `outside_ev` in the summary (with
`outside_ionisation_ev` and `outside_lattice_ev`). Like `budget.deposited_ev`, the cell energies are
measured from the band bottom and, with secondaries, include Fermi-sea energy
the beam did not supply.

**Charge** (`results.charge`, and with a grid `electron_charge_cylindrical.csv`
/ `electron_charge_cartesian.csv`). Electron number, not energy, counted as
integers per incident electron:

- every electron that ends inside the target counts `+1` (*stopped*) where it
  ends, whatever the fate except escape: below the stopping threshold, trapped
  without an interaction, absorbed at the back face, polaron-trapped, or cut
  off by the collision cap;
- every liberated electron counts `-1` (*created*, the hole it leaves) at the
  collision, followed or not. One below the stopping threshold is not followed:
  it is dropped where it was made and counted `+1` there, so the two cancel.
  The stopping threshold follows `electron.transport.cutoff_ev` and
  `cutoff_reference`, so the cutoff decides how much of the creation and
  stopping is attributed to followed secondaries and where;
- an electron leaving through a face carries its charge out
  (`escaped_front`, `escaped_back`, by generation).

`primary` is the incident electron, `secondary` any electron the secondary
model created. A `created_by_*` count is attributed to the generation of the
electron whose collision made the hole. The balance is exact:
`incident + created = stopped + escaped`, `results.charge.imbalance` is `0` on
every run, and the net electron number left in the target, `stopped - created`,
equals `incident - escaped`. `results.charge.per_layer` has the counts and the
squared per-history net charge for each layer; with a grid, `results.charge.cylindrical`
and `.cartesian` keep the grid and the totals `inside_stopped`,
`inside_created`, and `cells.outside` for positions outside it.

The CSV columns after the cell edges (same cells and order as the deposition
files) are `stopped_primary,stopped_secondary,created_by_primary,created_by_secondary,net,net_per_primary,net_per_primary_se`.
`net_per_primary` is `net` per incident electron (an excess of electrons is
positive); its standard error uses the net charge each history left in the
cell, so correlated stops in one cell are not treated as independent. Summing
the cylindrical rows over `ir` gives the depth profile. Counts are integers, so
the files are identical on any thread count. Summaries written before the key
existed read back with an empty charge report.

`electron_psf_profile.csv` (with `tally.psf`): one row per radial bin (the
central disc first), `r_lo_m,r_hi_m,r_center_m,area_m2,energy_ev,std_err_ev,density_ev_per_m2,density_std_err_ev_per_m2`,
then a `model_<model>_ev` column (the fitted energy of the bin) for each
fit that succeeded. `electron_psf_parameters.csv`: `model,parameter,value,std_error`,
the fitted parameters (lengths in m, energies in eV), then `chi2`, `dof` and
`reduced_chi2` rows per fit, then `converged` (`1` if the iterations
stopped on a converged step, `0` if the iteration budget ran out) and
`iterations` (the integer count used). These metadata rows, like the
`chi2`, `dof` and `reduced_chi2` rows, have an empty `std_error` cell and are
not fitted parameters, so a consumer that reads every row as a parameter must
skip them. Parameters from a fit with `converged` 0 need inspection of the fit
diagnostics before use.

`electron_depth_dose.csv` (with `tally.dose.depth_bins_per_layer`): one row per
depth bin, `bin,layer,x_lo_nm,x_hi_nm,energy_ev,energy_ev_std_err,ev_per_nm,ev_per_nm_std_err,dose_gy_m2,dose_gy_m2_std_err`,
per primary; the dose cells are empty in a semi-infinite layer.
`electron_interface_transmission.csv` (with `tally.dose.transmission` and at
least two layers): one row per interface, direction, class (`primary` or
`secondary`) and spectrum bin, `interface,from_layer,to_layer,class,count_per_primary,count_std_err,energy_ev_per_primary,energy_std_err,energy_fraction,bin,e_lo_ev,e_hi_ev,crossings`,
the totals repeated on each row of a spectrum.

`electron_tables.csv`: `material,energy_ev,elastic_inverse_mfp_per_nm,inelastic_inverse_mfp_per_nm,inelastic_mean_loss_ev,inelastic_stopping_ev_per_nm`,
the tables the run used, per material and inelastic-table energy (the
stopping power is `λ⁻¹ ⟨W⟩` of the stored loss distribution). The elastic
column is empty at the rows the rate refinement adds to the inelastic table
of a material with a band (#339), which the elastic table does not have.

### Cross-section table cache (`--table-cache`)

Building the elastic and inelastic tables is the slow part of a short
electron run (tens of seconds with `penn-single-pole`, far longer with
`penn-full`; see `docs/validation.md`, "Electron oracles"). With
`--table-cache DIR`, `lindhard run` looks each table up in `DIR` (created if
missing) and builds and stores only the ones it does not find, so a series of
runs that differ only in seed, history count, tallies or transport settings
builds its tables once.

Each entry is three files, named by the SHA-256 of a **key document**:
`<kind>-<sha256>.toml`, the table in the versioned cache form of
`lindhard::electron::data::CrossSectionTable`, read back with that type's
loader; `<kind>-<sha256>.sha256`, the hex SHA-256 of the table file's bytes;
and `<kind>-<sha256>.key.json`, the key itself. The key spells out every input
the table depends on:

- the key schema version and the table cache `format_version`;
- the build: crate version, `git describe --always --dirty`, and the SHA-256
  of the running `lindhard` executable, so any rebuild that changes the code
  (an uncommitted edit included) misses, and a rebuilt binary never reuses an
  older binary's table;
- the table kind and the exact energy grid (`electron.tables`, after the
  defaults are filled in);
- the material's name, composition and density;
- elastic: the model (`electron.elastic.model`), the potential, the exchange and correlation-polarization
  corrections with all their inputs, the starting probability grid and the
  refinement tolerance;
- inelastic: the model (`electron.inelastic.model`), its Fermi energy, the
  SHA-256 and provenance of the optical ELF file, the material's band
  parameters (they set the table's axis and Fermi energy for a material with
  a band) and, with `mermin-melf`, the material's resolved Mermin fit options
  (`mermin_fit`; no table and a table of the defaults give the same key),
  and the rate refinement of a material with a band (`rate_refinement`:
  its window, tolerance and row bound; `null` without a band).

Every `f64` is written in shortest round-trip form, so a change in the last
bit of any number is a different key. A lookup must find the stored key
equal, byte for byte, to the run's own (a mismatch under the same hash means
the file was edited, and is an error naming the differing field). The table
file's bytes must then hash to the SHA-256 stored beside it: a table edited or
corrupted anywhere, even in a single cross-section or probability value that
still parses, is refused with an error naming the file, before it is parsed,
and a missing `.sha256` file is an error too. The table is then loaded and
validated by the library, and its axis and energy grid are checked against the
run: an elastic table must have exactly the run's grid, an inelastic table
must contain it in order (it may hold the refinement's rows as well). A file found under the run's key that fails any of these checks is an
error, never a silent rebuild; remove the entry's files to rebuild it. A table
of another cache `format_version` can never be found, since the version is
part of the key. Writes go to a temporary file renamed into place, the table
first, then its hash, then its key, so a key on disk always has its table and
hash beside it.

**Concurrent runs.** Several runs may share one cache directory at once
(threads of one process or separate `lindhard` processes, such as a seed
sweep started in parallel on a cold cache). Each entry has a lock file,
`<kind>-<sha256>.lock`, and a run holds the entry's lock while it looks the
entry up, builds the table and stores it. So for one key:

- one run builds the table; every other run waits for it, then finds the
  stored entry (the lookup is made only once the lock is held) and reads it.
  A run that has to wait for another process prints
  `note: waiting for another process to finish the table cache entry <lock file>`
  on standard error. A run whose build fails stores nothing, and the next
  waiting run builds in turn;
- runs that need different tables (another material, kind or key) take
  different locks and do not wait for each other;
- there is no timeout: a run waits as long as the holder is alive, since a
  build can take minutes. A holder that exits or is killed releases its lock
  (the operating system drops it with the process), so it never blocks the
  next run. A holder that is stopped but alive (for example suspended with
  Ctrl-Z) does block it. A waiting run can be interrupted safely;
- a holder killed while storing can leave temporary files
  (`.<file>.tmp.<pid>.<n>`) and a table without its key. The key is the
  commit marker, so that entry was never stored: the next run to take the
  lock removes the temporary files and rebuilds it. A stored entry that fails
  any check above is still an error, never a rebuild.

Temporary files are created under names unique to the process and the write,
and removed if the write fails. The lock files are empty and stay in the
directory; removing them while no run uses the cache is harmless.

**Read-only caches.** A cache the run can read but not write (a read-only
directory or file system, or one whose lock files belong to another user) is
still used for what it holds. When an entry's lock file cannot be created or
opened for writing because permission is denied or the file system is
read-only, the run looks the entry up without the lock. An entry that is
there is read after every check above, the SHA-256 of the table's bytes
included; the key is the commit marker, so a key that can be read always has
its complete table beside it. An entry that is not there is an error naming
the directory (`... has no entry for this run's <kind> table of <material>
and is not writable ...`): the run does not build a table it could not store.
Make the directory writable, use another directory, or run without
`--table-cache`. If only the directory is read-only and the entry's lock file
exists and is writable by the run, the lock is taken as usual; the outcome
is the same (the run checks that it can create a file in the directory before
it builds).

The lock is an operating-system advisory lock on the lock file (`flock` on
Unix, `LockFileEx` on Windows, through Rust's `std::fs::File::lock`), and
inside one process the run also excludes its own threads without relying on
it. This is supported on a **local file system**. On a network file system
(NFS, SMB) whether locks are honoured between machines depends on the server
and mount options, and is not guaranteed; share a cache between machines at
your own risk, or give each machine its own. If the file system refuses the
lock altogether the run fails with an error naming the lock file (use a local
directory, or run without `--table-cache`). Older `lindhard` builds take no
lock, so do not point one at a directory a current run is writing.

A cached table is the built one bit for bit (the TOML cache form round-trips
every `f64`), so outputs do not depend on whether the tables were built or
read, nor on the thread count. Only `physics.materials.*_table.source` and
`.cache`, and the timings in `run`, differ.
`lindhard-cli/tests/examples/table_cache.rs` checks a building run, a storing
run and reading runs on 1 and 8 threads against each other;
`lindhard-cli/tests/table_cache_concurrency.rs` checks
the concurrency contract above (threads and processes on one cold entry
build once, different entries build at the same time, a killed holder does
not block, a read-only cache serves its entries and refuses a miss). Remove the directory to reclaim space; nothing else prunes it.

## Exposure: `lindhard exposure`

Turns a fitted point-spread function into the dose of a list of shots (a
pattern exposure). It does not transport anything: the dose is the analytic
sum of Gaussians described in the module documentation of
`lindhard::exposure`, so it is fast and exact for point shots. `--direct`
adds an independent transport run of the same shots (see "Direct mode" below).

```text
lindhard exposure --shots shots.csv \
    --psf-parameters out/electron_psf_parameters.csv \
    --blur-m 1e-8 --x0-m=-5e-7 --y0-m=-5e-7 --dx-m 1e-8 --dy-m 1e-8 \
    --nx 100 --ny 100 --threshold-fraction 0.5 -o exposure/
```

A negative value written with an exponent takes the `=` form (`--x0-m=-5e-7`,
not `--x0-m -5e-7`): with a space, `-5e-7` is not recognised as a number, so it
is read as short flags and the command fails.

**PSF.** Either a parameters file written by an electron run with
`tally.psf` (`--psf-parameters`; `--model double_gaussian|triple_gaussian`
picks a fit, default the triple fit if present), or typed in: `--total-ev`,
`--alpha-m`, `--beta-m`, `--eta` and, for the triple form, `--gamma-m` and
`--nu`. The dose is only as good as the fit; check its reduced chi-squared in
`electron_summary.json` first. The film is assumed laterally uniform.

**Shot list** (`--shots`): CSV with a header; required columns `x_m`, `y_m`,
`weight` (number of primaries, or a relative dwell); optional `blur_m` (extra
beam width of this shot), `shape` (`point`, `disc`, `rect`), `size_m` (disc
radius, or rectangle width) and `size2_m` (rectangle height, default
`size_m`). Blank lines and `#` lines are skipped. Lengths are in metres.

**Beam blur** (`--blur-m`, `b` in `exp(-r^2/b^2)`) adds in quadrature to every
width of the PSF (`w^2 -> w^2 + b^2`, exact for Gaussians; derivation in the
module docs), together with each shot's `blur_m`. **Shaped spots** are a fixed
`--subsamples` x `--subsamples` midpoint sub-sampling of the spot (default
16); the error is stated in the module docs.

**Grid**: `--x0-m --y0-m --dx-m --dy-m --nx --ny`; the dose is evaluated at
the grid points. `--threads` never changes the results (each grid point sums
the shots in list order).

**Contours.** With `--threshold` (eV/m^2) or `--threshold-fraction` (of the
largest grid dose), iso-dose contours are found by marching squares. A grid
point is inside when its dose is at or above the threshold; each contour has
the inside on its left, so outer boundaries have positive area and holes
negative. A contour that leaves the grid is open and has no area or centroid
(enlarge the grid). The area is the polygon area, so it differs from the
smooth contour's by `O(h^2)` in the grid spacing.

Files written to the output directory:

- `exposure_dose.csv`: `x_m,y_m,dose_ev_per_m2`, one row per grid point, rows in grid order (x fastest)
- `exposure_contours.csv`: with a threshold: one row per contour vertex, with the contour's index, `closed`, area and centroid
- `exposure_features.csv`: with a threshold: one row per contour: `contour,closed,vertices,signed_area_m2,centroid_x_m,centroid_y_m`
- `exposure_summary.json`: shot count, the PSF, blur, grid, largest dose, the large-area dose per unit weight density split into the forward (`alpha`) part and the long-range (backscatter) part, the contour count, and (with `--direct`) the `direct` block (settings and the number of flagged points; `null` otherwise)
- `exposure_direct.csv`: with `--direct`: `x_m,y_m,dose_ev_per_m2,std_err_ev_per_m2` from transport, rows in grid order
- `exposure_comparison.csv`: with `--direct`: `x_m,y_m,convolution_ev_per_m2,direct_ev_per_m2,combined_std_err_ev_per_m2,deviation_sigmas,flagged`

Re-running into a populated `--out` follows the same rules as the other modes
("Reusing an output directory"): the optional files above are removed when the
flag that produces them is absent, and `exposure_summary.json` is published
last, so its presence means the whole set is this run's.

The large-area dose of a uniform exposure of `w` primaries per m^2 is `w E`
(the PSF integrates to `E`), of which the forward term gives the share
`1 / (1 + eta [+ nu])`.

### Direct mode: `--direct`

The convolution above assumes a laterally uniform film. `--direct target.toml`
also evaluates the same shot list by electron transport, as an independent
answer at the same grid points. The model, frame and error are in the module
documentation of `lindhard::exposure` ("Direct Monte Carlo exposure"); in
short:

- `target.toml` is an electron input (`[electron]`, see "Electron runs"). Its
  layers, cross-section tables and beam energy are used; where the primaries
  land (and the spot) comes from the shot list, so the input's own beam
  profile, landing point and divergence are not used. The target is that
  input's: a laterally uniform layer stack, or a `[[target.solids]]` scene,
  voxel grid or set of meshes
  (transparent faces, as for `lindhard run`; "Electron runs"). A scene varies
  laterally, which the convolution cannot describe, so the comparison flags
  the points where the two disagree.
- Each shot runs `--direct-histories` primaries (split over `--direct-replicas`
  independent replicas, at least 2) from the shot position with its spot
  shape; a point shot with blur `b` is a Gaussian beam `exp(-r^2/b^2)`. A
  shaped spot with a nonzero blur is refused. Exposure coordinates are offsets
  from the target's entry point, `x` and `y` being the geometry's `y` and `z`.
- The energy deposited in the film slab `--slab-lo-m` (default 0) to
  `--slab-hi-m` (required) is tallied per grid cell and divided by the cell
  area; the point is the cell centre. The result is the mean over the replicas
  with its standard error (Monte Carlo noise only), reported next to the
  convolution averaged over the same cell.
- A point is flagged in `exposure_comparison.csv` when the doses differ by more
  than `--tolerance-sigmas` (default 5) combined standard errors,
  `sqrt(se_direct^2 + se_conv^2)`, where `se_conv` is `--conv-rel-err` times the
  convolution dose (default 0: the PSF's own uncertainty is not propagated).
  Points where both doses are below `--floor-fraction` (default 0.01) of the
  largest dose are not judged, as the run cannot resolve them.
- Seeds follow the run's thread-count-independent scheme (one SplitMix64 mix
  per replica and shot), so the files are identical for any `--threads`.

The PSF flags (`--psf-parameters` or the typed-in values) are still needed for
the comparison.

## Stopping tables: `lindhard stopping-table`

```text
lindhard stopping-table input.toml --out dir/
```

Electronic stopping, nuclear stopping, their sum and the CSDA range of ions in
targets on an energy grid, as `stopping_table.csv` and `stopping_table.json`.
No transport is run, and nothing depends on `--threads` (there is none): a
rerun is byte-identical. The model choices, user tables and compound rule are
resolved by the code that resolves a run input, so `physics.stopping`,
`[stopping] tables` and `[materials]` mean here what they mean in `run`.

```toml
targets = ["Si", "SiO2"]            # [materials] key, element symbol, or inline table

[[ions]]                            # every ion is combined with every target
ion = "B"
# mass_amu = 11.009                 # default: standard atomic weight

[materials.SiO2]                    # as in a run input
density_g_cm3 = 2.2
elements = [ { symbol = "Si", atom_fraction = 1.0 }, { symbol = "O", atom_fraction = 2.0 } ]

[physics]                           # all optional, same names and defaults as in run
potential = "zbl"                   # nuclear stopping
# screening_length = "universal"
stopping = "lindhard-scharff"       # electronic stopping

# [stopping] tables = ["tables/b_in_si.toml"]    # user tables, as in run

[energy]                            # either an explicit list ...
# values_ev = [500.0, 1000.0, 2000.0]
start_ev = 100.0                    # ... or a generated grid
stop_ev = 100000.0                  # (omit with points = 1)
points = 7
scale = "log"                       # "log" (default) or "linear"

[range]                             # the CSDA range column
enabled = true                      # default
from_ev = 1.0                       # default; see below

[units]
stopping = "eV/nm"                  # or "keV/um", "MeV/(mg/cm^2)", "eV/1e15 atoms/cm^2"
range = "nm"                        # or "um", "mg/cm^2"
```

Unknown keys are errors. `[materials]` and `[stopping]` have the schema of the
run input. The tables come out in input order, ions outer and targets inner,
all in the one CSV (columns `ion`, `target`, `energy_ev`, then the electronic,
nuclear, total stopping and the range, with the units in the column names) and
in the JSON, which also echoes the units, the models with their citations, the
target composition and densities, the path, SHA-256 and provenance of every
user table, and the warnings. A table entry's `models` and `stopping_tables`
are per pair: a `user-table` model and a table's provenance entry appear only
on the entries of pairs the table covers (matching ion and target element; a
compound counts by its components), so an entry served only by the fallback
model lists no `user-table` even when the input loads a table for another
pair — that entry's warning is what says so. The whole-input manifest of
loaded tables stays in a `run`'s `summary.json` (`physics.models`,
`physics.stopping_tables`).

**Quantities.** Electronic stopping is the model's `S_e` summed over the
elements of the target by atom fraction (Bragg additivity, as in `run`, with no
compound correction). Nuclear stopping is the reduced `s_n(eps)` integral of
the chosen screening function, in physical units, summed the same way. The
stopping columns are the linear stopping power `-dE/dx = N S` (`eV/nm`,
`keV/um`), the mass stopping power (`MeV/(mg/cm^2)`) or the cross section per
atom (`eV/1e15 atoms/cm^2`); `physics.stopping = "equipartition-ls-or"` has
the Lindhard-Scharff `S_e` here (its local/nonlocal split matters only in
transport).

**Range.** `csda_range` is `Int dE / (N (S_e + S_n))` from `range.from_ev` up
to the row's energy: the mean path length of continuous slowing down, in `nm`,
`um` or `mg/cm^2`. It is not the projected range, and ignores energy-loss
fluctuations; the path below `range.from_ev` is not counted. The lower limit is
fixed by the input, never by the grid, so a row does not change when other
energies are added. It is integrated by Gauss-Legendre quadrature in `ln E`
(8 cells per decade). Projected range and range straggling have no
deterministic model here: use `lindhard run`. A model that is not defined down
to `range.from_ev` (Bethe-Bloch, a user table) needs a larger `from_ev` that
is at most the lowest energy, or `enabled = false`.

**Errors and warnings.** An energy outside a model's hard domain (a user table's
range, Bethe-Bloch far below its validity range) is an error naming the key
(`energy.values_ev[0] (1 eV): ...`), and nothing is written. An energy outside
only a model's advisory validity range is a warning on stderr and in the JSON.

## SRIM-style export: `lindhard export-srim`

```text
lindhard export-srim dir/
```

Reshapes a completed ion run, read back from its output directory, into text
files laid out as the SRIM book describes its own output files, so that a
script written for those files can read a lindhard run. Nothing is simulated
and no file of the run is changed: the export is a function of `dir/` alone,
so the same run directory gives byte-identical files however many threads
the run used. The line-by-line layout, with the edition and page of the book
behind each line, is in [SRIM-style export format](srim-export-format.md).

| File | The book | Written | From the run |
|---|---|---|---|
| `RANGE.TXT` | Tables 9-3 and 9-4 | always, with the ion column only | `summary.json`, `depth_profile.csv`, and stopped coordinates from `ions.csv` when available |
| `BACKSCAT.txt` | Table 9-9 | with `tally.per_ion = true` | `ions.csv`, rows with fate `backscattered` |
| `TRANSMIT.txt` | Table 9-10 | with `tally.per_ion = true` | `ions.csv`, rows with fate `transmitted` |
| `LATERAL.txt` | Table 9-7 | with `tally.per_ion = true` | final positions of stopped primaries in `ions.csv`, grouped by depth |
| `VACANCY.txt` | Table 9-16 | always, for a run that holds `damage_by_element_profile.csv` | `damage_by_element_profile.csv`: the primary knock-ons of the ion and the vacancies of each target element |
| `IONIZ.txt` | Table 9-14 | always | `energy_split_profile.csv`: the electronic loss per ion by ions and by recoils |
| `PHONON.txt` | Table 9-15 | not today | the lattice energy of a run is not the chapter's phonon energy ([SRIM-style export format](srim-export-format.md#phonontxt)) |
| `SPUTTER.txt` | Tables 9-11 and 9-12 | not today | sputtered atoms are tallied as spectra, not one line per atom |

**A file is written only when the run holds its quantity.** Whatever the run
does not hold is left out and named in one note on stderr, never zero-filled.
`RANGE.TXT` always carries its header and the ion column. Its recoil-atom
columns are left out. With per-ion output, the lateral range and straggling
come from the coordinates of stopped primaries. Without those coordinates,
both fields are blank and the note names them. `IONIZ.txt` comes from
`energy_split_profile.csv`; a run made before that file existed lists none
in its summary, and the file is left out and named. Its rows are the depth
bins: the ionization in the underflow and overflow rows of the CSV is in no
row, and the note gives those energies per ion. `VACANCY.txt` comes from
`damage_by_element_profile.csv` the same way: one row per depth bin, with the
knock-ons and vacancies in the underflow and overflow rows in no row, which
the note counts. `BACKSCAT.txt` and `TRANSMIT.txt` need
`ions.csv`, which a run with `tally.per_ion = false` does not have; they hold
beam particles only, and the note counts the target atoms that left through
the back face, which are not recorded one by one. Stopped primaries beyond
the depth grid contribute to the overall moments. Both depth tables omit the
overflow row, and the note reports its stopped count. `LATERAL.txt` also
omits empty bins, where the means and spreads are undefined.

Each column and its unit conversions (lindhard writes nm and per-ion-per-nm;
the book's files are in Å):

| File | Column or value | Run source | Conversion |
|---|---|---|---|
| `RANGE.TXT` | `DEPTH (Ang.)` | `depth_profile.csv` `depth_lo_nm` | Å = nm × 10; the lower edge of the bin |
| `RANGE.TXT` | ion column (`Ions`) | `depth_profile.csv` `fraction_per_nm` | per Å = per nm ÷ 10 |
| `RANGE.TXT` | `Ion Average Range`, `Straggling` | `results.range.depth.mean_nm`, `.std_dev_nm` | × 10 |
| `RANGE.TXT`, `LATERAL.txt` | overall lateral range and straggling | stopped `ions.csv` rows, `y_nm` and `z_nm` | mean of `abs(y)` and RMS of `(abs(y) + abs(z))/2`, × 10 |
| `RANGE.TXT`, `LATERAL.txt` | overall radial range and straggling | `results.range.radial.mean_nm`, `.std_dev_nm`, or the recorded radii | × 10 |
| `LATERAL.txt` | depth, projected range, projected straggling, radial range, radial straggling | `depth_lo_nm` and stopped `ions.csv` rows in that bin | lower edge, mean of `abs(y)`, RMS of `(abs(y) + abs(z))/2`, mean and population standard deviation of `hypot(y,z)`, all × 10 |
| `RANGE.TXT` | `Range Skewness`, `Range Kurtosis` | `results.range.depth.skewness`, `.kurtosis` | none |
| `RANGE.TXT` | `Total Ions calculated` | `results.histories` | none |
| `RANGE.TXT` | `Transmitted Ions`, `Backscattered Ions` | `results.primaries.transmitted`, `.backscattered` | none |
| `RANGE.TXT` | `Ion`, `Energy` | `input.beam.ion`, `input.beam.energy_ev` | keV = eV ÷ 1000 |
| `IONIZ.txt` | `DEPTH (Ang)` | `energy_split_profile.csv` `depth_hi_nm` | Upper (deeper) edge in Å = nm × 10 |
| `IONIZ.txt` | `IONIZ. by IONS`, `by RECOILS` | `energy_split_profile.csv` `electronic_by_ions_ev_per_ion_per_nm`, `electronic_by_recoils_ev_per_ion_per_nm` | per Å = per nm ÷ 10 |
| `VACANCY.txt` | `DEPTH (Ang)` | `damage_by_element_profile.csv` `depth_hi_nm` | Upper (deeper) edge in Å = nm × 10 |
| `VACANCY.txt` | `<ion> Knock-Ons`, `<El> Vacancies` | `damage_by_element_profile.csv` `primary_knock_ons_per_ion_per_nm`, `vacancies_<i>_<El>_per_ion_per_nm` | per Å = per nm ÷ 10 |
| `VACANCY.txt` | `Total Target Vacancies`, `Total Target Displacements`, `Total Target Replacement Collisions` | `results.damage.cascade.vacancies`, `.displacements`, `.replacements` over `results.histories` | none; five significant digits |
| `RANGE.TXT` | `TARGET MATERIAL` | `physics.target[]` | width Å = (`back_nm` − `front_nm`) × 10; atomic % = `atom_fraction` × 100; mass % from the standard atomic weights |
| `BACKSCAT.txt`, `TRANSMIT.txt` | #1 | `ions.csv` `fate` | `backscattered` → `B`, `transmitted` → `T` |
| | #2 `Ion Numb` | `index` | + 1 |
| | #3 `Atom Numb` | the beam species of `results.escapes.species` | none |
| | #4 `Energy (eV)` | `energy_ev` | none |
| | #5–7 `X(A)`, `Y(A)`, `Z(A)` | `x_nm`, `y_nm`, `z_nm` | × 10 |
| | #8–10 `Cos(X)`, `Cos(Y)`, `Cos(Z)` | `dir_x`, `dir_y`, `dir_z` | none |

For `[[target.solids]]`, `[target.voxels]` and `[[target.meshes]]`, the
kinetics headers give the x span of the region bounds. The range header refers
to the target description in `summary.json`.
Layer widths and compositions appear for layered targets.

Data values are rounded to five significant digits in the book's `.dddddE±ee`
notation, cosines to four decimals; the run's own files keep full precision.

**Errors.** Input that is not a completed ion run exits non-zero naming the
problem and writes nothing: a directory without `summary.json` (one holding
`electron_summary.json`, `dynamic_summary.json` or `exposure_summary.json`
is named as that kind of run), a summary of another format name or version, a
file the summary lists but that is missing or malformed, and files that do
not agree with the summary, such as a depth profile or a per-ion table from
another run. The depth grid must match the configured bin count and width and end
with its overflow row, including when that row is empty.

**Directory reuse.** The eight names above belong to the export. It removes
all eight first and then writes the ones the run holds, so a stale file never
outlives a later export (after a rerun with `tally.per_ion = false`,
`BACKSCAT.txt` is gone). A failed write leaves an incomplete set, never a
stale one.

## Reusing an output directory

`--out` may name an existing directory; the run overwrites the files it
writes and creates the directory if needed. The CLI also owns the reserved
optional file names of the run's mode. After a successful run, an optional
file the run did not produce is removed if present: `ions.csv` (without
`tally.per_ion`), and `electron_deposition_cartesian.csv` or
`electron_deposition_cylindrical.csv` (without the matching deposition grid),
and `electron_psf_profile.csv` and `electron_psf_parameters.csv` (without
`tally.psf`), `electron_exposure_histogram.csv` (without `tally.exposure`),
`damage_export.csv` (without `electron.tally.voxel`), `electron_photon_spectra.csv`
(without `[electron.bremsstrahlung]`), and
`electron_depth_dose.csv` and `electron_interface_transmission.csv` (without the
matching `tally.dose` part), and, for `lindhard exposure`,
`exposure_contours.csv` and `exposure_features.csv` (without `--threshold` or
`--threshold-fraction`) and `exposure_direct.csv` and
`exposure_comparison.csv` (without `--direct`). For `lindhard export-srim`,
every one of its eight SRIM-style names that the run does not hold is removed
if present (see "SRIM-style export").
A missing file is not an error; a failed removal is, and names the path. The
summary is written last (also for dynamic runs, after both CSVs, so a failed
CSV write leaves no new summary) and lists only files that exist.

Once output starts, the run first removes the previous summary of its own mode
(`summary.json`, `electron_summary.json`, `dynamic_summary.json` or
`exposure_summary.json`) and only then replaces CSVs. The new summary is
written to a freshly created temporary
sibling (created exclusively, so an existing file or symlink of the same name is
never touched; another name is used) and
renamed into place after every other write succeeds. So, after a failed run,
the absence of the mode's summary means the output set is incomplete (it may
hold a mix of old and new CSVs); a summary that is present describes a
completed run. If the previous summary cannot be removed, the run fails naming
its path before any CSV changes. A failure before output starts (simulation or
serialization) leaves existing outputs as they were. This is not a
transaction: the CSVs are replaced in place, and concurrent runs into one
directory are not supported. Other files in the
directory are never touched, and no cleanup happens between ion, electron,
dynamic and exposure runs. Do not keep your own data under a reserved name.

## Reproducibility

Everything in `summary.json` except the trailing `run` object, and every CSV
file, is a function of the input and the binary only: byte-identical for the
same input and seed at any thread count (for a dynamic run: the same three
files, with `run` the only thread-dependent part of `dynamic_summary.json`).
For an electron run the same holds for `electron_summary.json` (apart from
`run`) and every `electron_*.csv`: the tables are built bit-identically on any
thread count, and histories run in chunks of a fixed size (16, recorded as
`physics.transport.chunk_size`) merged in chunk order.
`lindhard-cli/tests/examples.rs` checks this on 1 and 4 threads (1, 2 and 8
for the dynamic example; 1 and 4 for the electron example), and its child
module `lindhard-cli/tests/examples/table_cache.rs` with `--table-cache` on 1
and 8. Floats are written in shortest round-trip form.

## Compatibility and extension

Consumers must ignore keys they do not know. New results are added as new
keys, never by changing existing ones:

- New tallies become new objects under `results`, with their settings as new
  keys under `[tally]` and their profiles as new CSV files listed under
  `files`. `results.range`, `results.damage`, `results.sputtering` and
  `results.escapes` were added this way, without a version bump.
- `physics.crystal` (the `[[crystal]]` metadata) was added this way, without
  a version bump; an amorphous run does not carry it. `physics.beam_divergence`
  (the `[beam.divergence]` metadata), `physics.beam_spectrum` (the
  `[beam]` `spectrum` metadata) and `physics.srim_data` (the
  `stopping.srim_data` file record) likewise.
- New model choices become new values of the existing `[physics]` keys, or
  new keys with defaults, so existing inputs keep their meaning.
- `format.version` is bumped only when an existing key is removed or changes
  meaning.

The electron schema and its output follow the same rules, with
`lindhard-electron-summary` counting its versions separately:

- A new library model becomes a new value of an existing key
  (`electron.inelastic.model`, `electron.elastic.potential`,
  `electron.transport.secondaries`, `electron.transport.boundary`, a `band`
  `kind`, a `phonon` `preset`) and a new `physics.models` entry; existing
  values keep their meaning and defaults never change.
- New per-material data (for example a precomputed cross-section cache)
  becomes a new optional key of `[electron.materials.<name>]` that names a
  file. It must be read with the
  `lindhard::electron::data` loader of its type, so data without a
  provenance is refused, and recorded under `physics.materials` with its
  path, SHA-256 and provenance.
- The cross-section table cache is the one exception to the rule above, by
  decision (#168): it is a command-line flag (`--table-cache DIR`), not an
  input key, because it never changes a result (as with `--threads`, the
  input and its echo stay the same whether or not tables are reused), and a
  content-addressed directory keyed on every input of the build cannot name
  a stale file the way a hand-written path can. Its tables are still read
  with the `lindhard::electron::data` loader and echoed under
  `physics.materials` with their path, SHA-256 and provenance.
- A new tally becomes a key under `[electron.tally]`, an object under
  `results` and, for profiles, a new CSV file listed under `files`.
- Every table keeps `deny_unknown_fields`, and every default is echoed, so
  an input written today still means the same thing.
<!-- ANCHOR_END: output -->
