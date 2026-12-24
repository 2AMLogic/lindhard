# Structure file: what lindhard needs to build a `Stack`

Issue #1073 put four questions to lindhard about a structure file it does not
own: a JSON layer stack, specified outside this repository, that a reader
would turn into a `geometry::Stack`. This page is lindhard's answer. It
records what the code does today, checked on `main` at `c365e521`
(2026-12-24), and what a reader would need as a result. It is not a reader,
not a specification of the file, and not a commitment to build one.

## What a reader would build

- A [`Stack`](../lindhard/src/geometry/stack.rs) is an ordered list of
  homogeneous, laterally infinite layers. `x` is depth, measured from the
  front surface (`x = 0`), in metres. `Stack::new` takes `(material,
  thickness)` pairs front first and an optional semi-infinite substrate behind
  them. It takes each layer's front and back from a running sum that starts at
  0, and a finite thickness must be finite and positive
  (`GeometryError::InvalidThickness`). A depth exactly on an interface belongs
  to the deeper layer (`Stack::layer_at`). The front face is the entry surface:
  the entry point is the origin, and `x < 0` is vacuum. lindhard's own TOML
  input lists a target in the same order, `[[target.layers]]` front first and
  then an optional `target.substrate`
  ([`input/schema.rs`](../lindhard/src/input/schema.rs)).
- A [`Material`](../lindhard/src/material.rs) is a list of `(Z, relative
  weight)` pairs, normalised to atom fractions; a mass density in kg/m³; and
  per element `E_d`, `E_b` and `E_s`, left at lindhard's defaults (the
  element-table conventions for `E_d` and `E_s`, 0 eV for `E_b`). lindhard
  needs nothing else from a material record: the atomic weights come from its
  element table too.

## 1. The entry face: agree

The rule is that a reader reverses the list when `entry_face` is `top`, keeps
it when `entry_face` is `bottom`, and takes depths from the running sum in
that order. That is the conversion lindhard needs, with each thickness
multiplied by `length_unit_m` to give the metres `Stack::new` takes. The first
layer in that order is then the layer at the entry surface, and depth runs
from it, as in every `Stack`. With the file shown in the issue, the `Stack`
has `HfO2` from 0 to 4e-9 m, `SiO2` from 4e-9 to 5e-9 m and silicon from
5e-9 m without end. No condition.

## 2. An open layer: agree

A `Stack` has no open layer in front of a finite one. Its only semi-infinite
layer is the `substrate` argument of `Stack::new`: it comes last and has no
back face, and every layer before it has a finite thickness. So the order the
rule produces, with the open layer last as seen from the entry face, is the
only one lindhard can read, and lindhard has no use for a field that opens a
layer entered from below. Two consequences:

- An open layer on its own is a valid target (`Stack::semi_infinite`), so a
  file whose only layer is open is readable.
- A file with no open layer gives a `Stack` with no substrate. It has a back
  face at its total thickness (`Stack::back_face_m`), and a particle that
  reaches it leaves the target.

## 3. Lateral extent: confirmed

A `Stack` is laterally infinite, and `Stack::new` takes nothing but materials
and thicknesses. A reader built on it therefore reads none of
`lateral_extent`, `lattice_constant` or a doping region's `lateral` rectangle,
and has no use for `eps_r`: neither a `Material` nor a `Stack` layer holds a
lateral size, a lattice constant, a doping or a permittivity. lindhard's own
per-layer dose is reported per unit fluence on the same ground, that the
target is laterally infinite
([`tally/dose.rs`](../lindhard/src/tally/dose.rs)). Skipping these known
fields is the reader's rule; refusing a field it does not know is the file's.

`layers[].name` is not needed either: a `Stack` layer has no name. A reader
could keep it as the material's display name (`Material::with_name`, no effect
on the physics), which is the name the per-layer dose report prints.

## 4. The material: agree, with conditions

### A compound cannot be built without a density

`Material::build` returns `MaterialError::MissingDensity` for two or more
elements unless a density is passed in. For one element it takes the element
table's solid density where the table has one; it has none for the gases, for
Br and Hg, or for At and Fr. lindhard's own TOML input has the same rule:
`density_g_cm3` is required for a compound.

lindhard expects the density to come from the record of the shared material
library: its `mass_density`, in kg/m³, the unit `Material::from_atom_fractions`
takes. So
the library is enough once every compound record carries a density, and
version 1 needs no inline density for lindhard's sake. At the library revision
the issue describes, the records of the two oxides in its example carry none
(taken from the issue: the library is not in this repository and was not
read), so lindhard could not build those layers from the library as it
stands. A reader would refuse the layer with `MissingDensity`. It would not
put a density in its place. lindhard does give a compound a placeholder
density in one place, for a reason that does not hold here: the compound
target of a stopping-dataset row is built with `PLACEHOLDER_DENSITY_KG_M3`,
because a Bragg-rule cross section per atom does not depend on density
([`ion::stopping::dataset`](../lindhard/src/ion/stopping/dataset.rs)). In a
transport target the density sets the atom number density, and with it every
mean free path.

Of the ways to close the gap:

- The library adds `mass_density` to its compound records. This is the one
  lindhard asks for: it changes nothing in the file.
- The file carries an inline density for a layer. lindhard would read it in
  place of the record's value. It is not needed while the first holds.
- The reader asks its caller for one. That is an argument of the reader, not a
  field of the file, and a caller that gives none gets `MissingDensity`.

For a single element the record's density is optional: without one the element
table's is used, as in lindhard's own input. A record that carries more than
one `mass_density` has to say which applies; lindhard does not choose.

### `formula` is an acceptable source of stoichiometry

`Material` takes counts as relative weights and normalises them, so `SiO2` is
Si 1 and O 2. lindhard already has a parser for this: `parse_formula` in
`ion::stopping::dataset` reads an element symbol (case-sensitive) followed by
an optional positive count, so `SiO2`, `Al2O3` and `Si0.5Ge0.5` parse. It
rejects parentheses and a repeated element, so a formula has to be in that
form, with each element written once. The parser is private to that module; a
`Stack` reader would move it to a shared module, which is work inside
lindhard and changes nothing in the record. The record does not need to add
fractions. `elements` is not needed to build the material; a reader can use it
to check the formula.

### What a reader does with `material.phase`

It uses it to select the record, and for nothing else.
`lindhard::material::Phase` has two variants, `Solid` and `Gas`, and a
material is a `Gas` only when it was given a `gas` spec, a pressure and a
temperature from which its density follows. Crystalline or amorphous is not a
property of a `Material`. A layer is crystalline when a `[[crystal]]` block of
the run input names it, together with a lattice preset, a surface normal and a
reference direction; every layer not named stays amorphous. A layer marked
`crystalline` in the file is therefore amorphous in lindhard unless the run
input also assigns it a crystal. The assignment stays in the run input, which
is where the orientation and the lattice are given, and the reader accepts
any phase value, `unspecified` included.
