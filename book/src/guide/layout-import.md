# Layout cross-section import

`lindhard import-layout` builds a three-dimensional target from a window of a
GDSII or OASIS layout and a process stack. It writes the target, together
with a base run description, as one input file for `lindhard run`:

```sh
lindhard import-layout device.gds --stack stack.toml --region 1.5,0.5,2.5,1.5 \
  --base run.toml --out device.toml \
  --klt "uvx --from klayout-tools==$(cat tools/klayout-tools.pin) klt"
lindhard run device.toml --out out/device
```

The target is a [`[[target.solids]]`](input.md) scene, so no geometry is
written by hand and everything that runs on solids (ion and electron runs)
runs on an imported target. The command's flags and the stack keys are also
listed in
[`docs/cli.md`](https://github.com/2AMLogic/lindhard/blob/main/docs/cli.md).

## The pin

The GDSII or OASIS reader is the
[`klayout-tools`](https://pypi.org/project/klayout-tools/) package (MIT
licensed), a separate program that `lindhard import-layout` runs. Its version
is pinned in one file. `tools/klayout-tools.pin` links to that file in the
CLI source. Cargo packages it and compiles the pin into the binary. Bump
the pin in its own change and repeat the checks on this page with

```sh
cargo test -p lindhard-cli --test import_layout -- --ignored
```

These tests run the pinned release through `uvx` (set `LINDHARD_TEST_KLT` to
use another command). To run the pinned release yourself without installing
anything:

```sh
uvx --from "klayout-tools==$(cat tools/klayout-tools.pin)" klt --help
```

**Supported versions.** Before reading polygons the importer checks that
`klt --version` reports exactly the pinned release. It accepts only
`schema_version` 1 and records both versions in the generated file.

## What the pinned release offers

Checked on 2027-01-01 with 0.10.15, on the six-rectangle layout of
`examples/layout/` written with `klt draw`:

| Verb | Gives | Polygons? |
|---|---|---|
| `klt polygons --format json` | per layer and datatype, the flattened and merged polygons as a hull plus holes, in micrometres; the database unit; an optional `--region`; a `schema_version` | yes: this is what the import reads |
| `klt stats --per-layer --format json` | per-layer drawn area (`area_um2`, a raw sum with overlaps counted twice; `merged_area_um2` is the union), polygon and vertex counts | no; the reference of the area check below |
| `klt layers --flattened --format json` | layer and datatype list, shape counts, per-layer bounding box | no |
| `klt clip --region '[l,b,r,t]' -o out.gds` | a GDSII or OASIS stream of the window | only as a stream; used in the area check |
| `klt draw` | writes a stream from JSON shapes | write side only; it wrote the fixture |

The package's Python modules are private, and `klayout.db` is one of its
dependencies, not part of its contract. Neither is used.

## The export lindhard reads

The importer hashes the layout as it copies it to a private temporary file.
Both the polygon export and the layer survey read that copy, so replacing the
original file between calls cannot change which layers are checked.

The import runs `klt polygons <layout> --layer L/D ... --region=l,b,r,t
--max-polygons 0 --max-vertices 0 --format json` and reads these fields of
its output (the command's documented contract; other fields are ignored):

| Field | Use |
|---|---|
| `schema_version` | must be `1`; checked before anything else is read |
| `dbu_um` | the layout's database unit in micrometres; the grid every coordinate lies on |
| `truncated` | must be `false`; an export with polygons left out is refused |
| `layers[].layer`, `.datatype` | the pair a stack entry names |
| `layers[].polygon_count` | must equal the number of polygons listed |
| `layers[].merged_area_um2` | checked against the grid rings with the tool's rounding rule (below) |
| `layers[].polygons[].hull_um`, `.holes_um` | the outline of each merged polygon and of each of its holes, as `[x, y]` vertex lists |

**Units.** Coordinates are in micrometres, and each is a whole number of
database units times `dbu_um`. The import converts them back to grid
integers and refuses a vertex that is more than a thousandth of a database
unit off the grid. Target lengths are in nm: 1 um is 1000 nm.

**Merging.** Each layer is the union of its shapes over the whole cell
hierarchy: overlapping shapes count once and touching shapes join. This is
the rule behind `merged_area_um2` of `klt stats`. Shapes that touch only at a
corner come back as one polygon whose hull passes through that corner twice;
the import handles it.

**Region.** `--region` is required. The tool cuts the merged geometry to the
window: a polygon that crosses an edge of the window is cut at the edge, a
hole wholly inside the window stays a hole, and a hole the window cuts
through becomes part of the hull. The tool rounds the window to the database
unit, so the import requires the four edges to lie on that grid; otherwise
the target's window and the geometry cut to it would differ. Vertices outside
the window are refused.

**Caps.** By default the tool lists at most 10 000 polygons per layer and
leaves out polygons with more than 10 000 vertices, reporting `truncated:
true`. The import asks for no caps and still refuses a truncated export.

## The process stack

The process stack is a TOML file that lists the films of the target. Each
film that is patterned names one `(layer, datatype)` pair and says what the
drawn shapes mean:

```toml
{{#include ../../../examples/layout/stack.toml:stack}}
```

| Key | Required | Meaning |
|---|---|---|
| `material` | yes | the film's material: a key of `[materials]` in the base run description, an element symbol, or an inline material table, as for a `[[target.layers]]` entry |
| `thickness_nm` | yes | film thickness in nm; finite and positive |
| `layer` | no | `[layer, datatype]` of the layout layer that patterns the film. Without it the film is a blanket over the whole window |
| `rule` | with `layer` | `"mask"`: the material stays where the layer is drawn. `"etch"`: the material is removed where the layer is drawn |
| `fill` | no | with `layer` only: the material of the rest of the film (outside the shapes for `mask`, inside them for `etch`). Without it that space is vacuum |

The top-level `ignore` list names the layers that are left out on purpose.
**Every layer with geometry in the window must be mapped by a film or listed
in `ignore`**: the import asks the tool which layers have geometry there and
refuses a layer that is neither, so a layer is never dropped unnoticed. One
layer may pattern several films (a trench through two films, for example).

A film on a layer that has no geometry in the window is allowed: with `mask`
the film is all `fill` (or absent), with `etch` it is all `material`. A film
on a layer the layout does not carry at all is an error.

The films are flat slabs. There is no conformal deposition, no sidewall
angle and no topography: a film keeps its depth range whatever lies above
it.

## Stack order and coordinates

- **Depth.** The films are listed from the front surface, where the beam
  enters, into the depth, as `[[target.layers]]` are. Film 0 starts at depth
  `x = 0`; each film starts where the one before it ends. In process terms
  the first film is the last one made.
- **Lateral axes.** Layout `X` becomes target `y` and layout `Y` becomes
  target `z`, in nm, measured from the centre of the window: for a window
  `[left, bottom, right, top]` in um,
  `y = 1000 (X - (left + right) / 2)` and
  `z = 1000 (Y - (bottom + top) / 2)`.
- **Beam.** The beam must enter at the centre of the window on the front
  surface, `(0, 0, 0)`. The engine uses the bounds of the generated solids.
  The import fails if those bounds would shift the entry point sideways
  or deeper into the stack. A blanket or a filled front film covers the
  whole window and fixes the entry point. Positions in the outputs
  are in this frame, so `y` and `z` are distances from the beam axis. With
  `beam.azimuth_deg = 0` a tilted
  beam leans towards `+y`, which is layout `+X`; at 90 degrees it leans
  towards layout `+Y`.

The header of the generated file records the layout file and its SHA-256,
the top cell, the database unit, the window, the tool release, and for each
layer the number of merged polygons, their area and the number of convex
pieces they were cut into.

## From polygons to solids

Each merged polygon is cut into convex pieces along the horizontal lines
through its vertices. Between two consecutive lines, the polygon's edges,
sorted from left to right, bound its interior in pairs (the odd-parity rule
of scan-line polygon filling), which leaves holes out without treating them
separately. A piece with vertical sides is a `cuboid`; a piece with a
slanted side is the `intersection` of its bounding cuboid with a
`half_space` per slanted side. The distance of that side from the centre of
the window is computed on the layout grid, so a side through the centre has
`offset_nm = 0` for every window that is centred there. The pieces of a layer are joined in one
`union`, so a patterned film is at most two solids (the material and the
fill). A piece whose two sides continue across a line is extended instead of
cut there, so the number of pieces grows with the number of vertices.
Rectilinear layouts give cuboids only.

An `etch` film without a fill is the `difference` of the window slab and the
drawn shapes. Where a fill is given, the solid that owns the drawn shapes is
listed first and the slab of the other material after it, relying on the
rule that the first listed solid owns an overlap.

## The example

`examples/layout/` holds a small layout (`fixture.gds`, written by `klt
draw` from `fixture.json`), the stack shown above and a base run
description. Layer 1/0 is two overlapping rectangles; layer 1/1 is a 3 um
square frame with a 1 um square hole. The window `1.5,0.5,2.5,1.5` has a
corner of the 1/0 shape at its centre, so the imported target is silicon
with an oxide-filled trench in one quarter under a 5 nm screen oxide, and
the beam enters at the trench corner:

```sh
mkdir -p out
lindhard import-layout examples/layout/fixture.gds \
  --stack examples/layout/stack.toml --region 1.5,0.5,2.5,1.5 \
  --base examples/layout/b_5keV_base.toml --out out/layout.toml \
  --klt "uvx --from klayout-tools==$(cat tools/klayout-tools.pin) klt"
lindhard run out/layout.toml --out out/layout
```

The test `lindhard-cli/tests/import_layout.rs` does this on every pull
request with a stand-in for the tool that replays the pinned release's
recorded output (`lindhard-cli/tests/data/layout/`), then checks the
material inside and outside the trench and across each film boundary and
runs 300 histories. One of the `--ignored` tests under "The pin" does the same
with the pinned release itself, and checks that the recorded files and the
fixture are what that release writes, from GDSII and from OASIS.

## The area check

Two fields of the tool agreeing with each other would not show that the
import kept every polygon. The areas are therefore taken from the imported
geometry:

**At every import**, the importer checks `polygon_count` and makes two
area comparisons. A mismatch stops the import.

1. For each polygon, the shoelace formula on integer grid coordinates gives
   twice the exact area of the hull and each hole. The convex pieces must
   cover the hull minus its holes, including half grid squares. The tolerance
   is 0.01 grid square plus 1e-9 of the polygon area for interpolation and
   summation. The smallest grid triangle has area 0.5 grid square.
2. The pinned tool drops a half square from each ring before subtracting
   holes and summing polygons. The importer applies this rule only when
   comparing the rings with `merged_area_um2`. The tolerance is 0.01 grid
   square plus eight times the double-precision machine epsilon times the
   area for unit conversion and JSON rounding.

For example, a right triangle with legs of 1001 nm on a 1 nm grid covers
0.5010005 um2. The tool reports 0.501 um2 for one and 1.002 um2 for two
disjoint copies. The target retains the full 1.002001 um2. The second
`--ignored` test checks both cases and a triangular hole against the pin.

**In the tests**, the area of each layer is computed from the generated
`[[target.solids]]` (the footprints of the cuboids) and again from the
resolved target the transport runs on (counting the lattice points at
mid-depth of a film that hold its material). Both are compared with
`merged_area_um2` of `klt stats --per-layer` for the same extent:

| Case | Layer | Drawn area | `klt stats` merged area | Imported |
|---|---|---|---|---|
| overlapping rectangles, whole layout | 1/0 | 3 um2 | 2 um2 | 2 um2 |
| frame with a hole, whole layout | 1/1 | 8 um2 | 8 um2 | 8 um2 |
| window `0.5,0,1.5,0.5` | 1/0 | 1 um2 | 0.5 um2 | 0.5 um2 |
| window `0.5,0,1.5,0.5` | 1/1 | 0.5 um2 | 0.5 um2 | 0.5 um2 |

For the window, `klt stats` is run on the same window written out by `klt
clip`, since `klt stats` has no region of its own.

The tolerance there is 1e-9 um2, a thousandth of one grid square. The
fixture's vertices are whole numbers of its 1 nm grid, so each footprint is
a whole number of grid squares and each 50 nm lattice cell lies wholly
inside or outside every shape; only the rounding of the unit conversion,
about 1e-15 um2, is left.

## Errors

Every error stops the import before a file is written, and so before any
simulation:

| Condition | The message names |
|---|---|
| a thickness that is not finite and positive | `stack[i].thickness_nm` |
| `layer` without `rule`, or `rule` or `fill` without `layer` | `stack[i].rule`, `stack[i].fill` |
| a film on a layer the layout does not carry | `stack[i].layer` and the layer, with the tool's message |
| a layer with geometry in the window that no film maps and `ignore` does not list | the layer, as `L/D` |
| a `klayout-tools` release different from the pin | the actual and required releases |
| solids that shift the beam from the front centre of the window | the resolved entry point in nm |
| a `schema_version` other than 1 | the version |
| the tool marks the export as incomplete | `truncated: true` |
| a layer lists a different number of polygons from its `polygon_count` | the layer and both counts |
| a window edge off the database-unit grid | `--region` and the edge |
| an area or vertex that disagrees with the export | the layer |
| more than 100 000 convex pieces, counted once per film they pattern | the layer, and a smaller `--region` as the remedy |
| a base run description with a `[target]` table, or one that does not resolve with the generated target | the base file and the key |

## Limits

- **Vacuum.** A patterned film without a `fill` leaves vacuum. The engine
  ends a history when the particle leaves every solid, so a particle that
  crosses such a gap is counted as escaped and is not followed into the
  material behind it. Give a patterned film a `fill` unless that is what you
  want. For the same reason the centre of the window must lie in material at
  the front surface: lindhard refuses a target whose entry point is in
  vacuum.
- **Window faces.** The window's side faces are vacuum. Choose a window wide
  enough that neither the beam nor a cascade reaches them, and check that the
  lateral term of the energy budget is zero.
- **Cost.** A flight classifies every primitive of the scene, so the run time
  grows with the number of convex pieces. The header of the generated file
  gives that number per layer. An import stops at 100 000 pieces over all
  films.
- **Kinds of run.** The rules of `[[target.solids]]` apply: no `[[crystal]]`
  and no `[dynamic]`.
