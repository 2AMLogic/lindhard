# Examples

Input files for the `lindhard` command. The schema is in
[`../docs/cli.md`](../docs/cli.md); energies are in eV, lengths in nm and
angles in degrees. The book's [examples gallery](../book/src/gallery/index.md)
walks through three of them with figures.

| File | What it shows |
|---|---|
| [`b_5keV_si.toml`](b_5keV_si.toml) | 5 keV B into amorphous Si, 7° off normal: a pure-element substrate, a chosen `E_d`, and a dual-Pearson fit of the depth profile |
| [`as_50keV_si_sio2.toml`](as_50keV_si_sio2.toml) | 50 keV As into Si through a 10 nm SiO₂ screen: a compound material, a finite layer over a substrate, and per-element energy overrides |
| [`ar_1keV_cu.toml`](ar_1keV_cu.toml) | 1 keV Ar onto Cu at normal incidence: backscattering and sputtering, with escape spectra and lateral profiles |
| [`b_5keV_si_masked.toml`](b_5keV_si_masked.toml) | 5 keV B into Si through a patterned SiO₂ hard mask: a masked region over a substrate described with `[[target.solids]]`, where the listing order decides who owns an overlap (the mask listed first cuts into the block) |
| [`b_5keV_si_crystal.toml`](b_5keV_si_crystal.toml) | 5 keV B into crystalline Si on the explicit (001) lattice with an in-plane `[010]` reference, 7° tilt, 22° azimuth and 300 K Debye vibration (`[[crystal]]`); not a validated channeling prediction |
| [`b_5keV_si_crystal_divergence.toml`](b_5keV_si_crystal_divergence.toml) | The crystalline-Si example with a `[beam.divergence]` table: Gaussian spread of 0.1° per plane about the nominal tilt; an input capability, not a validated channeling prediction |
| [`as_50keV_sio2_on_si_crystal.toml`](as_50keV_sio2_on_si_crystal.toml) | 50 keV As through a 10 nm amorphous SiO₂ layer into a crystalline Si substrate: `[[crystal]]` names only layer 1, the oxide stays amorphous; shows layer assignment, not interface physics |
| [`dynamic/as_1keV_si_film.toml`](dynamic/as_1keV_si_film.toml) | 1 keV As into a 10 nm Si film on Si with a `[dynamic]` table: the target composition and thickness change with fluence (adaptive steps, 2 nm slabs); writes `dynamic_*.csv` |
| [`stopping-table/b_si.toml`](stopping-table/b_si.toml) | Input of `lindhard stopping-table`, not `run`: stopping and CSDA range of B and P in Si and SiO2 on a log energy grid; writes `stopping_table.csv` and `.json` |
| [`electron/e_10keV_si.toml`](electron/e_10keV_si.toml) | 10 keV electrons into Si with an `[electron]` table: Mott elastic (stand-in potential), single-pole Penn inelastic, Kieft-Bosch secondaries, the surface barrier and a cylindrical deposition grid; writes `electron_summary.json` and `electron_*.csv`. Its optical ELF ([`electron/synthetic_plasmon_elf.toml`](electron/synthetic_plasmon_elf.toml)) and band parameters are **synthetic**, not Si data |
| [`sputtering_ar_cu_angle.toml`](sputtering_ar_cu_angle.toml) | 1 keV Ar onto Cu at one incidence angle (`beam.tilt_deg = 0`): the base input of the angle sweep in the book's [examples gallery](../book/src/gallery/sputtering-angle.md), which `validation/gallery.py` runs at several tilts and seeds; the angular dependence is an illustration, not a validated prediction |
| [`electron/e_10keV_resist_on_si.toml`](electron/e_10keV_resist_on_si.toml) | 10 keV electrons into a 100 nm resist layer on Si: an `[electron]` run with a `[[target.layers]]` entry and two materials, writing the same `electron_*.csv` files. Its optical ELF, band parameters and resist data are **synthetic**, not those of any resist or of Si; the output shows the layered-target mechanics, not a resist stack |
| [`electron/e_10keV_si_masked.toml`](electron/e_10keV_si_masked.toml) | 10 keV electrons into Si through a patterned resist layer: an `[electron]` run on a `[[target.solids]]` target (a laterally varying electron target, transparent faces only), with a Cartesian deposition grid across the resist edge. Its optical ELF, band parameters and resist data are **synthetic**, as above; the output shows the laterally varying target mechanics, not a resist pattern |

[`voxel-tally/`](voxel-tally/) holds a small synthetic voxel tally in the two
export formats (`example.csv`, `example.vtk`); see the book's
[Voxel tallies](../book/src/guide/voxel-tallies.md) page.

[`layout/`](layout/) holds the inputs of `lindhard import-layout`, not of
`run`: a small layout (`fixture.gds`, written by `klt draw` from
`fixture.json`), a process stack (`stack.toml`) and a base run description
without a target (`b_5keV_base.toml`). The import builds a `[[target.solids]]`
target from a window of the layout (silicon with an oxide-filled trench under
a screen oxide) and writes a complete input; the commands are at the top of
`stack.toml`, and the book's
[Layout cross-section import](../book/src/guide/layout-import.md) page
explains them. The layout is read by the pinned `klayout-tools`
(`../tools/klayout-tools.pin`).

```sh
cargo run -p lindhard-cli -- check examples/b_5keV_si.toml
cargo run --release -p lindhard-cli -- run examples/b_5keV_si.toml --out out/b_5keV_si
```

The `E_d` values, and the O energies in the SiO₂ example, are illustrative
model parameters, not recommendations.
