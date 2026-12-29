# SRIM-style export format

`lindhard export-srim RUN_DIR` reshapes a completed ion run into text files
laid out as the SRIM book describes its own output files, so that a script
written for those files can read a lindhard run. The command is documented in
[`cli.md`](cli.md#srim-style-export-lindhard-export-srim); this page is the
line-by-line layout, with the page of the book behind each line. Code:
`lindhard-cli/src/export_srim.rs`.

**Status.** The export writes what the run holds and nothing else. Where a
run holds less than the chapter's file, less is written and the rest is named
in one note on stderr; a quantity is never zero-filled. lindhard's own files
(`summary.json` and the CSVs) remain the record of a run: the export prints
rounded values for the convenience of other readers.

## Source of the layout

The layout follows chapter 9, "TRIM: Output Files", of J. F. Ziegler, J. P.
Biersack and M. D. Ziegler, *SRIM: The Stopping and Range of Ions in Matter*,
in the copy its author publishes on srim.org:
<http://www.srim.org/SRIM/SRIM%2009.pdf> (41 pages; the file was created on
2007-12-14 and its first page says "This text is Chapter 9 of the SRIM
textbook (2008)"). SHA-256 of the file that was read:
`782f489ec8686e32c4a3534b88c275aecdcd4a0ea41cdcd742b56283f49eea59`; read on
2026-12-06.

Page numbers below (`9-1` to `9-41`) and table numbers (9-1 to 9-17) are that
chapter's own. [`CONTRIBUTING.md`](../CONTRIBUTING.md) cites the 2015 printing
for page numbers elsewhere in this tree; the pagination of this chapter in
that printing was not checked.

The columns headed “The chapter” quote lines from Tables 9-3, 9-4, 9-9,
9-14 and 9-16. The number-notation and banner tests also use examples from
Table 9-9. The run fixtures are synthetic, and the abridged export listings
below come from lindhard runs. The quoted data are listed in the
[provenance record](data-provenance.md#srim-output-file-layouts-643).

## Files

| File | Chapter | Written | What the chapter describes |
|---|---|---|---|
| `RANGE.TXT` | Tables 9-3 and 9-4, pp. 9-11 and 9-12 | always, with the ion column only | The final depth distribution of the ions and of the recoiling target atoms, with the range statistics |
| `BACKSCAT.txt` | Table 9-9, p. 9-19 | with `tally.per_ion = true` | The kinetics of the ions that left through the front face |
| `TRANSMIT.txt` | Table 9-10, p. 9-20 | with `tally.per_ion = true` | The kinetics of the ions that left through the back face |
| `LATERAL.txt` | Table 9-7, p. 9-17 | with `tally.per_ion = true` | The lateral and radial range and their straggling by depth |
| `VACANCY.txt` | Table 9-16, p. 9-30 | always, for a run that holds `damage_by_element_profile.csv` | Vacancies by depth, one column per target element, and the primary knock-ons caused by the ion |
| `IONIZ.txt` | Table 9-14, p. 9-26 | always, for a run that holds `energy_split_profile.csv` | Energy lost to the target electrons, by depth, by ions and by recoils |
| `PHONON.txt` | Table 9-15, p. 9-27 | not today | Energy lost to phonons, by depth, by ions and by recoils. Not a quantity the run holds: see [`PHONON.txt`](#phonontxt) |
| `SPUTTER.txt` | Tables 9-11 and 9-12, pp. 9-22 and 9-23 | not today | The kinetics of the sputtered target atoms |

The chapter is not consistent about the case of `txt`: its prose writes
`RANGE.TXT`, and some of its table titles write `LATERAL.TXT`, `BACKSCAT.TXT`
and `TRANSMIT.TXT`. The export uses the spelling of the prose that introduces
each file (`RANGE.TXT` on p. 9-9, `LATERAL.txt` on p. 9-16, `VACANCY.txt` on
p. 9-27, `IONIZ.txt` and `PHONON.txt` on p. 9-26, `SPUTTER.txt` on p. 9-21,
`BACKSCAT.txt` on p. 9-18 and `TRANSMIT.txt` on p. 9-20).

## `RANGE.TXT`

From `lindhard run examples/as_50keV_si_sio2.toml` (abridged):

```text
====== As into SiO2/Si =======
...
==================================================
      ION Distributions
See file :  summary.json   for details of calculation
 Ion    = As   Energy = 50   keV
============= TARGET MATERIAL ======================================
Layer  1 : SiO2
Layer Width=.10000E+03A  Layer #1- Density=6.615E22 atoms/cm3 = 2.2 g/cm3
  Layer # 1- Si = 33.3 Atomic Percent = 46.7 Mass Percent
  Layer # 1-  O = 66.7 Atomic Percent = 53.3 Mass Percent
Layer  2 : Si
Layer Width=substrate  Layer #2- Density=4.994E22 atoms/cm3 = 2.329 g/cm3
  Layer # 2- Si = 100  Atomic Percent = 100  Mass Percent
====================================================================
 Total Ions calculated = 2000
 Ion Average Range =    382.73 A   Straggling =    132.34 A
 Ion Lateral Range =     88.39 A   Straggling =     95.79 A
 Ion Radial  Range =    130.13 A   Straggling =     75.05 A
====================================================================
 Transmitted Ions = 0;  Backscattered Ions = 0
 (These are not included in Skewness and Kurtosis below.)
 Range Skewness =   0.4168  = [Σ(X-Rp)^3]/[N*Straggle^3]
 Range Kurtosis =   3.0320  = [Σ(X-Rp)^4]/[N*Straggle^4]
================================================================
  Table Distribution Units are >>>  Atoms / Angstrom / Ion  <<<
================================================================
   DEPTH         As
   (Ang.)       Ions
-----------  ----------
 .00000E+00  .00000E+00
 .10000E+02  .00000E+00
```

Line by line against Table 9-3 (p. 9-11) and Table 9-4 (p. 9-12). "Run" names
the key of `summary.json` a value comes from.

| The chapter | `lindhard export-srim` writes | Run |
|---|---|---|
| `====== B into W/SiO2/Silicon (Double Peak)      =======` | `====== <ion> into <layers joined by /> =======`. The parenthetical text is a title of that SRIM calculation; a lindhard run has none | `input.beam.ion`, `physics.target[].source` |
| `SRIM-2006.02` | `lindhard <version> (<git describe>)`, the binary that made the run | `software` |
| 50 `=` | verbatim | |
| `ION and final RECOIL ATOM Distributions` | `ION Distributions`: no recoil-atom column is written | |
| `See  SRIM Outputs\TDATA.txt for calculation details`, then a line of `=` | not written: there is no `TDATA.txt` | |
| `See file :  SRIM Outputs\TDATA.txt   for details of calculation` | `See file :  summary.json   for details of calculation` | |
| ` Ion    =  B   Energy = 200  keV` | the ion symbol and the energy in keV; `spectrum` for a beam with a `[beam]` spectrum | `input.beam.ion`, `input.beam.energy_ev` |
| `============= TARGET MATERIAL ======================================` | verbatim | |
| `Layer  1 : Tungsten` | one line per target layer, counted from 1 | `physics.target[].source` |
| `Layer Width=2.E+03A  Layer #1- Density=6.351E22 atoms/cm3 = 19.3 g/cm3` | the width in Å, or `substrate` for a semi-infinite layer (the chapter's targets are all finite); the atom density with four significant digits; `= <g/cm3>` only when the material records a mass density (a gas records none) | `front_nm`, `back_nm`, `atom_density_per_cm3`, `material.density_g_cm3` |
| `  Layer # 1-  W = 100  Atomic Percent = 100  Mass Percent` | one line per element of the layer: the atom fraction in percent, and the mass percent computed from the standard atomic weights | `material.elements[]` |
| 68 `=` | verbatim | |
| ` Total Ions calculated =13073.00` | an integer. TRIM counts the ion it was stopped on as a fraction (p. 9-26); lindhard has no partial ion | `results.histories` |
| ` Ion Average Range =      2.E+03 A   Straggling =      1.E+03 A` | the mean depth and its standard deviation in Å, two decimals. The chapter's own skewness formula below these lines makes `Straggle` the standard deviation with `N` in the denominator, which is lindhard's convention | `results.range.depth.mean_nm`, `.std_dev_nm` |
| ` Ion Lateral Range =      1.E+03 A   Straggling =      1.E+03 A` | mean of `abs(y)` and root mean square of `(abs(y) + abs(z))/2` in Å (eqs. 9-1 and 9-2, p. 9-15). Both are blank when no stopped-ion coordinates are available | `ions.csv` stopped primaries |
| ` Ion Radial  Range =      2.E+03 A   Straggling =      7.E+02 A` | mean and population standard deviation of the radial distance in Å (eq. 9-3, p. 9-15 and chapter 8, p. 8-25) | `results.range.radial.mean_nm` and `.std_dev_nm`, or stopped-ion coordinates when the summary omits the moments |
| 68 `=` | verbatim | |
| ` Transmitted Ions =;  Backscattered Ions =770` | both counts. (In the chapter the first value is blank.) | `results.primaries.transmitted`, `.backscattered` |
| ` (These are not included in Skewness and Kurtosis below.)` | verbatim, and true of lindhard's moments too: they are of the primaries that stopped | |
| ` Range Skewness = 000.3955  = [Σ(X-Rp)^3]/[N*Straggle^3]` | the skewness with four decimals and the formula as printed. The formula is lindhard's definition as well (`M3/N` over `(M2/N)^(3/2)`) | `results.range.depth.skewness` |
| ` Range Kurtosis = 002.1326  = [Σ(X-Rp)^4]/[N*Straggle^4]` | likewise; this is the kurtosis itself, not the excess over 3 | `results.range.depth.kurtosis` |
| 64 `=`, `  Table Distribution Units are >>>  Atoms / Angstrom / Ion  <<<`, 64 `=` | verbatim | |
| `   DEPTH          B          W          Si           O` | `DEPTH` and the ion symbol over the first data column | |
| `   (Ang.)       Ions     Tgt.Atoms   Tgt.Atoms   Tgt.Atoms` | `(Ang.)` and `Ions`. No `Tgt.Atoms` column is written | |
| `-----------  ----------  ---------- …` | one 10-dash group, for the ion column | |
| ` 700100.E-04  1.6391E-05  2.0148E-01 …` | one row per finite depth bin of the run: the lower edge in Å, then the stopped primaries per ion per Å | `depth_profile.csv` |

Where the summary omits moments, stopped-ion coordinates still determine the
lateral and radial fields, even for a single stop. Overall fields with no
samples are blank.

For a solid target, the title identifies a solid target and the material
block points to `input.target.solids` in the summary. The numbered layers
and widths shown above apply to planar stacks.

Three things in the chapter's table are not in lindhard's:

- **The `Tgt.Atoms` columns**, the final distribution of the recoiling target
  atoms (p. 9-12). No file of a run holds a depth profile of target atoms at
  rest.
- **The overflow bin.** The last row of `depth_profile.csv` also collects
  everything deeper than the grid and has no density. It is not a row, and
  the note says how many stopped primaries it holds. The chapter's table has
  exactly 100 rows over its viewing window (p. 9-12); lindhard has the grid of
  the run (`tally.depth_bin_nm`, `tally.depth_bins`).
- **The depth column.** On a 70 Å grid the chapter prints the first depth as
  `700100.E-04` (70.01 Å). The `RANGE.TXT` export uses the shallow edge
  from `depth_lo_nm`, so its first depth is zero.

## `LATERAL.txt`

All lateral and radial values here are offsets from the run's beam axis,
`results.range.beam_axis_nm` (`docs/cli.md`, "Beam axis"), subtracted from the
`ions.csv` coordinates. A run that does not record it and whose target is not a
layer stack gets no lateral or radial values.

Table 9-7 (p. 9-17) gives the title, the three overall range lines also used
in `RANGE.TXT`, and five data columns in Å. The export groups the stopped
primaries in `ions.csv` by their final `x_nm` on the run’s depth grid. Only
populated finite bins have rows. Stops in the overflow bin contribute to
the overall moments. A per-ion run with no stops has headers only.

| Column | Value within the bin, in nm before multiplication by 10 |
|---|---|
| Target depth | Lower edge from `depth_profile.csv` |
| Lateral projected range | Mean of `abs(y_nm)` |
| Projected straggling | Root mean square of `(abs(y_nm) + abs(z_nm))/2` |
| Lateral radial range | Mean of `r = hypot(y_nm, z_nm)` |
| Radial straggling | Population standard deviation of `r` |

The radial straggling definition appears in [chapter 8, p. 8-25](https://srim.org/SRIM/SRIM%2008.pdf#page=25).

## `BACKSCAT.txt` and `TRANSMIT.txt`

From a lindhard run of 5 keV boron on a 10 nm nickel film (abridged):

```text
================= lindhard 0.0.1 (v0.0.1-134-g11fd0d45) ==================
==========================================================================
= BACKSCAT.txt : File of Backscattered Ions                              =
= This file tabulates the kinetics of ions or atoms leaving the target.  =
= Column #1: S= Sputtered Atom, B= Backscattered Ion, T= Transmitted Ion.=
= Col.#2: Ion Number, Col.#3: Z of atom leaving, Col.#4: Atom energy (eV)=
= Col.#5-7: Last location:  X= Depth into target, Y,Z= Transverse axes.  =
=  Col.#8-10: Cosines of final trajectory.                               =
= lindhard Calc.=  B(5 keV) ==> Ni( .10000E+03 A )                       =
   Ion Atom     Energy       Depth      Lateral-Position          Atom Direction
  Numb Numb       (eV)        X(A)         Y(A)         Z(A)  Cos(X)  Cos(Y)  Cos(Z)
B     2   5  .32755E+02  .00000E+00   .68620E+02  -.31801E+02  -.8011   .3549  -.4819
B     7   5  .16715E+04  .00000E+00   .63474E+02   .14708E+03  -.4173  -.2774   .8654
```

The chapter states that `BACKSCAT.txt`, `TRANSMIT.txt` and `SPUTTER.txt` have
one format (pp. 9-19 and 9-20). Both files are the same except for the title
line and the letter of their rows.

| The chapter (Table 9-9, p. 9-19) | `lindhard export-srim` writes |
|---|---|
| `============================== SRIM-2006.02 ==============================` | lindhard's name, version and git describe of the run, centred in the same 74 columns |
| 74 `=` | verbatim |
| `= SRIM Outputs\BACKSCATSRIM Outputs\ : File of Backscattered Ions        =` | `= BACKSCAT.txt : File of Backscattered Ions … =`. The chapter prints this line as shown, which looks like a typesetting fault; lindhard writes the file name without the SRIM Outputs directory, as Table 9-10's title line does (`================  TRANSMIT.txt : File of Transmitted Ions  =============`) |
| the five column-description lines | verbatim |
| `= *** This data file is in the same format as TRIM.DAT (see manual)      =` | not written: a statement about SRIM's own files |
| `= TRIM Calc.=  B(200 keV) ==> Tungsten+SiO@2+Silicon( 7000 A)            =` | `= lindhard Calc.=  <ion>(<keV> keV) ==> <layers joined by +>( <finite depth in Å> A ) =`, with `+ substrate` after the depth for a semi-infinite layer. For solids, voxels and meshes, the calculation line gives `solid target` and the x span from the smallest front bound to the largest back bound |
| the two column-title lines | the same words. Their positions are lindhard's: the chapter's are not on a fixed grid |
| `B   18   5  .15625E+05 -44030E-07   .3389E+03  .1930E+04   -.7723  -.2483  .5846` | one row per particle, ten columns |

The columns, as the chapter describes them on pp. 9-19 and 9-20:

| # | Title | Meaning in the chapter | `ions.csv` |
|---|---|---|---|
| 1 | | `B` for a backscattered ion, `T` for a transmitted one | `fate` |
| 2 | `Ion Numb` | the sequential ion number | `index` + 1 (the chapter numbers ions from 1, `ions.csv` from 0) |
| 3 | `Atom Numb` | the atomic number of the atom leaving | the beam species (`results.escapes.species`, the one with `beam: true`) |
| 4 | `Energy (eV)` | its energy as it leaves the target | `energy_ev` |
| 5 | `Depth X(A)` | its position when it was declared backscattered or transmitted | `x_nm` |
| 6, 7 | `Y(A)`, `Z(A)` | its lateral position where it leaves | `y_nm`, `z_nm` |
| 8, 9, 10 | `Cos(X)`, `Cos(Y)`, `Cos(Z)` | the direction cosines of its final trajectory | `dir_x`, `dir_y`, `dir_z` |

`BACKSCAT.txt` holds the `ions.csv` rows whose fate is `backscattered` and
`TRANSMIT.txt` those whose fate is `transmitted`, in the order of the file.
With no such row the file has its eleven title lines and no row: the run
tallied the quantity and found none. The chapter notes that cos(X) is
negative for a backscattered ion and positive for a transmitted one; the
tests check that lindhard's rows agree.

Not in lindhard's files:

- **Transmitted target atoms.** The chapter's `TRANSMIT.txt` lists every
  particle that leaves through the back face. lindhard records final states of
  beam particles only; target atoms that leave through the back face
  (`results.recoils.transmitted`) are counted, not listed, and the note says
  so when there are any.
- **Beam particles that left through a lateral face** (`ions.csv` fate
  `lateral`, on a voxel-grid or CSG target) are in neither file, and the note
  names them.

## `IONIZ.txt`

From `lindhard run examples/b_5keV_si.toml` (abridged):

```text
====== B into Si =======
lindhard 0.0.1 (v0.0.1-245-g6375afee-dirty)
===========================================================
Total Ions calculated = 10000
Ionization Units are >>>> eV / Angstrom / Ion <<<<
===============================================================
  TARGET       IONIZ.       IONIZ.
  DEPTH         by           by
  (Ang)        IONS         RECOILS
----------- ----------- -----------
 .50000E+01  .49260E+01  .74935E+00
 .10000E+02  .50340E+01  .11843E+01
 ...
 .10000E+04  .00000E+00  .00000E+00
```

Line by line against Table 9-14 (p. 9-26). "Run" names the file of the run
a value comes from.

| The chapter | `lindhard export-srim` writes | Run |
|---|---|---|
| `---- Header Information omitted from Table ----` | The chapter does not print the header of this file (p. 9-26: it "indicates the version of TRIM used, the details of the ion and target structure, various collision parameters, and the final averages"). The two lines that open `RANGE.TXT` identify the run in its place: `====== <ion> into <layers joined by /> =======` and `lindhard <version> (<git describe>)` | `input.beam.ion`, `physics.target[].source`, `software` |
| 59 `=` | verbatim | |
| `Total Ions calculated =003859.69` | the same words, an integer. The chapter counts the ion it was stopped on as a fraction (p. 9-26); lindhard has no partial ion | `results.histories` |
| `Ionization Units are >>>> eV / Angstrom / Ion <<<<` | verbatim | |
| 63 `=` | verbatim | |
| `  TARGET       IONIZ.       IONIZ.`, `  DEPTH         by           by`, `  (Ang)        IONS         RECOILS` | verbatim. The chapter sets these titles by hand rather than on the grid of the rows; the export keeps them as its table prints them | |
| `----------- ----------- -----------` | verbatim | |
| `700100.E-04 7770.18E-02 2116.60E-03` | one row per finite bin, with three eleven-column fields giving its deeper edge in Å and the ion and recoil contributions to electronic energy loss in eV per ion per Å | `energy_split_profile.csv` |

- **The two data columns.** "IONIZ. by IONS" is the electronic loss of the
  beam particles and "by RECOILS" that of the recoil atoms of every
  generation: the nonlocal loss spread along each flight and the local loss
  at the collisions, the chapter's "Energy Loss to the Target Electrons"
  (p. 9-25). The two add up to `electronic_ev` of `energy_profile.csv` in
  every bin.
- **Units.** The run writes nm and eV per ion per nm; the file has Å and eV
  per ion per Å: Å = nm × 10 and per Å = per nm ÷ 10.
  Before writing, the export checks each of the four densities in every
  depth bin against its energy in eV divided by the history count and bin
  width in nm, allowing for floating-point rounding.
- **The rows.** The chapter collects the loss for its viewing window in
  100 channels (p. 9-25); lindhard writes the depth grid of the run
  (`tally.depth_bin_nm`, `tally.depth_bins`), every bin including the last.
  The ionization in the underflow and overflow rows of the CSV has no row,
  and the note gives those two energies per ion.
- **The depth column.** Table 9-14 gives "the depth of the bottom of each
  bin" (p. 9-26). For a 70 Å bin the chapter prints `700100.E-04`
  (70.01 Å) in its first row. The export takes `depth_hi_nm` from each
  finite CSV row and multiplies it by ten.

## `VACANCY.txt`

From `lindhard run examples/as_50keV_si_sio2.toml` (abridged):

```text
====== As into SiO2/Si =======
lindhard 0.0.1 (v0.0.1-271-ga7f182be-dirty)
  Ion and Target VACANCY production
 See file :  summary.json for calculation data
 Ion    = As   Energy = 50   keV
===========================================
 Total Ions calculated = 200
 Total Target Vacancies     = 1219.6 /Ion
 Total Target Displacements = 1300.4 /Ion
 Total Target Replacement Collisions = 80.805 /Ion
!! NOTE : 2nd Column below is number of Primary Knock-Ons !!
  ( PKO are number of Target Atoms Recoiling from the Ion.)
==========================================================
  Table Units are  >>>> Vacancies / (Angstrom – Ion)  <<<<
==========================================================
   DEPTH          As           Si           O
   (Ang.)     Knock-Ons    Vacancies    Vacancies
-----------  -----------  -----------  -----------
 .10000E+02   .10750E+00   .25100E+00   .34750E+00
 .20000E+02   .10550E+00   .39300E+00   .54800E+00
 ...
 .15000E+04   .00000E+00   .00000E+00   .00000E+00
```

Line by line against Table 9-16 (p. 9-30). "Run" names the key of
`summary.json` a value comes from. Unlike `IONIZ.txt`, the chapter prints
this file's header, and the export writes its lines with the run's values.

| The chapter | `lindhard export-srim` writes | Run |
|---|---|---|
| `  Ion and Target VACANCY production` | verbatim | |
| ` See file :  SRIM Outputs\TDATA.txt for calculation data` | ` See file :  summary.json for calculation data`: there is no `TDATA.txt` | |
| ` Ion    =  B   Energy = 200 keV` | the ion symbol and the energy in keV, as in `RANGE.TXT` | `input.beam.ion`, `input.beam.energy_ev` |
| 43 `=` | verbatim | |
| ` Total Ions calculated =13081.00` | the same words, an integer. The chapter counts the ion it was stopped on as a fraction (p. 9-26); lindhard has no partial ion | `results.histories` |
| ` Total Target Vacancies     = 940 /Ion` | the vacancies of the whole run per ion, in the grid and beyond it, with five significant digits in plain decimal notation | `results.damage.cascade.vacancies`, `results.histories` |
| ` Total Target Displacements = 1077 /Ion` | likewise, the displaced atoms | `results.damage.cascade.displacements` |
| ` Total Target Replacement Collisions = 137 /Ion` | likewise, the replacement collisions | `results.damage.cascade.replacements` |
| `!! NOTE : 2nd Column below is number of Primary Knock-Ons !!`, `  ( PKO are number of Target Atoms Recoiling from the Ion.)` | verbatim | |
| 58 `=` | verbatim | |
| `  Table Units are  >>>> Vacancies / (Angstrom – Ion)  <<<<` | verbatim | |
| 58 `=` | verbatim | |
| `   DEPTH          B            W           Si            O` | `DEPTH`, the ion symbol over the second column, then the symbol of each target element of the run, each centred over its column | `input.beam.ion`, `results.escapes.species` |
| `   (Ang.)     Knock-Ons    Vacancies    Vacancies    Vacancies` | `(Ang.)`, `Knock-Ons` under the ion, `Vacancies` under each element | |
| `-----------  -----------  -----------  -----------  -----------` | one 11-dash group per column, two spaces apart | |
| `700100.E-04  1198.08E-05  1744.28E-04  0000.00E+00  0000.00E+00` | one row per depth bin: the deeper edge in Å, then the primary knock-on atoms of the beam per ion per Å, then the vacancies of each element per ion per Å, each in an eleven-column field | `damage_by_element_profile.csv` |

- **The second column.** "The 2nd column of the datafile VACANCY.txt, Table
  9-16, “B Knock-Ons” refer to vacancies directly caused by the incoming
  boron ion. All the other columns include both ion and recoil cascade
  induced vacancies." (p. 9-30). lindhard counts one primary knock-on atom
  for every target atom displaced by a beam particle, a recoil of
  generation 1, where it was displaced. Summed over every row of
  `damage_by_element_profile.csv`, the column is
  `results.damage.nrt.pka_count`.
- **The element columns.** The vacancies of that element, displacements
  minus replacements, of every generation; a replacement is attributed to
  the element of the atom whose site was filled. Summed over the elements,
  they are the `vacancies` of `damage_profile.csv` in the same row.
- **Units.** The run writes nm and per ion per nm; the file has Å and per
  ion per Å: Å = nm × 10 and per Å = per nm ÷ 10. Before writing, the export
  checks each density against its count divided by the history count and
  the bin width, allowing for floating-point rounding, and each defect,
  summed over the elements and every row, against the summary.
- **The rows.** One row per depth bin of the run
  (`tally.depth_bin_nm`, `tally.depth_bins`), every bin including the last,
  as in `IONIZ.txt`. The knock-ons and vacancies in the underflow and
  overflow rows of the CSV have no row, and the note counts them.
- **The depth column.** The chapter prints the depth of the bottom of each
  bin with an offset of 0.01 Å, `700100.E-04` for 70.01 Å on its 70 Å grid,
  as in Tables 9-4 and 9-14. The export takes `depth_hi_nm` from each finite
  CSV row and multiplies it by ten.
- **The numbers.** The chapter's rows here have six digits with the
  mantissa in `[1000, 10000)` (`1198.08E-05`); the export keeps the notation
  of the other files, `.10750E+00`. Its header totals are not rounded to
  the chapter's integers, so a small count keeps its digits: a run with
  three vacancies in a thousand ions writes `0.003`, not `0`.

## `PHONON.txt`

Not written. The phonons of the chapter are not the lattice energy of a
lindhard run, so the run holds nothing the file could be reshaped from, and
nothing is zero-filled.

The chapter defines its phonons on p. 9-26: "If the transferred energy is
less than the Displacement Energy, then it is assumed that the atom returns
to its lattice site and its recoil energy is transferred into target
phonons." The same rule is restated on p. 9-27, and p. 9-34 spells out the
cases with `Ed` the displacement energy (lindhard's `E_d`), `Eb` the binding
energy of a lattice atom to its site (`E_b`) and `Ef` the energy below which
a moving atom is taken as stopped. A struck atom with `E2 < Ed` "will
vibrate back to its original site, releasing E2 as phonons"; a moving atom
with `E1 < Ed` left after a collision releases what it has left, `E1` or
`E1 + E2`, as phonons; and the energy of a displaced atom "is reduced by Eb
before it has another collision". No sentence of the chapter sends `Eb` to
the phonons.

The lattice energy of a run (`lattice_ev` of `energy_profile.csv`, the
`lattice` and `rest` terms of the energy budget) holds four kinds of term:

| Term of the run | In the chapter's phonons |
|---|---|
| The transfer of a collision that displaces no atom (`LatticeDeposit::Subthreshold`) | Yes: `E2 < Ed` released as phonons (p. 9-34) |
| The binding energy `E_b` of every displaced atom (`LatticeDeposit::Binding`) | No: the chapter subtracts `Eb` from the recoil and does not name it a phonon (pp. 9-27 and 9-34) |
| The transfer of weak collisions (`LatticeDeposit::Weak`), which a run has only with `weak_collisions > 0` | Not in the chapter's calculation at all |
| The kinetic energy of every particle where it stops (`rest`): a beam particle below `primary_cutoff_ev`, a recoil below `recoil_cutoff_ev`, or any recoil when `follow_recoils = false`, whose whole energy then enters at the depth where it was created | In kind only: the chapter's moving atom stops below `Ed` and carries its energy on until then, so the amount and its place follow another rule |

So the channel holds two terms the chapter does not count as phonons, and a
third whose amount depends on lindhard's cutoffs and on `follow_recoils`
rather than on `Ed`. The run records the channel as one sum per depth,
split by the particle that lost the energy but not by term, so the export
cannot reduce it to the chapter's phonons. Table 9-15 (p. 9-27) is left out
and the note says why.

## Numbers

- Data values are printed with five significant digits in the notation of the
  chapter's rows, a mantissa in `[0.1, 1)` and a signed two-digit exponent:
  `.33890E+03`, `-.44030E-07`, and `.00000E+00` for zero. The chapter's own
  rows show four or five, and Table 9-14 shows six with the mantissa in
  `[0.1, 10)` (`7770.18E-02`); `IONIZ.txt` keeps the notation of the other
  files.
- Direction cosines have four decimals and no leading zero, `-.7723`.
- The range, straggling and radial range in the header of `RANGE.TXT` have
  two decimals; its skewness and kurtosis four.
- The run's files keep full precision; a value read back from an export is
  rounded to the digits shown.

## What a run would need for the other files

Each is a tally the ion run does not keep today. The note names the file
whenever it is left out.

| File | What is missing |
|---|---|
| `PHONON.txt` | The chapter's phonon energy, which is not the lattice energy of a run: see [`PHONON.txt`](#phonontxt) |
| `SPUTTER.txt` | One line per sputtered atom. A run has the energy and angle spectra (`escape_spectra.csv`) and the yield by element (`results.sputtering`) |
| the `Tgt.Atoms` columns of `RANGE.TXT` | A depth profile of the target atoms at rest |
