# Experimental reference data (level 3)

Published measurements that `lindhard` is compared against
([`docs/validation.md`](../../docs/validation.md) section 3). Everything here
is a measured fact cited to its paper. Code output (SRIM/TRIM tables and
others) is admissible data too ([`CONTRIBUTING.md`](../../CONTRIBUTING.md),
"Data"), but it lives elsewhere, labelled as code output, so that this
directory holds measurements only.

## Status

- **Cu–Ni under Ar+:** [alloys/](alloys/README.md) contains Ho et al.
  (1976), Tables 1–2: nine rows of erosion rates and fitted AES quantities,
  with source units, printed uncertainties and an unresolved 0.5 keV
  inconsistency. The same directory holds 22 measured total-yield markers
  from Betz (1980), Fig. 13, with two readings and a reproducible digitization
  record. Reference inputs only; no dynamic-target comparison yet.
- **High-fluence implant profile:** [implant/](implant/README.md) contains one
  measured SIMS profile, 50 keV Sb into Si at 5×10¹⁶ ions/cm² (Titze et al.,
  Fig. 3), 53 digitized marker centres with two reads. Normalized
  concentration, so shape and depth only. Reference input only; no comparison yet.

- **B in amorphous Si:** `ranges/b_{1,2,3,5,10,20}keV_asi_wach1982.json`,
  measured ranges of Wach and Wittmaack (1982) digitized from the compilation
  of Wittmaack and Mutzke (2017), Fig. 8 (#51). The script is in
  `digitize/`.
- **Sputter yields, Ar on Cu:** `sputtering/ar_cu_sputter_*.json`, 15
  measured sets (47 points, 0.2 to 10 keV, normal incidence) digitized from
  the compilation of Matsunami et al., IPPJ-AM-32 (1983), and cross-checked
  against Yamamura and Tawara, NIFS-DATA-23 (1995) (#69). Stored under an
  operator decision (#69) despite the compilations' cover notes; no figure
  image or fitted curve is stored.
- **Sputter yields, Ar on Si, Ag and Au:** `sputtering/ar_si_sputter_*.json`
  (4 sets, 19 points), `ar_ag_sputter_*.json` (9 sets, 34 points) and
  `ar_au_sputter_*.json` (12 sets, 44 points), same compilation, range and
  decision (#70). Every point has a manual second read
  (`digitize/secondread_ar_*_am32.json`), and the symbols that NIFS-DATA-23
  separates a second compilation read (`digitize/crosscheck_ar_*_nifs23.json`).
- **Stopping, protons in Cu:** `stopping/bader1956_p_cu.csv`, 15 values
  (50 to 600 keV) from Table I of Bader et al., Phys. Rev. 103, 32 (1956),
  in the `lindhard-stopping-data/1` format (#430). The authors' smoothed
  curve values; no uncertainty stated.
- **Stopping, protons in Cu and Au:** `stopping/madsen1953_p_cu.csv` and
  `stopping/madsen1953_p_au.csv`, 14 values each (359 to 2002 keV) from
  Tables IV and VI of C. B. Madsen, Mat. Fys. Medd. Dan. Vid. Selsk. 27,
  no. 13 (1953), converted from keV per mg/cm² (#483). No uncertainty stated.
- **Stopping, H, D, He and Li, 176 ion–target systems (74 target elements) (srim.org compilation):**
  `stopping/compilation/srim_org_stopping.csv`, 11,771 measured points digitized
  from the per-system plots of the srim.org compilation, each with candidate
  citation keys, an attribution grade and digitization uncertainties, plus
  `srim_org_bibliography.csv` (#486). CC0. Measured markers only, no SRIM
  curve stored; points hidden on top are recovered from the
  Experiment/Theory panel and flagged, and about 84 % of listed points are
  found. See [stopping/compilation/](stopping/compilation/README.md).
  Reference input only; not loaded by the stopping report yet.
- **Stopping in compounds (srim.org figures):**
  `stopping/compilation/srim_org_compounds.csv`, 263 points from the site's
  compound figures: H and He in water and polystyrene, He in five
  hydrocarbon gases, Li in polyimide, formvar and polysulphone. Units as
  printed per figure. CC0. See
  [stopping/compilation/](stopping/compilation/README.md#srim_org_compoundscsv).
- **Ranges (srim.org figures):** `ranges/compilation/srim_org_ranges.csv`,
  221 measured ranges of B, P and As in Si and He in air, with the printed
  legend keys checked against the site's citation lists (many Si keys name
  other systems and are flagged). CC0. See
  [ranges/compilation/](ranges/compilation/README.md).
- **Optical ELF, Al, Cu, glassy C and Au:**
  `optical/{al,cu,c,au}_elf_hagemann1975.toml`, ELF converted by
  `optical/ingest_hagemann.py` from Hagemann, Gudat and Kunz (1975) as
  transcribed in the CC0 refractiveindex.info database (Al and Cu #98, C and
  Au #148), with a second read against the scanned tables of DESY report
  SR-74/7 (`optical/secondread_hagemann1975.json`). Sum-rule test:
  `lindhard/tests/optical_sumrule.rs` (gated on the linear interpolation `elf()` serves: Al N_eff and P_eff,
  Cu N_eff, C N_eff and Au N_eff miss 5 % and are pinned with their
  explanation; power-law segments are kept as a labelled comparison, where C
  N_eff also misses).
- **Optical ELF, Au, second version:** `optical/au_elf_hagemann1975_t6.toml`,
  Table 6 of the same report (from reflectance, 1.5 to 350 eV) with Table 5
  outside, converted by `ingest_hagemann.py --patch` and second-read against
  the scan (#314). Used only by the `au-elf-table6` row of
  `experiments/se_yield_candidates.py`. Power-law N_eff misses by -12 % and
  is pinned; the seams at 1.5 and 350 eV are not smooth and are pinned too.
- **Optical ELF, Ti.** `optical/ti_elf_werner_henke.toml` joins the REELS ELF
  of Werner et al. through 70.5 eV to the Henke atomic scattering factors
  through 30 keV. `optical/ingest_ti.py` checks each input row against a
  second read. The join and source editions are in
  [the provenance ledger](../../docs/data-provenance.md).
- **Optical ELF, Si:** `optical/si_elf_yang2019.toml`, the bulk ELF of Yang
  et al., Phys. Rev. B 100, 245209 (2019), from REELS, 0.5 to 199 eV,
  digitized from their Fig. 7 by `digitize/yang2019_si_elf.py`, with a second
  read from their Fig. 6(b) (`digitize/secondread_si_yang2019.json`) (#125).
  Ends at 199 eV (no K shell): P_eff passes against the nonconductor target,
  N_eff (7.66 of 14) is pinned as the truncation.
- **Electron backscatter coefficients, C, Al, Si, Cu and Au:**
  `backscatter/eta_<el>_<author><year>.json`, 57 measured sets (one per
  original measurement and element, 380 points, 0.1 to 102 keV), transcribed
  from the tables of D. C. Joy's database (revision 01-01, 2001, read in its
  Internet Archive copy) by `backscatter/ingest_joy2001.py`, and re-read from
  the independent Akbari (2022) database
  (`backscatter/crosscheck_akbari2022.json`) (#148).
- **Secondary-electron yields, Al, Cu, Si and Au:** `se_yield/se_<el>_<author><year>.json`,
  44 measured sets (12 Al, 12 Cu, 10 Si including one amorphous, 10 Au),
  transcribed from the tables of D. C. Joy's database (Revision 01-01, 2001)
  by `digitize/joy_se_yield_ingest.py` (#149); one file per original
  measurement, never merged. The compilation states no angle of incidence
  and no per-set secondary-energy cutoff; see the schema below.
- **Thick-target bremsstrahlung yields, Al, Ti, Zr, Mo, W:** `bremsstrahlung/ttb_yield_an2018.json`, one dataset of 25 points (5 to 25 keV electrons at 45 degrees, photons read at 45 degrees from the surface normal; 18 points lie in windows free of characteristic lines, and for Al at 15 to 25 keV the window leaves out 7 to 9 keV, a peak at the position of Cu K alpha that is not a line of the target; 7 points carry a line group of the target or have no window), derived by `bremsstrahlung/ingest_an2018.py` from the published spectra of An et al. (2018), Mendeley Data (CC BY 4.0) (#566). The finite-aperture comparison uses all five Al windows and the four Ti windows from 10 through 25 keV. [Results by energy and model](../../docs/validation.md).
- **P and As in amorphous Si:** open gaps (#51). What was searched, and why
  the one source found could not be used, is in
  [`docs/data-provenance.md`](../../docs/data-provenance.md).

A dataset is added only when its numbers can be read from an accessible
source (a table, or a figure digitized as described below) whose terms allow
storing them. A dataset recalled from memory, or copied from a secondary
compilation whose own source is unclear, does not go in. A secondary source
is acceptable when it names the measurement and holds measured values only
(no SRIM/TRIM or other code output mixed in); cite both, and say which was
seen.

## Layout

```
validation/data/ranges/<id>.json      one dataset: metadata + moments
validation/data/ranges/<id>.csv       optional depth profile (depth_nm,value)
validation/data/sputtering/<id>.json  one measured sputter-yield set: metadata + points
validation/data/backscatter/<id>.json one measured electron backscatter set: metadata + points
validation/data/optical/<id>.toml     measured optical energy-loss functions (ELF)
                                      and the scripts that ingested them
validation/data/bremsstrahlung/<id>.json  one measured thick-target bremsstrahlung set: metadata + points
                                      and the script that derived it
validation/data/alloys/              cited alloy source tables and interpretation notes
validation/data/digitize/             scripts that digitized a figure (not run
                                      by the harness; may need numpy/Pillow/scipy),
                                      and their cross-check records
```

`validation/experiments/run.py` reads every `ranges/*.json` and
`sputtering/*.json`, checks it (see
"Enforced" below), runs `lindhard` on the same ion, energy, tilt and target,
and writes
`validation/experiments/results.json`; `validation/run.sh` turns that into the
level-3 table in `docs/validation.md`.

## Thick-target bremsstrahlung yield schema (`bremsstrahlung/<id>.json`)

One file per original measurement campaign, holding every (target, energy)
point. `id` is the file name, e.g. `ttb_yield_an2018`.

```json
{
  "kind": "thick_target_bremsstrahlung_yield",
  "id": "ttb_yield_an2018",
  "targets": ["Al"],
  "target_state": "as stated by the source",
  "incidence_deg": 45.0,
  "detector": { "polar_deg": 45.0, "azimuth_deg": 0.0, "active_diameter_mm": 4.0,
                "solid_angle_sr": 0.00335, "solid_angle_unc_sr": 0.00017 },
  "incidence_note": "what the source says about the beam, target and detector geometry",
  "observable": "what was measured, in which units, and what is integrated",
  "uncertainty_note": "the uncertainty the source states",
  "points": [
    { "target": "Al", "z": 13, "energy_ev": 25000.0, "line_free": true,
      "window_kev": [2.0, 25.0], "exclude_kev": [[7.0, 9.0]],
      "excluded_note": "what the excluded interval holds",
      "photons_per_sr_electron": 8.8892e-5, "energy_kev_per_sr_electron": 5.8041e-4,
      "unc_rel": 0.09, "second_read_rel_diff": [0.0, 1.0e-5] }
  ],
  "original_reference": "...", "original_doi": "...", "data_reference": "...", "data_doi": "...",
  "dataset_doi": "...", "url": "https://...", "dataset_sha256": "...",
  "extraction": "...", "terms": "...", "added": "YYYY-MM-DD"
}
```

Rules:

- Each point is the integral of a measured spectrum over a photon-energy
  window `[lo, electron energy]` in keV, less the intervals of
  `exclude_kev` (absent when there are none): `photons_per_sr_electron` and
  `energy_kev_per_sr_electron` (keV per sr per incident electron), per
  steradian in the detector direction.
- `line_free` is `false`, with `lines_inside` naming them, when a
  characteristic line group of the target lies inside the window; such a
  point carries no bremsstrahlung-only yield and is never compared.
  `window` is `null` when no line-free window exists below the electron
  energy.
- `exclude_kev` lists intervals of the window left out because the measured
  spectrum carries a line that is not the target's (today the peak at the
  position of Cu K alpha in the aluminium spectra at 15 to 25 keV);
  `excluded_note` says what it is. Each interval lies inside the window and
  its edges are multiples of 500 eV, so the simulated photon energy histogram
  of the comparison (0.5 keV bins) can leave out the same interval.
- `unc_rel` is the source's stated uncertainty (never zero);
  `second_read_rel_diff` is the relative difference between the two
  integration rules the ingest script applies to the same channels.
- The numbers come from the authors' published data files through the ingest
  script in the same directory; a value typed by hand is entered twice and
  diffed.
- Every dataset gets a row in [`docs/data-provenance.md`](../../docs/data-provenance.md)
  naming its `id`.

## Dataset schema (`ranges/<id>.json`)

```json
{
  "id": "b_5keV_asi_<firstauthor><year>",
  "ion": "B",
  "mass_amu": 11.009,
  "energy_ev": 5000.0,
  "tilt_deg": 7.0,
  "target": "Si",
  "target_state": "amorphous: pre-amorphized by Si+ or Ge+ implantation (state the dose)",
  "measured": {
    "method": "SIMS",
    "rp_nm": 0.0,
    "rp_unc_nm": 0.0,
    "drp_nm": 0.0,
    "drp_unc_nm": 0.0,
    "dose_cm2": 0.0
  },
  "profile_csv": null,
  "citation": "Authors, Journal Volume, Page (Year)",
  "short_citation": "Author (Year)",
  "doi": "10.xxxx/...",
  "primary_doi": "10.xxxx/... (if read from a secondary source)",
  "url": "https://... (where the source was read)",
  "source_location": "Table 2, row 3 (or Fig. 4, open squares)",
  "extraction": "transcribed from a table | digitized from a figure: tool, axis calibration, estimated digitizing uncertainty",
  "terms": "Facts, cited",
  "added": "YYYY-MM-DD"
}
```

Rules:

- `drp_nm` and `drp_unc_nm` are both `null` when the source gives no ΔRp;
  the level-3 table then shows only lindhard's value.
- `rp_unc_nm` and `drp_unc_nm` include the paper's stated uncertainty (for
  example the SIMS depth-scale calibration) and, for digitized values, the
  digitizing uncertainty. If the paper states none, say so in `extraction`
  and estimate it there; do not leave it zero.
- Moments must be the paper's own (or computed by us from the paper's
  profile, saying so in `extraction`). Profiles above a dose where the
  target state changes, or with a surface/oxide artefact, are flagged in
  `target_state`.
- Each dataset gets a row in [`docs/data-provenance.md`](../../docs/data-provenance.md)
  in the same PR, naming its `id`, with the source's licence or terms. If the
  terms do not allow storing the numbers, store none: record the citation and
  a note on how to fetch and derive them instead.

## Sputter-yield schema (`sputtering/<id>.json`)

One file per *original measurement set* (one reference, one ion-target
pair), holding all its points. `id` is the file name, e.g.
`ar_cu_sputter_<firstauthor><year>`.

```json
{
  "kind": "sputter_yield",
  "id": "ar_cu_sputter_<firstauthor><year>",
  "ion": "Ar", "mass_amu": null,
  "target": "Cu",
  "target_state": "as stated by the source, or 'not stated' and why",
  "incidence_deg": 0.0,
  "points": [
    { "energy_ev": 1000.0, "energy_unc_rel": 0.02, "yield": 2.0, "yield_unc_rel": 0.02,
      "note": "optional, e.g. why a symbol identity is inferred" }
  ],
  "original_reference": "Authors, Journal Volume, Page (Year)",
  "original_doi": "10.xxxx/... or null",
  "compilation": "the secondary source that was read",
  "compilation_figure": "Ar -> Cu",
  "compilation_pdf_page": 118,
  "compilation_symbol": "letter used for this reference in the figure",
  "compilation_table_ref": "where the compilation lists the reference",
  "url": "where the compilation was read",
  "crosscheck": { "compilation": "...", "figure": "...", "pdf_page": 0, "symbol": "...", "agreement": "...",
                  "second_read": "optional: a second symbol-location method in the same figure" },
  "extraction": "tool, axis calibration, symbol-location method, uncertainty",
  "reliability_note": "why the compilation treats the set as reliable",
  "terms": "Facts, cited; ...",
  "added": "YYYY-MM-DD"
}
```

Rules:

- Measured points only: never a compilation's fitted curve, and never a
  point the compilation marks as calculated (e.g. ACAT in NIFS-DATA-23).
- `energy_unc_rel` and `yield_unc_rel` are the digitizing uncertainties,
  never zero; say in `extraction` that the source gives no measurement
  uncertainty when it gives none.
- `incidence_deg` is required (normal incidence = 0); a later angular
  extension must not be mistaken for normal incidence.
- A symbol whose identity cannot be decided is not stored; the digitizing
  script lists it and why.
- Every set digitized from IPPJ-AM-32 is re-read independently from
  NIFS-DATA-23 where that figure separates it; the record is
  `digitize/crosscheck_ar_<target>_nifs23.json`, summarized in each
  `crosscheck` (`agreement`). A point the second compilation cannot separate
  is located a second time in the same figure by another method (a glyph box
  read by eye against the template centre); the record is
  `digitize/secondread_ar_<target>_am32.json`, summarized in
  `crosscheck.second_read` (Si, Ag and Au, #70).
- A second read beyond the combined uncertainty is either explained by a rule
  written in the digitizing script and replayable on the committed record, or
  reported as unexplained; beyond twice the combined uncertainty the point
  gets `"flag": "disagrees_between_compilations"` and is left out of the
  statistics (`energy_groups` in `validation/experiments/run.py`). No stored
  point is flagged at present.

## Backscatter-coefficient schema (`backscatter/<id>.json`)

One file per *original measurement set* and target, holding all its points;
sets of the same (E, Z) are never merged or averaged in the files.
`validation/experiments/backscatter.py` takes the median at run time.

```json
{
  "kind": "backscatter_coefficient",
  "id": "eta_<el>_<firstauthor><year>",
  "target": "Al", "z": 13,
  "target_state": "as stated by the source, or 'not stated'",
  "incidence_deg": 0.0,
  "incidence_note": "what the source says about the geometry",
  "eta_threshold_note": "the SE/BSE energy split, if the source states it",
  "points": [ { "energy_ev": 10000.0, "eta": 0.15, "eta_unc_abs": 0.005 } ],
  "original_reference": "Authors, Journal Volume, Page (Year)",
  "original_doi": "10.xxxx/... or null",
  "original_reference_note": "Crossref check, discrepancies, 'not opened'",
  "compilation": "the secondary source that was read",
  "compilation_set": "where in it (heading, data set number)",
  "compilation_reference_number": 2,
  "url": "where the compilation was read",
  "crosscheck": { "compilation": "...", "agreement": "...", "record": "..." },
  "extraction": "how the numbers were taken, and what the uncertainty is",
  "terms": "Facts, cited; ...",
  "added": "YYYY-MM-DD"
}
```

Rules:

- `eta_unc_abs` is never zero. When the source gives no measurement
  uncertainty, it is half a unit of the last printed digit and `extraction`
  says so.
- `incidence_deg` is required, as for sputter yields; only normal-incidence
  sets enter the comparison.
- A set whose original measurement cannot be named is not stored (the
  Akbari-only sets, `docs/data-provenance.md`).

## Secondary-electron-yield schema (`se_yield/<id>.json`)

One file per original measurement set (one reference, one material), id
`se_<el>_<firstauthor><year>` (the author and year as the compilation's
reference list prints them; a repeat gets `_2`).

```json
{
  "kind": "se_yield", "id": "se_cu_septier1985", "target": "Cu",
  "target_state": "as compiled; ...",
  "incidence_deg": null, "incidence_note": "not stated by the compilation ...",
  "points": [ { "energy_ev": 20.0, "energy_kev_printed": "0.02", "yield": 1.118, "yield_printed": "1.118" } ],
  "original_reference": "reference-list entry as printed", "compilation_reference_number": 81,
  "compilation": "...", "compilation_location": "Section 1(a), 'Copper' heading, data set #10 of 12",
  "url": "...", "extraction": "...", "se_energy_range": "...", "terms": "...", "added": "YYYY-MM-DD"
}
```

Rules:

- Values are the compilation's, as printed (including duplicate energies and
  the printed precision). Nothing is fitted, interpolated or normalised.
- `incidence_deg` is a number, or `null` with an `incidence_note` when the
  source does not say. The compilation says nothing about incidence, so every
  file is `null`; the simulation uses normal incidence and the comparison
  states that the measured sets' incidence is unconfirmed.
- The statistic that is compared (the "measured median" of E_max and δ_max)
  is defined in the docstring of `validation/experiments/se_yield.py` and in
  `docs/validation.md`; it uses only data sets that resolve their maximum.
- `validation/experiments/se_yield.py --check` requires the fields above, a
  positive energy and yield in every point, and a row in
  `docs/data-provenance.md` naming the `id`.

## Enforced

`validation/experiments/run.py` (and `--check`, which `validation/run.sh`
always runs) exits with an error naming the file and field if a dataset:

- lacks a non-empty `id` (equal to the file name), `ion`, `target`,
  `target_state`, `citation`, `source_location`, `extraction`, `terms` or
  `added`, or both of `doi` and `url`;
- has no positive `energy_ev`, `measured.rp_nm` or `measured.rp_unc_nm`, no
  `measured.method`, or a ΔRp without a positive uncertainty;
- has no row in `docs/data-provenance.md` that names its `id`.

and, for a sputter-yield dataset, if it:

- has a `kind` other than `sputter_yield`, or lacks a non-empty `id` (equal
  to the file name), `ion`, `target`, `target_state`, `original_reference`,
  `compilation`, `compilation_figure`, `extraction`, `terms` or `added`, or
  both of `original_doi` and `url`;
- has no positive `compilation_pdf_page`, no numeric `incidence_deg`, no
  points, or a point without a positive `energy_ev`, `yield`,
  `energy_unc_rel` or `yield_unc_rel`;
- has no row in `docs/data-provenance.md` that names its `id`.

and, for a backscatter dataset (`validation/experiments/backscatter.py
--check`), if it has a `kind` other than `backscatter_coefficient`, lacks a
non-empty `id` (equal to the file name), `target`, `target_state`,
`original_reference`, `compilation`, `compilation_set`, `extraction`, `terms`
or `added`, or both of `original_doi` and `url`, has no positive integer `z`,
no numeric `incidence_deg`, no points, a point without a positive
`energy_ev` or `eta_unc_abs` or with `eta` outside (0, 1), or no row in
`docs/data-provenance.md` that names its `id`.

`validation/experiments/test_run.py` (run by `validation/run.sh`) checks
that each of these failures is caught.

What the checker does **not** enforce (not schema rules at present): the
nominal plotting range of a figure (the stored points span 196.3 to
10 020 eV, and seven lie just outside 200-10 000 eV), any
particular wording of free-text fields such as `terms`, `target_state` or
`original_reference` (only that the required ones are non-empty), the
presence of `crosscheck` or `reliability_note`, and the absence of
additional top-level keys. Tightening any of these needs its own schema
decision, not an incidental check.

## Sensitivity scenarios (sputter yields, #78)

The level-3 sputter summary in `docs/validation.md` compares lindhard with
the median of **every** stored set; that is the baseline and it does not
change. Below it, a generated table repeats the comparison with sets whose
attribution or target state is doubtful left out. The scenarios are the
named table `SENSITIVITY_SCENARIOS` in `validation/update_docs.py`: each
row names existing dataset `id`s of one target and the place where the
caveat is stored (the dataset's `target_state` or `original_reference`, or
the "Titles that name another system" paragraph of `docs/validation.md`).
Nothing is inferred from prose, and the datasets carry no exclusion marker.
`update_docs.py` stops with a message naming the scenario if an `id` is
unknown, listed twice, or belongs to another target, if a caveat source is
not one of those three, or if two scenarios are identical.

For each scenario the remaining sets of the target are filtered **first**,
then regrouped by the unchanged `energy_groups` rule (2 % grouping, normal
incidence, flagged points left out, median). Leaving a set out can
therefore change a group's median and its representative energy, or remove
the group. The code yields are the committed ones (`results.json`, and the
RustBCA summaries where present): exact at a run energy, otherwise
interpolated linearly in log E - log Y between the two bracketing run
energies, for positive yields only. That interpolation approximates the
committed code curve; it is not a new simulation and not an uncertainty
estimate. Precomputed ratios are never interpolated and nothing is
extrapolated: an energy outside the runs is listed as unsupported and the
row is marked partial; a scenario with no remaining energies, or a code
that was not run, is reported as unavailable. The no-exclusion row is
recomputed by the same path and must reproduce the committed baseline to
its printed precision, or `update_docs.py` stops.
