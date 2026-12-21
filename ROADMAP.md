# Roadmap

lindhard is a clean-room, MIT-licensed Rust engine for Monte Carlo transport of
ions and electrons in matter, and it aims to be a complete open replacement for
SRIM/TRIM: the same problem class, none of its code, its published data used
with citation ([`README.md`](README.md), #630). It is driving toward four
validated capabilities: the amorphous ion core (M0), a low-energy electron
engine from about 10 eV to 50 keV (M1), crystalline implant with channeling and
dose-dependent damage (M2), and dynamic composition with 2D/3D geometry and
Python and WASM bindings (M3). A model counts as done only when it passes the
analytic, code-to-code and published-measurement checks of
[`docs/validation.md`](docs/validation.md), with deviations reported and not
hidden.

Status as of 2026-12-21, `main` @ `8e129b45`. This file orders the work. It is
not the evidence: results of record are in
[`docs/validation.md`](docs/validation.md), data sources in
[`docs/data-provenance.md`](docs/data-provenance.md), the design in
[`docs/architecture.md`](docs/architecture.md) and shipped changes in
[`CHANGELOG.md`](CHANGELOG.md). [`WORK_PLAN.md`](WORK_PLAN.md) defines the
milestones and carries a generated snapshot of the tracker; its hand-written
upper part is dated 2026-11-13, and where it disagrees with this file, this
file is the later reading.

## Where it stands

Released: [v0.0.1](https://github.com/2AMLogic/lindhard/releases/tag/v0.0.1)
(2026-11-19), on crates.io as `lindhard` and `lindhard-cli`
([`CHANGELOG.md`](CHANGELOG.md)). No Python wheel has been published (#959).

The table says, area by area, what is on `main` and what is open. Engine work
is open in the photon channel: photon transport is on `main`, but
bremsstrahlung (#566) is in the open PR #1016 and not on `main`, and
characteristic x-rays and Auger electrons (#567) are filed and not built.
Model work is also open where a source is missing (#111, #634, #638). The rest
of what is open is almost entirely validation against published measurements
and data entry from printed sources, and most of it waits on a readable source
or an operator ruling, not on agent work.

| Area | On `main` | Open |
|---|---|---|
| M0 amorphous ion core (#10, closed) | Validated at levels 1 to 3 ([`docs/validation.md`](docs/validation.md)) | Constants not yet checked against primary sources: #15, #45 |
| M1 electron engine (#11) | Mott elastic, Penn inelastic, secondaries, insulator losses, tallies, PSF fit, exposure, CLI `[electron]` | Backscatter gate #148 and resist-PSF gate #151; #557, #546, #111, #162; elastic reference gate is a recorded failure (#902) |
| M2 crystalline implant (#12) | Phase 1 lattice and Phase 2 engine steps (local stopping #513, overlayers #514) | Low-dose SIMS validation #515, then #516; #251. Phase 3 (dose effects) has no issues filed |
| M3 dynamic composition (#22) | 1-D and 2-D dynamic engines; Cu-Ni and Sb-in-Si comparisons run | Both success criteria unmet and restated (#998); focused-ion-beam validation #565, #561 |
| 2D/3D geometry (#25) | Voxel, mesh and CSG geometry; voxel tallies; `[[target.solids]]` input ([`docs/cli.md`](docs/cli.md)) | Layout cross-section import #434; #121 |
| Bindings (#28, closed) | Python package; WASM session and simulator, crystal targets included | First PyPI release #959; real-browser checks #469, #709; `[dynamic]` is rejected in WASM ([`lindhard-wasm/README.md`](lindhard-wasm/README.md)) |
| SRIM/TRIM parity (#630) | `stopping = "srim"` loader, gas targets, depth profiles, quick damage mode, spectrum primaries, `stopping-table`, `import-trim`, `export-srim` | Book tables #633, #658; compounds #634; straggling beyond Bohr #638 |
| Stopping-data library (#33, closed) | Loader, residual report, first primary-paper datasets | #497, #486, #503, #723; explorer #487 |
| Photon channel (#548) | Photon transport, library-only and opt-in (#562) | Bremsstrahlung #566 (PR #1016); characteristic x-rays and Auger #567 |

## Now

- **Bremsstrahlung in electron runs (#566)**, the one `loom:very-important`
  item. PR #1016 delivers the channel and the Al comparison; it is parked on a
  full-statistics rerun of the Al yields, and the issue's two-element
  measured-yield criterion is still open.
- **First PyPI release (#959).** Approved as v0.1.0 on 2026-12-06. Two things
  come before the tag: the operator's pypi.org trusted-publisher registration,
  and a merged release-preparation change, which #959's steps do not list.
  `main` is at version 0.0.1 and `CHANGELOG.md` has no 0.1.0 section, so a
  `v0.1.0` tag pushed today fails the tag preflight of both `release.yml` and
  `wheels.yml` and publishes nothing. The change sets the workspace version in
  `Cargo.toml`, refreshes `Cargo.lock` and turns `## [Unreleased]` in
  `CHANGELOG.md` into the 0.1.0 section ([`CONTRIBUTING.md`](CONTRIBUTING.md),
  "Releasing", steps 1 to 3). Then come the tag and the three-platform
  `pip install` check. Releases are cut by the operator. Whether 0.1.0 also
  waits on the M1 gates is open (question 1 below).

Nothing else open can be started by an agent today. Every other open issue is
held, all but one of them on an input listed under "Blocked and waiting". The
exception is #121 (under "Next"): its documentation has a reproducible case on
the released CLI, and it waits on a scope decision, not on an input.

## Next

Each of these follows one named item.

- **Characteristic x-rays and Auger electrons (#567)**: after #566, whose
  emission hook it shares.
- **SRIM book tables (#633) and the low-energy form check (#658)**: after the
  page scans are supplied; then compound corrections and the compound
  dictionary (#634).
- **Run the crystal model against the SIMS fixtures (#516)**: after the
  fixtures of #515 exist.
- **Lateral fate in `docs/cli.md` and `CHANGELOG.md` (#121)**: after one scope
  decision. The released CLI writes `lateral` to `ions.csv` when an ion leaves
  a `[[target.solids]]` target, which is CSG geometry, through a side face:
  the issue records a run with 98 lateral exits in 100 histories, and
  `docs/cli.md` still lists three fates. The issue's test criterion asks for a
  `lateral` fate from a voxel target, and no CLI or Python input builds one.
  The decision is whether the CSG case satisfies that criterion or the test
  waits for voxel input. The issue still carries its original voxel-input
  hold.

## Later

- **M2 Phase 3, dose effects**: damage accumulation with dechanneling, an
  amorphization threshold, and dose-dependent SIMS validation with calibrated
  parameter sets. Listed in #12 as blocked by Phase 2; no issues are filed.
- **Layout cross-section import (#434)**: needs a `klayout-tools` export of
  per-layer merged polygons as coordinates. The pinned release and the latest
  one checked do not offer it.
- **Dynamic and electron runs in the browser**: the WASM session rejects
  `[dynamic]`, and the CLI run driver cannot be used there
  ([`lindhard-wasm/README.md`](lindhard-wasm/README.md)).
- **Stopping-data explorer in the book (#487)**: after the digitized
  compilation (#497, #486).
- **More wheel platforms**: musllinux and Windows arm64 are not covered
  ([`lindhard-py/README.md`](lindhard-py/README.md)).
- **Recorded deferrals, each with the condition that lifts it**: the
  muffin-tin potential ([`docs/muffin-tin-deferral.md`](docs/muffin-tin-deferral.md)),
  a GPU backend ([`docs/gpu-feasibility.md`](docs/gpu-feasibility.md)), and a
  numerical DHF potential for the elastic reference gate (#902).

## Blocked and waiting

| Waiting on | Holds |
|---|---|
| A full-statistics rerun of the Al bremsstrahlung yields, committed to PR #1016 | #566, then #567 |
| The operator's pypi.org registration; a merged version, lockfile and changelog change before the tag | #959 |
| Operator authorization to run the #457 comparison plan, or a closure ruling | #148 |
| An openable measured resist PSF, and a legitimate PMMA optical ELF source (#162) | #151 |
| Scans of the SRIM book tables and pages (they stay out of the tree) | #633, #658, #634 |
| Published SIMS profiles (B, P, As in Si; a screen-oxide case) | #515, then #516 |
| Oen and Robinson, NIM 132, 647 (1976) | #251 |
| The primary stopping papers approved for purchase on 2026-12-06; the operator runs the purchase | #723 |
| A primary paper with readable values for B, P or As in Si | #503 |
| Two steps approved on 2026-12-06 and owned by the attended session: stage the srim.org mirror where workers can read it, and add the image, OCR and PDF tools (`magick`, `tesseract`, poppler) to the worker specification. The issue is then relabelled for the build | #497, then #486, #487 |
| A measured sputter yield against incidence angle; a published trench cross-section with stated numbers | #565; #561 (operator-held); parent #554 |
| A second, independent, openly readable concentration-versus-depth measurement at high fluence, preferably with a measured retained dose or sputter depth | [#22](https://github.com/2AMLogic/lindhard/issues/22) (second success criterion) |
| A readable electron depth-dose or interface measurement; a stopped-charge depth profile | #557; #546 |
| Chu (1976) or another readable straggling source | #638 |
| Primary sources for screening and element constants | #45, #15 |
| A sourced high-l phase-shift method | #111 |
| A quiet machine; an operator-run build measurement | #76; #360 |
| A person checking the simulator in a real browser | #469, #709, then #467 |
| An upstream `klayout-tools` polygon export | #434 |

## Not planned

- Reading, porting or transcribing code from SRIM/TRIM or any Tier B or Tier C
  program ([`CONTRIBUTING.md`](CONTRIBUTING.md)). Published data from those
  sources is admitted with a provenance row (#629).
- A copyleft dependency anywhere in the build ([`README.md`](README.md)).
- A second GDS or OASIS reader in this tree (#434, #25).
- Widening a pinned tolerance to make a validation gate pass
  ([`docs/validation.md`](docs/validation.md); #902, #148).
- Pair production in the photon channel
  ([`docs/architecture.md`](docs/architecture.md)).
- Descriptions of downstream applications, and any method that is not already
  published physics ([`CLAUDE.md`](CLAUDE.md), [`CONTRIBUTING.md`](CONTRIBUTING.md),
  "Disclosure").

## Open direction questions

1. `WORK_PLAN.md` records 0.1.0 as held until the M1 validation gates #148 and
   #151 close (decision of 2026-11-09). #959 approves v0.1.0 for the first
   PyPI release (2026-12-06) and names the pypi.org registration as the step
   owed first; it does not mention the gates. Does the #959 approval lift the
   gate, or does 0.1.0 still wait on #148 and #151?
2. M2 Phase 3 (damage accumulation, amorphization, dose-dependent SIMS) has no
   issues. Should it be filed now, or only after the low-dose SIMS validation
   (#515, #516) has reported?
3. #630 adds SRIM-compatible options and changes no default. Once the book
   tables are entered (#633), does the default stopping model change, and on
   what evidence?
4. #148 waits on a ruling: is the #457 comparison plan authorized to run, or
   does the backscatter gate close as a recorded and explained failure, as the
   elastic gate did (#902)?
5. `README.md` and `docs/README.md` name `WORK_PLAN.md` as the roadmap, and its
   hand-written upper part is five weeks stale. Should those pointers move to
   this file and that part be retired?
