#!/usr/bin/env python3
"""Level-3 comparison of the thick-target bremsstrahlung yield of `lindhard`
electron runs with the measurements of Z. An, L. Tian, J. Zhu and M. Liu
(issue #566; data and schema: validation/data/README.md, "Thick-target
bremsstrahlung yields").

Standard library only.

    bremsstrahlung.py --datasets     datasets and provenance rows only
    bremsstrahlung.py --check        the above, and the committed results
                                     against the dataset (exit 1 if one is
                                     missing or inconsistent)
    bremsstrahlung.py --run [--histories N] [--targets Al ...] [--energies E ...]
                           [--models kramers-born elwert-born]
                           [--output PATH]
                                     run `lindhard` (LINDHARD_BIN or a release
                                     build) and write the results. A partial
                                     selection or fewer than 10 million histories
                                     per point requires a separate --output.
                                     The default for a full run is
                                     validation/experiments/bremsstrahlung_results.json.
    bremsstrahlung.py --run --sector
                           the elwert-born runs with the exit azimuth binned,
                           written to bremsstrahlung_sector_results.json.
                           Each published file requires a complete run of its
                           own mode. Use a separate --output for partial runs.
    bremsstrahlung.py --run --detector
                           the elwert-born point-detector runs (the example
                           `brems_point_detector`; LINDHARD_DETECTOR_BIN or a
                           release build), written to
                           bremsstrahlung_detector_results.json
    bremsstrahlung.py --markdown     print the table that validation/
                                     update_docs.py splices into
                                     docs/validation.md

The simulated observable is the energy of the bremsstrahlung photons that
leave the front face of a thick target per incident electron and per steradian,
averaged over the 40 to 50 degree polar ring from the surface normal, over a
photon-energy window free of characteristic lines (the dataset's `window_kev`,
less its `exclude_kev`). The generation cutoff is the window's lower edge.
Scattering can reduce a photon's energy below that edge. The joint spectrum
records the actual exit energy summed in each energy and polar bin. Sum the
accepted bins and divide by their solid angle (0.774 sr).

`--sector` keeps the exit azimuths within 45 degrees of the detector's.

The measured observable is the yield at a single azimuth (45 degrees from the
surface normal, 90 degrees from a 45-degree incident beam, 0.00335 sr detector
solid angle). Comparing it with the polar-ring average assumes that the escaping
energy per steradian there equals the all-azimuth average. It does not: the
point-detector runs below put the detector 6 to 10 % under the ring.

The 0.5 keV energy bins align with the window and the excluded intervals.
The counting estimate is the inverse square root of the accepted photon
count. It assumes independent Poisson arrivals of equal energy and omits
variation in photon energy and correlations within a history.

`--detector` scores the uncollided yield along the central ray of the
detector aperture (a next-event estimate,
`lindhard/examples/point_detector/mod.rs`). The scattered share is counted
in the polar ring of the same run. The Al point ratios are 0.76 to 0.97.
These central-ray results alone leave the full aperture unresolved.

The historical ring, sector and central-ray sweeps select Al. The finite-aperture
Al and Ti sweep is run by bremsstrahlung_aperture.py.

Ring and sector ratios are reported against the 25% tolerance. `--check`
verifies the historical runs and the full-aperture comparison.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "lib"))
import dataset_checks  # noqa: E402
import lindhard_cli  # noqa: E402

REPO = lindhard_cli.REPO
DATA = HERE.parent / "data" / "bremsstrahlung"
RESULTS = HERE / "bremsstrahlung_results.json"
RUNS = lindhard_cli.RUNS / "bremsstrahlung"
TABLE_CACHE = RUNS / "table-cache"
PROVENANCE = dataset_checks.PROVENANCE
# The same runs with the joint spectrum split in azimuth (`--sector`).
SECTOR_RESULTS = HERE / "bremsstrahlung_sector_results.json"
AZIMUTH_BINS = 8
# The sector kept, either side of the detector's azimuth. The detector is at
# 90 degrees from the incident beam on the specular side, which is azimuth 0
# (the beam's `azimuth_deg`). Fixed before any sector result was seen.
SECTOR_HALF_DEG = 45.0
# Only the model that reproduces the ring average is run toward the detector;
# the Born spectrum already falls below the tolerance over the ring.
SECTOR_MODELS = ["elwert-born"]
# Histories per point of the sector runs: what fitted one CPU-hour for the five
# energies, not what the comparison needs. Fixed before any sector result.
SECTOR_HISTORIES = 4_000_000

# The point-detector runs.
DETECTOR_RESULTS = HERE / "bremsstrahlung_detector_results.json"
APERTURE_RESULTS = HERE / "bremsstrahlung_aperture_results.json"
DETECTOR_MODEL = "elwert-born"
DETECTOR_EXAMPLE = "brems_point_detector"
# Histories per point, by energy in eV: more where emissions are rare. Fixed
# before any full point-detector result was seen.
DETECTOR_HISTORIES = {5000.0: 10_000_000, 10_000.0: 4_000_000, 15_000.0: 2_000_000,
                      20_000.0: 2_000_000, 25_000.0: 2_000_000}
DETECTOR_SUMS = ["histories", "emitted", "detector_ev_per_sr", "ring_ev_per_sr",
                 "ring_uncollided_ev", "ring_scattered_ev", "ring_uncollided", "ring_scattered"]
DETECTOR_COUNTS = ["histories", "emitted", "ring_uncollided", "ring_scattered"]

# The polar bin containing the detector direction, integrated over all azimuths.
POLAR_LO_DEG, POLAR_HI_DEG = 40.0, 50.0
# Width of the simulated photon energy histogram, eV: the excluded intervals
# of the dataset are multiples of it, so its bins align with them.
ENERGY_BIN_EV = 500.0
# Ratio simulated / measured that counts as a reproduction.
REPRODUCTION_TOLERANCE = 0.25
# Optical data in the tree, by target (validation/data/optical).
OPTICAL_ELF = {"Al": "al_elf_hagemann1975.toml", "Ti": "ti_elf_werner_henke.toml"}
DENSITY_G_CM3 = {"Al": 2.6989, "Ti": 4.54}
Z = {"Al": 13, "Ti": 22}
DEFAULT_HISTORIES = 10_000_000
# Spectral models run at every point, by the name the summary records: the Born
# spectrum (the default) and the Born spectrum with the Elwert factor.
MODELS = ["kramers-born", "elwert-born"]
DEFAULT_ENERGIES_EV = [5000.0, 10_000.0, 15_000.0, 20_000.0, 25_000.0]
TABLE_MAX_EV = 25_000.0
SUMMARY = "electron_summary.json"

REQUIRED_TEXT = [
    "kind",
    "id",
    "target_state",
    "incidence_note",
    "observable",
    "uncertainty_note",
    "original_reference",
    "data_reference",
    "url",
    "extraction",
    "terms",
]


def check_dataset(path: Path, d: dict, provenance: str) -> list[str]:
    errs = dataset_checks.check_common(path, d, REQUIRED_TEXT, provenance)
    if d.get("kind") != "thick_target_bremsstrahlung_yield":
        errs.append("`kind` is not thick_target_bremsstrahlung_yield")
    if not isinstance(d.get("points"), list) or not d["points"]:
        errs.append("`points` missing or empty")
        return errs
    for i, p in enumerate(d["points"]):
        tag = f"points[{i}]"
        if not (dataset_checks.is_number(p.get("energy_ev")) and p["energy_ev"] > 0):
            errs.append(f"{tag}: `energy_ev` must be a positive number")
        if p.get("target") not in d.get("targets", []):
            errs.append(f"{tag}: `target` not in `targets`")
        if p.get("target") in Z and p.get("z") != Z[p["target"]]:
            errs.append(f"{tag}: atomic number differs from the target")
        if not isinstance(p.get("line_free"), bool):
            errs.append(f"{tag}: `line_free` must be true or false")
        if p.get("window_kev") is not None:
            lo, hi = p["window_kev"]
            if not (dataset_checks.is_number(lo) and dataset_checks.is_number(hi) and 0 < lo < hi):
                errs.append(f"{tag}: `window_kev` must be [lo, hi] with 0 < lo < hi")
            elif (p.get("target") in OPTICAL_ELF and p.get("line_free")
                  and any(edge * 1000.0 != ENERGY_BIN_EV * round(edge * 1000.0 / ENERGY_BIN_EV)
                          for edge in (lo, hi))):
                errs.append(f"{tag}: `window_kev` must align with {ENERGY_BIN_EV:g} eV bins")
            elif hi * 1000.0 != p.get("energy_ev"):
                errs.append(f"{tag}: the window's upper edge must be the electron energy")
            if not (dataset_checks.is_number(p.get("energy_kev_per_sr_electron"))
                    and p["energy_kev_per_sr_electron"] > 0):
                errs.append(f"{tag}: `energy_kev_per_sr_electron` must be positive")
            if not (dataset_checks.is_number(p.get("photons_per_sr_electron"))
                    and p["photons_per_sr_electron"] > 0):
                errs.append(f"{tag}: `photons_per_sr_electron` must be positive")
            if not (dataset_checks.is_number(p.get("unc_rel")) and 0 < p["unc_rel"] < 1):
                errs.append(f"{tag}: `unc_rel` must be in (0, 1)")
            for j, iv in enumerate(p.get("exclude_kev") or []):
                x, y = iv
                if not (dataset_checks.is_number(x) and dataset_checks.is_number(y) and lo < x < y < hi):
                    errs.append(f"{tag}: `exclude_kev[{j}]` must lie inside the window")
                elif any(e * 1000.0 != ENERGY_BIN_EV * round(e * 1000.0 / ENERGY_BIN_EV) for e in (x, y)):
                    errs.append(f"{tag}: `exclude_kev[{j}]` must be on multiples of {ENERGY_BIN_EV:g} eV")
            if p.get("exclude_kev") and not (isinstance(p.get("excluded_note"), str) and p["excluded_note"].strip()):
                errs.append(f"{tag}: `excluded_note` missing or empty")
    return errs


def energy_window_text(p: dict) -> str:
    """`[lo, hi]` of a point and its excluded intervals, for the table."""
    text = f"{p['window_kev'][0]:g}–{p['window_kev'][1]:g}"
    for a, b in p.get("exclude_kev") or []:
        text += f" minus {a:g}–{b:g}"
    return text


def load_datasets() -> list[dict]:
    files = sorted(DATA.glob("*.json"))
    return [d for _, d in dataset_checks.load_checked(files, check_dataset, "bremsstrahlung-yield")]


def runnable_points(datasets: list[dict], targets=("Al",)) -> list[dict]:
    """Line-free points of selected targets. The three historical sweeps used Al."""
    out = []
    for d in datasets:
        for p in d["points"]:
            if p["line_free"] and p.get("window_kev") and p["target"] in targets:
                out.append(p)
    return out


def solid_angle_sr(lo_deg: float, hi_deg: float) -> float:
    return 2.0 * math.pi * (math.cos(math.radians(lo_deg)) - math.cos(math.radians(hi_deg)))


def optical_elf(point: dict) -> Path:
    return HERE.parent / "data" / "optical" / OPTICAL_ELF[point["target"]]


def input_toml(point: dict, histories: int, model: str = MODELS[0], sector: bool = False) -> str:
    target = point["target"]
    lo_kev = point["window_kev"][0]
    elf = os.path.relpath(optical_elf(point), RUNS / run_id(point, model, sector))
    correction = 'coulomb_correction = "elwert"\n' if model == "elwert-born" else ""
    azimuth = f"azimuth_bins = {AZIMUTH_BINS}\n" if sector else ""
    return f"""# Generated by validation/experiments/bremsstrahlung.py; do not edit.
# Thick-target bremsstrahlung of {point['energy_ev'] / 1000.0:g} keV electrons on
# {target} at 45 degrees incidence, read at 45 degrees from the surface normal.

[electron.beam]
energy_ev = {point['energy_ev']!r}
tilt_deg = 45.0

[electron.transport]
cutoff_ev = 50.0

[electron.elastic]
model = "mott"
potential = "salvat-dhfs"

[electron.inelastic]
model = "penn-single-pole"

[electron.tables]
max_energy_ev = {TABLE_MAX_EV!r}

[electron.materials.{target}]
optical_elf = "{elf}"

[electron.bremsstrahlung]
cutoff_ev = {lo_kev * 1000.0!r}
{correction}
[electron.tally]
escape_energy_bins = 10
escape_polar_bins = 6

[electron.tally.photon]
energy_bins = {int(point['energy_ev'] // ENERGY_BIN_EV)}
polar_bins = 18
{azimuth}
[materials.{target}]
density_g_cm3 = {DENSITY_G_CM3[target]!r}
elements = [ {{ symbol = "{target}", atom_fraction = 1.0 }} ]

[target]
substrate = "{target}"

[run]
histories = {histories}
seed = 1
"""


def run_id(point: dict, model: str = MODELS[0], sector: bool = False) -> str:
    suffix = "_elwert" if model == "elwert-born" else ""
    suffix += "_sector" if sector else ""
    return f"{point['target'].lower()}_{int(point['energy_ev']) // 1000}kev{suffix}"


def detector_yield(front: dict, point: dict, half_azimuth: float | None = None) -> tuple[float, int]:
    """Sum exit energies and counts in the polar ring and detector energy window,
    over all azimuths or within `half_azimuth` degrees of the detector's."""
    if "joint_spectrum" not in front:
        raise ValueError("missing joint photon spectrum; rerun with an updated lindhard binary")
    lo, hi = (edge * 1000.0 for edge in point["window_kev"])
    exclude = point.get("exclude_kev") or []
    energy = 0.0
    count = 0
    # Both grids include every tally-window edge by construction. Binning.edge()
    # and the radians-to-degrees conversion may round an edge by a few ulps.
    for cell in front["joint_spectrum"]:
        left, right = cell["polar_deg"]
        if left < POLAR_LO_DEG - 1e-6 or right > POLAR_HI_DEG + 1e-6:
            continue
        if half_azimuth is not None:
            if "azimuth_deg" not in cell:
                raise ValueError("the joint photon spectrum has no azimuth bins")
            first, last = cell["azimuth_deg"]
            if first < -half_azimuth - 1e-6 or last > half_azimuth + 1e-6:
                continue
        a, b = cell["energy_ev"]
        if a < lo - 1e-6 or b > hi + 1e-6:
            continue
        if any(a < y * 1000.0 - 1e-6 and b > x * 1000.0 + 1e-6 for x, y in exclude):
            continue
        energy += cell["sum_ev"]
        count += cell["count"]
    return energy, count


def counting_uncertainty(count: int) -> float | None:
    """Relative Poisson counting estimate for the accepted photons."""
    return 1.0 / math.sqrt(count) if count else None


def yield_per_sr(energy_ev: float, histories: int, omega: float) -> float:
    return energy_ev / histories / omega / 1000.0


def simulate(binary: lindhard_cli.SweepBinary, point: dict, histories: int,
             model: str = MODELS[0], sector: bool = False) -> dict:
    label = run_id(point, model, sector)
    workdir = RUNS / label

    def launch(inp: Path, out: Path) -> None:
        proc = lindhard_cli.invoke(
            binary, ["run", str(inp), "--out", str(out), "--table-cache", str(TABLE_CACHE)]
        )
        if proc.returncode != 0:
            lindhard_cli.die(f"lindhard failed on {label}:\n{proc.stderr}")

    def read_summary(path: Path) -> dict | None:
        try:
            summary = json.loads(path.read_text())
            results = summary["results"]
            n = results["histories"]
            if type(n) is not int or n != histories:
                return None
            summary["software"]["git_describe"]
            summary["run"]["threads"]
            summary["input"]["electron"]["bremsstrahlung"]["cutoff_ev"]
            actual_model = summary["physics"]["transport"]["bremsstrahlung"]["model"]
            if actual_model != model:
                print(f"warning: {label}: summary model {actual_model!r}, expected {model!r}",
                      file=sys.stderr)
                return None
            # The CLI omits the entire photon report when none were generated.
            photons = results.get("photons")
            if photons is not None:
                photons["generated_per_primary"], photons["radiated_ev"], photons["escaped_ev"]
                front = photons.get("front")
                if front is not None:
                    front["count"], front["joint_spectrum"]
        except (OSError, ValueError, KeyError, TypeError):
            return None
        return summary

    summary, reused, _ = lindhard_cli.run_dir(
        workdir, input_toml(point, histories, model, sector), launch, SUMMARY, read_summary,
        f"{label} ({histories} histories)", binary_id=binary.sha256, data_files=[optical_elf(point)],
    )
    if reused:
        print(f"  reusing {label}", file=sys.stderr)
    photons = summary["results"].get("photons") or {}
    front = photons.get("front") or {"joint_spectrum": []}
    energy_in_bin, in_bin = detector_yield(front, point)
    omega = solid_angle_sr(POLAR_LO_DEG, POLAR_HI_DEG)
    simulated = yield_per_sr(energy_in_bin, histories, omega)
    measured = point["energy_kev_per_sr_electron"]
    extra = {}
    if sector:
        kept, kept_count = detector_yield(front, point, SECTOR_HALF_DEG)
        extra = sector_fields(kept, kept_count, histories, measured, simulated)
    return {
        **extra,
        "id": label,
        "target": point["target"],
        "energy_ev": point["energy_ev"],
        "window_kev": point["window_kev"],
        "exclude_kev": point.get("exclude_kev"),
        "incidence_deg": 45.0,
        "polar_window_deg": [POLAR_LO_DEG, POLAR_HI_DEG],
        "polar_solid_angle_sr": omega,
        "histories": histories,
        "seed": 1,
        "threads": summary["run"]["threads"],
        "measured_energy_kev_per_sr_electron": measured,
        "measured_unc_rel": point["unc_rel"],
        "simulated_energy_kev_per_sr_electron": simulated,
        "accepted_photons": in_bin,
        "counting_unc_rel": counting_uncertainty(in_bin),
        "ratio": simulated / measured,
        "photons_generated_per_primary": photons.get("generated_per_primary", 0.0),
        "radiated_ev_per_primary": photons.get("radiated_ev", 0.0) / histories,
        "escaped_ev_per_primary": photons.get("escaped_ev", 0.0) / histories,
        "escaped_energy_ev_in_window": energy_in_bin,
        "escapes_front": front.get("count", 0),
        "cutoff_ev": summary["input"]["electron"]["bremsstrahlung"]["cutoff_ev"],
        "brems_model": summary["physics"]["transport"]["bremsstrahlung"]["model"],
        "version": summary["software"]["git_describe"],
        "binary_sha256": binary.sha256,
    }


def sector_fields(energy: float, count: int, histories: int, measured: float,
                  ring: float) -> dict:
    """The yield within the azimuth sector and its ratios to the measurement
    and to the all-azimuth ring of the same run."""
    omega = solid_angle_sr(POLAR_LO_DEG, POLAR_HI_DEG) * SECTOR_HALF_DEG / 180.0
    simulated = yield_per_sr(energy, histories, omega)
    return {
        "sector_half_azimuth_deg": SECTOR_HALF_DEG,
        "sector_solid_angle_sr": omega,
        "sector_energy_ev_in_window": energy,
        "sector_photons": count,
        "sector_counting_unc_rel": counting_uncertainty(count),
        "sector_yield_kev_per_sr_electron": simulated,
        "sector_ratio": simulated / measured,
        "sector_over_ring": simulated / ring if ring else None,
    }


def ratio_range(run: dict) -> tuple[float, float] | None:
    """The sector ratio less and plus its measurement and counting
    uncertainties added in quadrature."""
    if run["sector_counting_unc_rel"] is None:
        return None
    u = math.hypot(run["measured_unc_rel"], run["sector_counting_unc_rel"])
    return run["sector_ratio"] * (1.0 - u), run["sector_ratio"] * (1.0 + u)


def within_tolerance(run: dict) -> bool:
    r = ratio_range(run)
    return (r is not None and r[0] >= 1.0 - REPRODUCTION_TOLERANCE
            and r[1] <= 1.0 + REPRODUCTION_TOLERANCE)


def energy_fits_window(energy_ev: float, count: int, window_kev: list[float], *,
                       accounted_ev: float = 0.0) -> bool:
    """Can `count` photons in the window supply the total beyond `accounted_ev`?

    Compare totals so rounding in the ring and sector sums is tolerated even
    when the energy left outside the sector is zero.
    """
    lo, hi = (accounted_ev + count * (edge * 1000.0) for edge in window_kev)
    slack = 1.0 + 1e-9
    return lo <= energy_ev * slack and energy_ev <= hi * slack


def consistent_sector(run: dict, measured: float) -> bool:
    """Given a valid ring acceptance, check its partition and the sector yields."""
    energy, count = run.get("sector_energy_ev_in_window"), run.get("sector_photons")
    window = run["window_kev"]
    ring = run.get("simulated_energy_kev_per_sr_electron")
    if (not dataset_checks.is_number(energy) or type(count) is not int
            or not 0 <= count <= run["accepted_photons"] or not dataset_checks.is_number(ring)):
        return False
    outside_count = run["accepted_photons"] - count
    if not (energy_fits_window(energy, count, window)
            and energy_fits_window(run["escaped_energy_ev_in_window"], outside_count, window,
                                   accounted_ev=energy)):
        return False
    for key, expected in sector_fields(energy, count, run["histories"], measured, ring).items():
        if expected is None:
            if run.get(key) is not None:
                return False
        elif not matches(run.get(key), expected):
            return False
    return True


def detector_fields(sums: dict, se_rel: float | None, point: dict) -> dict:
    """The yields, scattered fraction, ratio and sensitivity range of one
    point-detector run, from its sums over histories. A statistic the run is
    too sparse to give is None."""
    n = sums["histories"]
    omega = solid_angle_sr(POLAR_LO_DEG, POLAR_HI_DEG)
    detector = sums["detector_ev_per_sr"] / n / 1000.0
    ring = sums["ring_ev_per_sr"] / n / 1000.0
    scattered = (sums["ring_scattered_ev"] / sums["ring_uncollided_ev"]
                 if sums["ring_uncollided_ev"] else None)
    measured = point["energy_kev_per_sr_electron"]
    out = {
        "uncollided_detector_kev_per_sr_electron": detector,
        "estimated_ring_kev_per_sr_electron": ring,
        "detector_over_ring": detector / ring if ring else None,
        "counted_uncollided_ring_kev_per_sr_electron":
            yield_per_sr(sums["ring_uncollided_ev"], n, omega),
        "scattered_over_uncollided": scattered,
        "detector_standard_error_rel": se_rel,
    }
    if scattered is None:
        return {**out, "ratio": None, "ratio_range": None}
    # The scattered photons at the detector are not scored. The ring fraction is
    # added once, and the range varies it from nothing to twice. That is a
    # sensitivity study, not a bound on the scattered part at the detector.
    if se_rel is None:
        return {**out, "ratio": detector * (1.0 + scattered) / measured, "ratio_range": None}
    u = math.hypot(point["unc_rel"], se_rel)
    return {
        **out,
        "ratio": detector * (1.0 + scattered) / measured,
        "ratio_range": [detector / measured * (1.0 - u),
                        detector * (1.0 + 2.0 * scattered) / measured * (1.0 + u)],
    }


def batch_sums(batches: list[dict]) -> tuple[dict, float | None]:
    """Totals over the chunks of a run and the relative standard error of the
    detector score from their spread (None with no score or a single chunk)."""
    sums = {key: sum(b[key] for b in batches) for key in DETECTOR_SUMS}
    total, n, m = sums["detector_ev_per_sr"], sums["histories"], len(batches)
    if m < 2 or total <= 0:
        return sums, None
    spread = sum((b["detector_ev_per_sr"] - total * b["histories"] / n) ** 2 for b in batches)
    return sums, math.sqrt(spread * m / (m - 1)) / total


def detector_binary() -> Path:
    override = os.environ.get("LINDHARD_DETECTOR_BIN")
    target = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
    path = Path(override) if override else target / "release" / "examples" / DETECTOR_EXAMPLE
    if not path.is_file():
        lindhard_cli.die(f"{path} is missing: cargo build --release -p lindhard --example {DETECTOR_EXAMPLE}")
    return path.resolve()


def simulate_detector(binary: lindhard_cli.SweepBinary, point: dict, histories: int) -> dict:
    label = run_id(point, DETECTOR_MODEL) + "_detector"
    workdir = RUNS / label
    workdir.mkdir(parents=True, exist_ok=True)
    inp = workdir / "input.toml"
    # The input's relative data path is that of a run directory, like this one.
    inp.write_text(input_toml(point, histories, DETECTOR_MODEL))
    args = [str(inp), "--window",
            *(repr(edge * 1000.0) for edge in point["window_kev"])]
    for a, b in point.get("exclude_kev") or []:
        args += ["--exclude", repr(a * 1000.0), repr(b * 1000.0)]
    proc = lindhard_cli.invoke(binary, args)
    if proc.returncode != 0:
        lindhard_cli.die(f"{DETECTOR_EXAMPLE} failed on {label}:\n{proc.stderr}")
    out = json.loads(proc.stdout)
    (workdir / "point_detector.json").write_text(proc.stdout)
    if out["histories"] != histories or out["brems_model"] != DETECTOR_MODEL:
        lindhard_cli.die(f"{label}: the run is not the one asked for")
    sums, se_rel = batch_sums(out["batches"])
    return {
        "id": label,
        "target": point["target"],
        "energy_ev": point["energy_ev"],
        "window_kev": point["window_kev"],
        "exclude_kev": point.get("exclude_kev"),
        "brems_model": out["brems_model"],
        "cutoff_ev": out["cutoff_ev"],
        "seed": out["seed"],
        "version": out["version"],
        "binary_sha256": binary.sha256,
        "detector_polar_deg": 45.0,
        "detector_azimuth_deg": 0.0,
        "ring_polar_deg": [POLAR_LO_DEG, POLAR_HI_DEG],
        "measured_energy_kev_per_sr_electron": point["energy_kev_per_sr_electron"],
        "measured_unc_rel": point["unc_rel"],
        "sums": sums,
        **detector_fields(sums, se_rel, point),
    }


def consistent_detector_sums(sums: dict, window_kev: list[float]) -> bool:
    """Check whether the photon counts can supply the reported scores and energies."""
    if not all(dataset_checks.is_number(sums.get(k)) and sums[k] >= 0 for k in DETECTOR_SUMS):
        return False
    if not all(type(sums[k]) is int for k in DETECTOR_COUNTS):
        return False
    # The dipole density is at most 3/(8π) per steradian, and attenuation
    # only reduces it. The same upper bound applies to its ring average.
    max_score = sums["emitted"] * (window_kev[1] * 1000.0) * (3.0 / (8.0 * math.pi))
    if max(sums["detector_ev_per_sr"], sums["ring_ev_per_sr"]) > max_score * (1.0 + 1e-9):
        return False
    # An uncollided photon leaves with its emission energy, so it was scored.
    # A scattered one may have entered the window from outside it.
    if sums["ring_uncollided"] > sums["emitted"]:
        return False
    return all(energy_fits_window(sums[f"{kind}_ev"], sums[kind], window_kev)
               for kind in ("ring_uncollided", "ring_scattered"))


def check_detector(datasets: list[dict]) -> int:
    if not DETECTOR_RESULTS.is_file():
        print(f"error: {DETECTOR_RESULTS} is missing; run with --run --detector", file=sys.stderr)
        return 1
    runs = json.loads(DETECTOR_RESULTS.read_text())["runs"]
    errs = []
    points = {(p["target"], p["energy_ev"]): p for p in runnable_points(datasets)}
    have = [(r["target"], r["energy_ev"]) for r in runs]
    errs += [f"no result for {key}" for key in points if key not in have]
    errs += [f"unexpected or duplicate result for {key}" for key in set(have)
             if key not in points or have.count(key) > 1]
    if (error := build_error(runs)) is not None:
        errs.append(error)
    for r in runs:
        p = points.get((r["target"], r["energy_ev"]))
        if p is None:
            continue
        sums = r.get("sums") or {}
        if (not consistent_detector_sums(sums, p["window_kev"])
                or not dataset_checks.is_number(r.get("detector_standard_error_rel"))
                or not 0 < r["detector_standard_error_rel"] < 1):
            errs.append(f"{r['id']}: missing or invalid sums or standard error")
            continue
        if sums["histories"] < DETECTOR_HISTORIES[p["energy_ev"]]:
            errs.append(f"{r['id']}: too few histories")
            continue
        stored = {
            "brems_model": DETECTOR_MODEL,
            "cutoff_ev": p["window_kev"][0] * 1000.0,
            "window_kev": p["window_kev"],
            "exclude_kev": p.get("exclude_kev"),
            "detector_polar_deg": 45.0,
            "detector_azimuth_deg": 0.0,
            "ring_polar_deg": [POLAR_LO_DEG, POLAR_HI_DEG],
            "measured_energy_kev_per_sr_electron": p["energy_kev_per_sr_electron"],
            "measured_unc_rel": p["unc_rel"],
        }
        errs += [f"{r['id']}: `{k}` differs from the dataset or the set-up"
                 for k, v in stored.items() if r.get(k) != v]
        for k, v in detector_fields(sums, r["detector_standard_error_rel"], p).items():
            got = r.get(k)
            if isinstance(v, list):
                same = isinstance(got, list) and len(got) == len(v) and all(map(matches, got, v))
            else:
                same = got is None if v is None else matches(got, v)
            if not same:
                errs.append(f"{r['id']}: inconsistent `{k}`")
    for e in errs:
        print(f"error: {e}", file=sys.stderr)
    if errs:
        return 1
    print(f"ok: {DETECTOR_RESULTS} matches the dataset")
    return 0


def detector_table(results: dict) -> str:
    def cell(value, spec: str) -> str:
        return "—" if value is None else format(value, spec)

    lines = [
        "| Target | Spectrum | E₀ (keV) | Histories | Emitted photons | Standard error | Detector / ring | Scattered / uncollided | Detector / measured | Sensitivity range |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in results["runs"]:
        se = r["detector_standard_error_rel"]
        bounds = r["ratio_range"]
        span = "—" if bounds is None else f"{bounds[0]:.2f}–{bounds[1]:.2f}"
        lines.append(
            f"| {r['target']} | {r['brems_model']} | {r['energy_ev'] / 1000.0:g} "
            f"| {r['sums']['histories']:,} | {r['sums']['emitted']:,} "
            f"| {'—' if se is None else f'{se * 100:.1f}%'} | {cell(r['detector_over_ring'], '.3f')} "
            f"| {cell(r['scattered_over_uncollided'], '.3f')} | {cell(r['ratio'], '.2f')} "
            f"| {span} |"
        )
    return "\n".join(lines)


def write_detector_results(path: Path, runs: list[dict]) -> dict:
    result = {
        "experiment": "thick-target bremsstrahlung yield toward the detector (issue #566)",
        "observable": (
            "photon energy per steradian and incident electron leaving the front face toward "
            "45 degrees from the normal at azimuth 0, over the dataset's window less its excluded "
            "intervals. A next-event score of every emitted photon (dipole pattern about the "
            "electron's direction, attenuation to the face) gives the uncollided part; the "
            "scattered fraction counted in the 40 to 50 degree ring of the same run is added. "
            "The ratio range is a sensitivity study, not a bound: it adds the measurement "
            "uncertainty and the standard error in quadrature and varies the scattered "
            "fraction from 0 to twice the ring's. The score is the central ray of the "
            "measured 0.00335 sr aperture and the scattered fraction is not measured there, "
            "so these results decide no reproduction criterion"
        ),
        "runs": runs,
    }
    write_json_atomically(path, result)
    return result


def load_results() -> dict:
    return json.loads(RESULTS.read_text())


def consistent_yield(run: dict, measured: float) -> bool:
    n = run.get("histories")
    energy = run.get("escaped_energy_ev_in_window")
    omega = solid_angle_sr(POLAR_LO_DEG, POLAR_HI_DEG)
    if (type(n) is not int or n < 1
            or not dataset_checks.is_number(energy) or energy < 0
            or run.get("polar_window_deg") != [POLAR_LO_DEG, POLAR_HI_DEG]
            or not matches(run.get("polar_solid_angle_sr"), omega)):
        return False
    simulated = yield_per_sr(energy, n, omega)
    return (matches(run.get("simulated_energy_kev_per_sr_electron"), simulated)
            and matches(run.get("ratio"), simulated / measured))


def consistent_acceptance(run: dict) -> bool:
    """The ring's energy and count describe the same photons: each lies in the
    window, and together they are part of what escaped, which is part of what
    was radiated."""
    energy = run.get("escaped_energy_ev_in_window")
    count = run.get("accepted_photons")
    n = run.get("histories")
    window = run.get("window_kev")
    escaped = run.get("escaped_ev_per_primary")
    radiated = run.get("radiated_ev_per_primary")
    if (type(count) is not int or count < 0 or type(n) is not int or n < 1
            or not isinstance(window, list) or len(window) != 2
            or not all(dataset_checks.is_number(v) for v in [energy, escaped, radiated, *window])):
        return False
    slack = 1.0 + 1e-9
    return (energy_fits_window(energy, count, window)
            and energy / n <= escaped * slack
            and escaped <= radiated * slack)


def matches(value, expected: float) -> bool:
    return dataset_checks.is_number(value) and math.isclose(value, expected, rel_tol=1e-12)


def build_error(runs: list[dict]) -> str | None:
    # A git description alone cannot distinguish two builds from a dirty tree.
    first = runs[0] if runs else {}
    version = first.get("version")
    digest = first.get("binary_sha256")
    if not (isinstance(version, str) and version.strip()
            and isinstance(digest, str) and re.fullmatch(r"[0-9a-f]{64}", digest)):
        return "missing build version or invalid executable SHA-256"
    if any(r.get("version") != version or r.get("binary_sha256") != digest for r in runs):
        return "the comparison requires one lindhard build"
    return None


def check(datasets: list[dict], sector: bool = False) -> int:
    path = SECTOR_RESULTS if sector else RESULTS
    if not path.is_file():
        print(f"error: {path} is missing; run with --run", file=sys.stderr)
        return 1
    results = json.loads(path.read_text())
    runs = results["runs"]
    have = {(r["target"], r["energy_ev"], r.get("brems_model")): r for r in runs}
    if len(have) != len(runs):
        print("error: duplicate bremsstrahlung run", file=sys.stderr)
        return 1
    if (error := build_error(runs)) is not None:
        print(f"error: {error}", file=sys.stderr)
        return 1
    failed = False
    points = runnable_points(datasets)
    models = SECTOR_MODELS if sector else MODELS
    expected = {(p["target"], p["energy_ev"], m) for p in points for m in models}
    for target, energy_ev, model in sorted(set(have) - expected, key=str):
        print(f"error: unexpected result for {target} at {energy_ev} eV ({model})", file=sys.stderr)
        failed = True
    for p, model in ((p, m) for m in models for p in points):
        r = have.get((p["target"], p["energy_ev"], model))
        if r is None:
            print(f"error: no result for {p['target']} at {p['energy_ev']} eV ({model})",
                  file=sys.stderr)
            failed = True
            continue
        expected_id = run_id(p, model, sector)
        if r.get("id") != expected_id:
            print(f"error: {r.get('id')!r}: expected run ID {expected_id!r} for {model}", file=sys.stderr)
            failed = True
            continue
        count = r.get("accepted_photons")
        if not isinstance(count, int) or isinstance(count, bool) or not 0 <= count <= r["escapes_front"]:
            print(f"error: {r['id']}: invalid or missing accepted photon count", file=sys.stderr)
            failed = True
        elif r.get("counting_unc_rel") != counting_uncertainty(count):
            print(f"error: {r['id']}: inconsistent counting uncertainty", file=sys.stderr)
            failed = True
        measured = p["energy_kev_per_sr_electron"]
        if not consistent_acceptance(r):
            print(f"error: {r['id']}: the accepted energy disagrees with the accepted count, "
                  "window, or escaped and radiated energy", file=sys.stderr)
            failed = True
        elif sector and not consistent_sector(r, measured):
            print(f"error: {r['id']}: inconsistent azimuth-sector energy, count, yield or ratio",
                  file=sys.stderr)
            failed = True
        if not matches(r.get("measured_energy_kev_per_sr_electron"), measured):
            print(f"error: {r['id']}: the stored measured yield differs from the dataset", file=sys.stderr)
            failed = True
        if not matches(r.get("measured_unc_rel"), p["unc_rel"]):
            print(f"error: {r['id']}: the stored measurement uncertainty differs from the dataset",
                  file=sys.stderr)
            failed = True
        if not consistent_yield(r, measured):
            print(f"error: {r['id']}: inconsistent simulated yield or ratio", file=sys.stderr)
            failed = True
        elif r["histories"] < histories_of(sector):
            print(f"error: {r['id']}: expected at least {histories_of(sector):,} histories",
                  file=sys.stderr)
            failed = True
        if r.get("window_kev") != p["window_kev"]:
            print(f"error: {r['id']}: the stored window differs from the dataset", file=sys.stderr)
            failed = True
        if (r.get("exclude_kev") or []) != (p.get("exclude_kev") or []):
            print(f"error: {r['id']}: the stored excluded intervals differ from the dataset", file=sys.stderr)
            failed = True
    if failed:
        print("error: bremsstrahlung results check failed", file=sys.stderr)
        return 1
    print(f"ok: {path} matches the dataset")
    return 0


def histories_of(sector: bool) -> int:
    return SECTOR_HISTORIES if sector else DEFAULT_HISTORIES


def sector_table(results: dict) -> str:
    lines = [
        "| Target | Spectrum | E₀ (keV) | Histories | Ring / measured | Sector photons | Sector / ring | Sector / measured | Range | Within 0.75–1.25 |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in results["runs"]:
        bounds = ratio_range(r)
        span = f"{bounds[0]:.2f}–{bounds[1]:.2f}" if bounds else "—"
        sector_over_ring = f"{r['sector_over_ring']:.2f}" if r["sector_over_ring"] is not None else "—"
        lines.append(
            f"| {r['target']} | {r['brems_model']} | {r['energy_ev'] / 1000.0:g} | {r['histories']:,} "
            f"| {r['ratio']:.2f} | {r['sector_photons']} | {sector_over_ring} | {r['sector_ratio']:.2f} "
            f"| {span} | {'yes' if within_tolerance(r) else 'no'} |"
        )
    return "\n".join(lines)


def table(results: dict, datasets: list[dict]) -> str:
    lines = [
        "| Target | Spectrum | E₀ (keV) | Window (keV) | Measured (keV sr⁻¹ e⁻¹) | lindhard (ring average) | Ring / measured | Histories | Accepted photons | Approx. counting uncertainty |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in results["runs"]:
        uncertainty = r["counting_unc_rel"]
        label = f"{uncertainty * 100:.0f}%" if uncertainty is not None else "—"
        lines.append(
            f"| {r['target']} | {r['brems_model']} | {r['energy_ev'] / 1000.0:g} | {energy_window_text(r)} "
            f"| {r['measured_energy_kev_per_sr_electron']:.3g} ± {r['measured_unc_rel'] * 100:.0f}% "
            f"| {r['simulated_energy_kev_per_sr_electron']:.3g} "
            f"| {r['ratio']:.2f} | {r['histories']:,} | {r['accepted_photons']} | {label} |"
        )
    return "\n".join(lines)


def write_results(path: Path, runs: list[dict], sector: bool = False) -> dict:
    models = {r["brems_model"] for r in runs}
    spectra = " and ".join(model for model in MODELS if model in models)
    result = {
        "experiment": "thick-target bremsstrahlung ring-average yield compared with a detector at 90 degrees from a 45-degree electron beam (issue #566)",
        "observable": (
            "energy of bremsstrahlung photons leaving the front face per incident electron and "
            f"per steradian in the {POLAR_LO_DEG:g} to {POLAR_HI_DEG:g} degree bin from the surface "
            "normal (all azimuths, which the polar spectrum does not resolve; solid angle divided "
            "out), over the photon-energy window of the dataset less its excluded intervals; the "
            "generation cutoff is the window's lower edge. Joint polar and exit-energy bins "
            "sum accepted photon energies. The approximate counting uncertainty assumes "
            "independent Poisson arrivals and equal photon energies"
        ),
        "physics": (
            "salvat-dhfs elastic, penn-single-pole inelastic from the Hagemann (1975) optical ELF, "
            f"50 eV cutoff, transparent faces, no secondaries; {spectra} bremsstrahlung with the "
            "dipole emission pattern, photons followed with photon::PhotonTransport"
        ),
        "reproduction_tolerance": REPRODUCTION_TOLERANCE,
        "runs": runs,
    }
    if sector:
        result["experiment"] = ("thick-target bremsstrahlung yield in the azimuth sector about "
                                "the detector (issue #566)")
        result["observable"] += (
            f". The sector_ fields keep, of that ring, the exit azimuths within {SECTOR_HALF_DEG:g} "
            "degrees of the detector's (its ratio range adds the measurement and counting "
            "uncertainties in quadrature)")
    write_json_atomically(path, result)
    return result


def write_json_atomically(path: Path, result: dict) -> None:
    tmp = tempfile.NamedTemporaryFile(
        mode="w", encoding="utf-8", dir=path.parent, prefix=f".{path.name}.", delete=False
    )
    staged = Path(tmp.name)
    try:
        with tmp:
            json.dump(result, tmp, indent=1)
            tmp.write("\n")
        staged.replace(path)
    finally:
        staged.unlink(missing_ok=True)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datasets", action="store_true")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--markdown", action="store_true")
    ap.add_argument("--sector", action="store_true",
                    help="with --run or --markdown: the azimuth-sector runs and their table")
    ap.add_argument("--detector", action="store_true",
                    help="with --run or --markdown: the point-detector runs and their table")
    ap.add_argument("--histories", type=int, help="histories per point, for --run")
    ap.add_argument("--targets", nargs="+")
    ap.add_argument("--energies", nargs="+", type=float)
    ap.add_argument("--models", nargs="+", choices=MODELS)
    ap.add_argument("--output", type=Path, help="results destination for --run")
    a = ap.parse_args()
    if not (a.datasets or a.check or a.run or a.markdown):
        ap.print_help()
        return 2
    datasets = load_datasets()
    points = runnable_points(datasets)
    if a.detector and a.sector:
        ap.error("--detector and --sector are separate comparisons")
    if a.detector and a.models and set(a.models) != {DETECTOR_MODEL}:
        ap.error(f"the detector comparison runs {DETECTOR_MODEL} only")
    required = (DETECTOR_MODEL,) if a.detector else SECTOR_MODELS if a.sector else MODELS
    a.models = a.models or required
    if a.output is not None and not a.run:
        ap.error("--output requires --run")
    if a.run:
        wanted = [
            p for p in points
            if (a.targets is None or p["target"] in a.targets)
            and (a.energies is None or p["energy_ev"] in a.energies)
        ]
        mode = "detector" if a.detector else "sector" if a.sector else "ring"
        reserved = {"ring": RESULTS, "sector": SECTOR_RESULTS, "detector": DETECTOR_RESULTS,
                    "aperture": APERTURE_RESULTS}
        committed = reserved[mode]
        output = a.output or committed
        destination = output.resolve()
        for other, path in reserved.items():
            if other != mode and destination == path.resolve():
                ap.error(f"{path} is reserved for {other} runs")
        if not wanted:
            ap.error("no runnable points match the selection")
        if a.histories is not None and a.histories < 1:
            ap.error("--histories must be positive")
        if a.detector:
            # Any --histories is a different run from the published one.
            incomplete = len(wanted) != len(points) or a.histories is not None
        else:
            minimum_histories = histories_of(a.sector)
            histories = minimum_histories if a.histories is None else a.histories
            incomplete = (len(wanted) != len(points) or set(a.models) != set(required)
                          or histories < minimum_histories)
        if incomplete and destination == committed.resolve():
            ap.error("a partial or reduced-statistics run requires --output separate from the committed results")
        if not output.parent.is_dir() or output.is_dir():
            ap.error(f"invalid results file: {output}")
    if a.datasets or a.check:
        for d in datasets:
            print(f"{d['id']}: {d['targets']}, {len(d['points'])} points "
                  f"({sum(1 for p in d['points'] if p['line_free'] and p.get('window_kev'))} line-free); "
                  f"{d['data_reference'].split(',')[0]}")
        for p in runnable_points(datasets, OPTICAL_ELF):
            print(f"  aperture: {p['target']} {p['energy_ev']} eV, window {energy_window_text(p)} keV")
    if a.check:
        from bremsstrahlung_aperture import check as check_aperture
        if (check(datasets) or check(datasets, sector=True) or check_detector(datasets)
                or check_aperture(datasets)):
            return 1
    if a.run and a.detector:
        binary = lindhard_cli.SweepBinary(detector_binary())
        runs = []
        for p in wanted:
            n = DETECTOR_HISTORIES[p["energy_ev"]] if a.histories is None else a.histories
            print(f"running {p['target']} at {p['energy_ev']} eV ({n} histories)...", flush=True)
            runs.append(simulate_detector(binary, p, n))
        if (error := build_error(runs)) is not None:
            lindhard_cli.die(error)
        results = write_detector_results(output, runs)
        print(f"wrote {output}")
        print(detector_table(results))
    elif a.run:
        binary = lindhard_cli.SweepBinary(lindhard_cli.lindhard_binary())
        runs = []
        for model, p in ((m, p) for m in MODELS if m in a.models for p in wanted):
            print(f"running {p['target']} at {p['energy_ev']} eV, {model} "
                  f"({histories} histories)...", flush=True)
            runs.append(simulate(binary, p, histories, model, a.sector))
        results = write_results(output, runs, a.sector)
        print(f"wrote {output}")
        print(sector_table(results) if a.sector else table(results, datasets))
    if a.markdown and a.detector:
        print(detector_table(json.loads(DETECTOR_RESULTS.read_text())))
    elif a.markdown:
        print(sector_table(json.loads(SECTOR_RESULTS.read_text())) if a.sector
              else table(load_results(), datasets))
    return 0


if __name__ == "__main__":
    sys.exit(main())
