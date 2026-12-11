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
                                     run `lindhard` (LINDHARD_BIN or a release
                                     build) and write
                                     validation/experiments/bremsstrahlung_results.json
    bremsstrahlung.py --markdown     print the table that validation/
                                     update_docs.py splices into
                                     docs/validation.md

The observable is the measured one: the energy of the bremsstrahlung photons
that leave the front face of a thick target per incident electron and per
steradian, in the direction of the detector (45 degrees from the surface
normal, 90 degrees from a 45-degree incident beam), over a photon-energy window
free of characteristic lines (the dataset's `window_kev`, less its
`exclude_kev`). The run puts the generation cutoff at the window's lower edge,
so every generated photon is inside the window, and reads the energy in the
40 to 50 degree bin of the polar spectrum, divided by the solid angle of that
bin. What escapes is compared, not what is generated.

The bin holds all azimuths about the surface normal: the escaping photons of
lindhard are uniform in azimuth (the polar spectrum is not resolved in it), so
the bin's value per steradian is what a detector anywhere on that cone reads.

An excluded interval is applied to the simulated spectrum through the photon
energy histogram of the front face (0.5 keV bins, their edges on the
interval's): the yield of the polar bin is multiplied by the fraction of the
face's escaped photon *energy* that falls inside the kept intervals. That
histogram holds photon counts, so each bin is weighted by its centre energy
(`kept_energy_fraction`); this is exact only for a spectrum flat within a bin
(the error is second order in the 0.5 keV bin width) and it assumes the energy
spectrum of the escaping photons is the same at every polar angle, because
the polar histogram is one-dimensional.

Only targets with optical data in the tree can be run; today that is Al.

The reproduction tolerance is reported, not gated: lindhard's yield is below
it (see the table), which is the open gap of the issue. `--check` fails only
on a missing or inconsistent result.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import subprocess
import sys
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

# The detector direction: the bin of the polar spectrum that is read.
POLAR_LO_DEG, POLAR_HI_DEG = 40.0, 50.0
# Width of the simulated photon energy histogram, eV: the excluded intervals
# of the dataset are multiples of it, so its bins align with them.
ENERGY_BIN_EV = 500.0
# Ratio simulated / measured that counts as a reproduction.
REPRODUCTION_TOLERANCE = 0.25
# Optical data in the tree, by target (validation/data/optical).
OPTICAL_ELF = {"Al": "al_elf_hagemann1975.toml"}
DENSITY_G_CM3 = {"Al": 2.6989}
Z = {"Al": 13}
DEFAULT_HISTORIES = 10_000_000
DEFAULT_ENERGIES_EV = [5000.0, 10_000.0, 15_000.0, 20_000.0, 25_000.0]
TABLE_MAX_EV = 25_000.0
CHUNK = 16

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
        if not isinstance(p.get("line_free"), bool):
            errs.append(f"{tag}: `line_free` must be true or false")
        if p.get("window_kev") is not None:
            lo, hi = p["window_kev"]
            if not (dataset_checks.is_number(lo) and dataset_checks.is_number(hi) and 0 < lo < hi):
                errs.append(f"{tag}: `window_kev` must be [lo, hi] with 0 < lo < hi")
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


def runnable_points(datasets: list[dict]) -> list[dict]:
    """The line-free points of targets the tree has optical data for."""
    out = []
    for d in datasets:
        for p in d["points"]:
            if p["line_free"] and p.get("window_kev") and p["target"] in OPTICAL_ELF:
                out.append(p)
    return out


def solid_angle_sr(lo_deg: float, hi_deg: float) -> float:
    return 2.0 * math.pi * (math.cos(math.radians(lo_deg)) - math.cos(math.radians(hi_deg)))


def input_toml(point: dict, histories: int) -> str:
    target = point["target"]
    lo_kev = point["window_kev"][0]
    elf = os.path.relpath(HERE.parent / "data" / "optical" / OPTICAL_ELF[target], RUNS / run_id(point))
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

[electron.tally]
escape_energy_bins = 10
escape_polar_bins = 6

[electron.tally.photon]
energy_bins = {int(point['energy_ev'] // ENERGY_BIN_EV)}
polar_bins = 18

[materials.{target}]
density_g_cm3 = {DENSITY_G_CM3[target]!r}
elements = [ {{ symbol = "{target}", atom_fraction = 1.0 }} ]

[target]
substrate = "{target}"

[run]
histories = {histories}
seed = 1
"""


def run_id(point: dict) -> str:
    return f"{point['target'].lower()}_{int(point['energy_ev']) // 1000}kev"


def kept_energy_fraction(bins: list, exclude: list) -> float:
    """Fraction of the escaped photon energy that lies outside `exclude`.

    `bins` is `(lo_ev, hi_ev, count)` of the photon energy histogram; each bin
    carries `count` photons at its centre energy. `exclude` is `[lo_kev,
    hi_kev]` intervals on bin edges. Returns `nan` without any energy.
    """
    total = kept = 0.0
    for a, b, count in bins:
        e = 0.5 * (a + b) * count
        total += e
        if all(b <= x * 1000.0 or a >= y * 1000.0 for x, y in exclude):
            kept += e
    return kept / total if total > 0.0 else float("nan")


def simulate(binary: Path, point: dict, histories: int) -> dict:
    workdir = RUNS / run_id(point)
    workdir.mkdir(parents=True, exist_ok=True)
    inp = workdir / "input.toml"
    inp.write_text(input_toml(point, histories))
    out = workdir / "out"
    proc = subprocess.run(
        [str(binary), "run", str(inp), "--out", str(out), "--table-cache", str(TABLE_CACHE)],
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        print(f"error: lindhard failed on {run_id(point)}:\n{proc.stderr}", file=sys.stderr)
        sys.exit(2)
    summary = json.loads((out / "electron_summary.json").read_text())
    spectra = out / "electron_photon_spectra.csv"
    lo_kev, hi_kev = point["window_kev"]
    exclude = point.get("exclude_kev") or []
    # Every polar bin inside the window, so the window need not be one bin.
    energy_in_bin = 0.0
    omega = 0.0
    # The front face's photon energy histogram inside the window (counts per
    # bin; `kept_energy_fraction` turns it into an energy share).
    window_bins = []
    covered = 0.0
    if spectra.exists():
        with spectra.open() as f:
            for row in csv.reader(f):
                if len(row) != 6 or row[0] != "front":
                    continue
                if (row[1] == "polar_deg" and row[2] != "-inf" and row[3] != "inf"
                        and float(row[2]) >= POLAR_LO_DEG - 1e-6
                        and float(row[3]) <= POLAR_HI_DEG + 1e-6):
                    energy_in_bin += float(row[4])
                    omega += solid_angle_sr(float(row[2]), float(row[3]))
                elif row[1] == "energy_ev" and row[2] != "-inf" and row[3] != "inf":
                    a, b, count = float(row[2]), float(row[3]), float(row[4])
                    covered += b - a
                    if a >= lo_kev * 1000.0 - 1e-6 and b <= hi_kev * 1000.0 + 1e-6:
                        window_bins.append((a, b, count))
    if omega == 0.0:
        print(f"error: no {POLAR_LO_DEG}-{POLAR_HI_DEG} degree bin in {spectra}", file=sys.stderr)
        sys.exit(2)
    # The histogram must cover the window up to its upper edge, and its bins
    # must be as wide as the excluded intervals are aligned on.
    width = covered / max(1, round(covered / ENERGY_BIN_EV))
    if (covered < hi_kev * 1000.0 - ENERGY_BIN_EV
            or abs(width - ENERGY_BIN_EV) > 1e-6 * ENERGY_BIN_EV):
        print(f"error: the photon energy histogram of {run_id(point)} covers {covered:g} eV "
              f"in bins of {width:g} eV, not the window up to {hi_kev * 1000.0:g} eV in "
              f"bins of {ENERGY_BIN_EV:g} eV", file=sys.stderr)
        sys.exit(2)
    if exclude:
        fraction = kept_energy_fraction(window_bins, exclude)
        if math.isnan(fraction):
            print(f"error: no photon energy in {run_id(point)} inside the window", file=sys.stderr)
            sys.exit(2)
        energy_in_bin *= fraction
    results = summary["results"]
    photons = results.get("photons")
    if photons is None:
        print(f"error: no photons in {run_id(point)}", file=sys.stderr)
        sys.exit(2)
    n = results["histories"]
    front = photons.get("front") or {}
    # Photons in the bin are not counted separately: this is the Poisson
    # estimate from the front-face count and the bin's share of the hemisphere,
    # which understates the error if the emission is peaked elsewhere.
    in_bin = front.get("count", 0) * omega / (2.0 * math.pi)
    stat_rel = 1.0 / math.sqrt(in_bin) if in_bin > 0 else float("inf")
    # The histogram's energy is in eV; the dataset's yield in keV.
    simulated = energy_in_bin / n / omega / 1000.0
    measured = point["energy_kev_per_sr_electron"]
    return {
        "id": run_id(point),
        "target": point["target"],
        "energy_ev": point["energy_ev"],
        "window_kev": point["window_kev"],
        "exclude_kev": point.get("exclude_kev"),
        "incidence_deg": 45.0,
        "polar_window_deg": [POLAR_LO_DEG, POLAR_HI_DEG],
        "polar_solid_angle_sr": omega,
        "histories": n,
        "seed": 1,
        "threads": summary["run"]["threads"],
        "measured_energy_kev_per_sr_electron": measured,
        "measured_unc_rel": point["unc_rel"],
        "simulated_energy_kev_per_sr_electron": simulated,
        "stat_rel": stat_rel,
        "ratio": simulated / measured,
        "photons_generated_per_primary": photons["generated_per_primary"],
        "radiated_ev_per_primary": photons["radiated_ev"] / n,
        "escaped_ev_per_primary": photons["escaped_ev"] / n,
        "escaped_energy_ev_in_window": energy_in_bin,
        "escapes_front": front.get("count", 0),
        "cutoff_ev": summary["input"]["electron"]["bremsstrahlung"]["cutoff_ev"],
        "brems_model": summary["physics"]["transport"]["bremsstrahlung"]["model"],
        "version": summary["software"]["git_describe"],
    }


def load_results() -> dict:
    return json.loads(RESULTS.read_text())


def check(datasets: list[dict]) -> int:
    if not RESULTS.exists():
        print(f"error: {RESULTS.relative_to(REPO)} is missing; run with --run", file=sys.stderr)
        return 1
    results = load_results()
    have = {(r["target"], r["energy_ev"]): r for r in results["runs"]}
    failed = False
    for p in runnable_points(datasets):
        r = have.get((p["target"], p["energy_ev"]))
        if r is None:
            print(f"error: no result for {p['target']} at {p['energy_ev']} eV", file=sys.stderr)
            failed = True
            continue
        if abs(r["measured_energy_kev_per_sr_electron"] - p["energy_kev_per_sr_electron"]) > 1e-12 * p["energy_kev_per_sr_electron"]:
            print(f"error: {r['id']}: the stored measured yield differs from the dataset", file=sys.stderr)
            failed = True
        if r["window_kev"] != p["window_kev"]:
            print(f"error: {r['id']}: the stored window differs from the dataset", file=sys.stderr)
            failed = True
        if (r.get("exclude_kev") or []) != (p.get("exclude_kev") or []):
            print(f"error: {r['id']}: the stored excluded intervals differ from the dataset", file=sys.stderr)
            failed = True
    if failed:
        print("error: bremsstrahlung results check failed", file=sys.stderr)
        return 1
    print(f"ok: {RESULTS.relative_to(REPO)} matches the dataset")
    return 0


def table(results: dict, datasets: list[dict]) -> str:
    lines = [
        "| Target | E₀ (keV) | Window (keV) | Measured (keV sr⁻¹ e⁻¹) | lindhard | Ratio | lindhard stat. |",
        "|---|---|---|---|---|---|---|",
    ]
    for r in results["runs"]:
        lines.append(
            f"| {r['target']} | {r['energy_ev'] / 1000.0:g} | {energy_window_text(r)} "
            f"| {r['measured_energy_kev_per_sr_electron']:.3g} ± {r['measured_unc_rel'] * 100:.0f}% "
            f"| {r['simulated_energy_kev_per_sr_electron']:.3g} "
            f"| {r['ratio']:.2f} | {r['stat_rel'] * 100:.0f}% |"
        )
    return "\n".join(lines)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datasets", action="store_true")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--markdown", action="store_true")
    ap.add_argument("--histories", type=int, default=DEFAULT_HISTORIES)
    ap.add_argument("--targets", nargs="*", default=None)
    ap.add_argument("--energies", nargs="*", type=float, default=None)
    a = ap.parse_args()
    if not (a.datasets or a.check or a.run or a.markdown):
        ap.print_help()
        return 2
    datasets = load_datasets()
    points = runnable_points(datasets)
    if a.datasets or a.check:
        for d in datasets:
            print(f"{d['id']}: {d['targets']}, {len(d['points'])} points "
                  f"({sum(1 for p in d['points'] if p['line_free'] and p.get('window_kev'))} line-free); "
                  f"{d['data_reference'].split(',')[0]}")
        for p in points:
            print(f"  runnable: {p['target']} {p['energy_ev']} eV, window {p['window_kev']} keV")
    if a.check:
        if check(datasets):
            return 1
    if a.run:
        binary = lindhard_cli.lindhard_binary()
        wanted = [
            p for p in points
            if (a.targets is None or p["target"] in a.targets)
            and (a.energies is None or p["energy_ev"] in a.energies)
        ]
        runs = []
        for p in wanted:
            print(f"running {p['target']} at {p['energy_ev']} eV ({a.histories} histories)...", flush=True)
            runs.append(simulate(binary, p, a.histories))
        RESULTS.write_text(json.dumps({
            "experiment": "thick-target bremsstrahlung yield at 90 degrees from a 45-degree electron beam (issue #566)",
            "observable": (
                "energy of bremsstrahlung photons leaving the front face per incident electron and "
                f"per steradian in the {POLAR_LO_DEG:g} to {POLAR_HI_DEG:g} degree bin from the surface "
                "normal (all azimuths, which the polar spectrum does not resolve; solid angle divided "
                "out), over the photon-energy window of the dataset less its excluded intervals; the "
                "generation cutoff is the window's lower edge"
            ),
            "physics": (
                "salvat-dhfs elastic, penn-single-pole inelastic from the Hagemann (1975) optical ELF, "
                "50 eV cutoff, transparent faces, no secondaries; kramers-born bremsstrahlung with the "
                "dipole emission pattern, photons followed with photon::PhotonTransport"
            ),
            "reproduction_tolerance": REPRODUCTION_TOLERANCE,
            "runs": runs,
        }, indent=1) + "\n")
        print(f"wrote {RESULTS.relative_to(REPO)}")
        print(table(load_results(), datasets))
    if a.markdown:
        print(table(load_results(), datasets))
    return 0


if __name__ == "__main__":
    sys.exit(main())
