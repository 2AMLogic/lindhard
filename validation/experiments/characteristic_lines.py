#!/usr/bin/env python3
"""Reproduce the predeclared absolute K-series comparison in characteristic_lines.md."""
import argparse
import hashlib
import json
import math
import statistics
import subprocess
import sys
import tomllib
import zipfile
from pathlib import Path

import bremsstrahlung as bs

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data" / "relaxation"
sys.path.insert(0, str(HERE.parent / "data" / "bremsstrahlung"))
import ingest_an2018 as an

# (outer left, start, end, outer right) in keV, and last optical knot before K.
CASES = {
    "Al": ((1.00, 1.18, 1.92, 2.10), 1549.996),
    "Ti": ((3.90, 4.15, 5.30, 5.55), 4966.3),
}
HISTORIES = 1_000_000
SOLID_ANGLE_SR = 0.00335
MEASURED = DATA / "an2018_k_series.json"
RESULTS = HERE / "characteristic_line_results.json"


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def measured(rows, edges):
    l, a, b, r = edges
    step = statistics.median(y[0] - x[0] for x, y in zip(rows, rows[1:]))

    def integral(lo, hi):
        return an.yields(rows, lo, hi)[0][0]

    def extracted(lo, hi, left_end, right_start):
        # Mean spectral density per keV in the sidebands, interpolated to
        # the centre of the line window (exact integral of a straight line).
        left = integral(l, left_end) / (left_end - l)
        right = integral(right_start, r) / (r - right_start)
        x, y = (l + left_end) / 2, (right_start + r) / 2
        background = left + (right - left) * ((lo + hi) / 2 - x) / (y - x)
        return integral(lo, hi) - (hi - lo) * background

    value = extracted(a, b, a, b)
    alternatives = [extracted(a, b, (l + a) / 2, (b + r) / 2),
                    extracted(a + step, b - step, a, b)]
    sensitivity = max(abs(v - value) for v in alternatives)
    return {"window_kev": [a, b], "sidebands_kev": [[l, a], [b, r]],
            "gross_per_sr": integral(a, b), "line_per_sr": value,
            "extraction_unc_per_sr": sensitivity,
            "unc_per_sr": math.hypot(0.09 * value, sensitivity)}


def extract(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != an.ZIP_SHA256:
        raise ValueError("expected the original Tian archive, see ingest_an2018.py")
    with zipfile.ZipFile(path) as archive:
        return {t: measured(an.read_spectrum(archive.read(f"{an.MEMBER}{t}15.TXT").decode(), 15), edges)
                for t, (edges, _) in CASES.items()}


def prepare(target):
    directory = HERE.parent / "oracle-runs" / "characteristic" / target
    directory.mkdir(parents=True, exist_ok=True)
    original = bs.optical_elf({"target": target})
    data = tomllib.loads(original.read_text())
    end = data["energy_ev"].index(CASES[target][1]) + 1
    elf = directory / "pre_edge.toml"
    source = f'{data["provenance"]} Pre-K-edge knots only, through {CASES[target][1]} eV for #567.'
    elf.write_text(f'material = "{target}"\nprovenance = {json.dumps(source, ensure_ascii=False)}\n'
                   f'energy_ev = {data["energy_ev"][:end]}\nelf = {data["elf"][:end]}\n')
    inp = directory / "input.toml"
    inp.write_text(f"""[electron]
vacancy_relaxation = true
[electron.beam]
energy_ev = 15000
tilt_deg = 45.0
[electron.transport]
cutoff_ev = 50
[electron.elastic]
model = "mott"
potential = "salvat-dhfs"
[electron.inelastic]
model = "penn-single-pole"
[electron.tables]
max_energy_ev = 25000
[electron.materials.{target}]
optical_elf = "pre_edge.toml"
[electron.materials.{target}.inner_shells]
subshells = ["K"]
[materials.{target}]
density_g_cm3 = {bs.DENSITY_G_CM3[target]}
elements = [{{ symbol = "{target}", atom_fraction = 1.0 }}]
[target]
substrate = "{target}"
[run]
histories = {HISTORIES}
seed = 1
""")
    return inp


def compare(scores, obs):
    n = scores["histories"]
    total = scores["direct_per_sr"] + scores["scattered_per_sr"]
    mean = total / n
    se = math.sqrt((scores["history_score_squared"] - total * mean) / (n * (n - 1)))
    ratio = mean / obs["line_per_sr"]
    error = math.hypot(se, ratio * obs["unc_per_sr"]) / obs["line_per_sr"]
    return {"measured_per_electron": obs["line_per_sr"] * SOLID_ANGLE_SR,
            "measurement_unc_per_electron": obs["unc_per_sr"] * SOLID_ANGLE_SR,
            "simulated_per_electron": mean * SOLID_ANGLE_SR, "mc_se_per_electron": se * SOLID_ANGLE_SR,
            "ratio": ratio, "ratio_unc": error, "point_in_band": 0.75 <= ratio <= 1.25,
            "interval_in_band": 0.75 <= ratio - error and ratio + error <= 1.25}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--ingest", type=Path, metavar="TIAN_ZIP")
    mode.add_argument("--run", type=Path, metavar="BREMS_POINT_DETECTOR")
    mode.add_argument("--check", action="store_true")
    args = ap.parse_args()
    if args.ingest:
        save(MEASURED, extract(args.ingest))
        return
    reference = json.loads(MEASURED.read_text())
    result = {} if args.run else json.loads(RESULTS.read_text())
    for target, ((_, a, b, _), _) in CASES.items():
        window_ev = [a * 1000, b * 1000]
        if args.run:
            inp = prepare(target)
            print(f"Running {target}", file=sys.stderr, flush=True)
            cmd = [args.run.resolve(), inp, "--lines", "--window", *map(str, window_ev)]
            scores = json.loads(subprocess.check_output(cmd))
            result[target] = {"scores": scores, **compare(scores, reference[target])}
        case = result[target]
        scores = case["scores"]
        if (scores["histories"], scores["seed"], scores["beam_energy_ev"], scores["z"],
            scores["window_ev"], scores["solid_angle_sr"]) != (
                HISTORIES, 1, 15000, an.Z[target], window_ev, SOLID_ANGLE_SR):
            raise ValueError(f"{target}: wrong simulation configuration")
        if case != {"scores": scores, **compare(scores, reference[target])}:
            raise ValueError(f"{target}: inconsistent derived results")
        print(target, case["ratio"], "+/-", case["ratio_unc"], flush=True)
    if args.run:
        save(RESULTS, result)
    outside = [target for target in CASES if not result[target]["point_in_band"]]
    if outside:
        raise SystemExit(f"absolute K-series yield outside [0.75, 1.25]: {', '.join(outside)}")


if __name__ == "__main__":
    main()
