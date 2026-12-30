#!/usr/bin/env python3
"""Absolute thick-target Al and Ti yields in the An et al. detector.

Build brems_point_detector in release mode, then run this file with --run.
The fixed sweep covers both spectra and all eligible beam energies. Each
case resumes through lindhard_cli's input/data/executable fingerprint.
bremsstrahlung.py --check also verifies the committed aperture comparison.
"""

import argparse
import json
import math
import sys

import bremsstrahlung as bs

cli = bs.lindhard_cli
RESULTS = bs.APERTURE_RESULTS
DATASET = "ttb_yield_an2018"
# Set before examining aperture yields. More primaries where photons above
# the window threshold are rarer. Both spectra get the same history budgets.
HISTORIES = {
    "Al": {5000: 5_000_000, 10000: 2_000_000, 15000: 1_000_000, 20000: 1_000_000, 25000: 1_000_000},
    "Ti": {10000: 2_000_000, 15000: 1_000_000, 20000: 1_000_000, 25000: 1_000_000},
}


def cases(datasets):
    sources = [d for d in datasets if d["id"] == DATASET]
    if len(sources) != 1:
        raise ValueError(f"expected one {DATASET} dataset")
    points = bs.runnable_points(sources, HISTORIES)
    keys = [(p["target"], p["energy_ev"]) for p in points]
    expected = {(t, e) for t, energies in HISTORIES.items() for e in energies}
    if len(keys) != len(expected) or set(keys) != expected:
        raise ValueError("incomplete, duplicate or unexpected eligible Al/Ti measurement")
    d = sources[0]["detector"]
    geometry = {"incidence_deg": sources[0]["incidence_deg"], "detector_polar_deg": d["polar_deg"],
                "detector_azimuth_deg": d["azimuth_deg"], "radius_m": 0.0005 * d["active_diameter_mm"],
                "solid_angle_sr": d["solid_angle_sr"]}
    return [(dict(p, geometry=geometry), model) for model in bs.MODELS for p in points]


def setup(p, model):
    return {
        "format": "lindhard-brems-aperture/1", "brems_model": model,
        "z": p["z"], "beam_energy_ev": p["energy_ev"], "seed": 1,
        "window_ev": [x * 1000 for x in p["window_kev"]],
        "exclude_ev": [[a * 1000, b * 1000] for a, b in p.get("exclude_kev", [])],
        "cutoff_ev": p["window_kev"][0] * 1000, "beam_azimuth_deg": 0.0,
        **p["geometry"],
    }


def derived(sums, p):
    """Recompute the mean, its standard error over primaries, and the comparison."""
    n = sums["histories"]
    if type(n) is not int or n != HISTORIES[p["target"]][p["energy_ev"]]:
        raise ValueError("unexpected history count")
    for key in ("emitted", "collisions"):
        if type(sums[key]) is not int or sums[key] < 0:
            raise ValueError(f"invalid {key} count")
    for key in ("direct_ev_per_sr", "scattered_ev_per_sr", "history_score_squared"):
        if not bs.dataset_checks.is_number(sums[key]) or sums[key] < 0:
            raise ValueError(f"invalid score {key}")
    direct, scattered = sums["direct_ev_per_sr"], sums["scattered_ev_per_sr"]
    if (sums["emitted"] == 0 and (direct or sums["collisions"])) or (scattered and not sums["collisions"]):
        raise ValueError("score without contributing events")
    total = direct + scattered
    squares = sums["history_score_squared"]
    # Nonnegative scores. Each contributing primary emitted at least one
    # photon, even when it contributes to the tally at a later collision.
    contributors = min(n, sums["emitted"])
    if squares > total**2 or total**2 > contributors * squares * (1.0 + 1e-12):
        raise ValueError("inconsistent second moment")
    mean = total / n / 1000
    se = math.sqrt(max(0.0, squares - total**2 / n) / ((n - 1) * n)) / 1000
    measured = p["energy_kev_per_sr_electron"]
    ratio = mean / measured
    # Independent measurement and Monte Carlo errors, propagated to first
    # order. The source quotes no uncertainty for the endpoint channels.
    error = math.hypot(se / measured, ratio * p["unc_rel"])
    return {
        "measured_kev_per_sr_electron": measured, "measured_unc_rel": p["unc_rel"],
        "simulated_kev_per_sr_electron": mean, "standard_error_kev_per_sr_electron": se,
        "ratio": ratio, "ratio_unc": error,
    }


def check_run(r, p, model):
    for key, expected in setup(p, model).items():
        if r[key] != expected:
            raise ValueError(f"{key} differs from the requested setup")
    if r["target"] != p["target"] or r["elf_sha256"] != cli.sha256_file(bs.optical_elf(p)):
        raise ValueError("target or optical input differs")
    for key, value in derived(r["sums"], p).items():
        if not bs.matches(r[key], value):
            raise ValueError(f"inconsistent {key}")


def verify(result, datasets):
    if result["dataset"] != DATASET:
        raise ValueError("unexpected measurement dataset")
    runs = result["runs"]
    pairs = cases(datasets)
    by_point = {(r["target"], r["beam_energy_ev"], r["brems_model"]): r for r in runs}
    if len(by_point) != len(runs) or len(runs) != len(pairs):
        raise ValueError("incomplete or duplicate aperture results")
    if error := bs.build_error(runs):
        raise ValueError(error)
    for p, model in pairs:
        key = p["target"], p["energy_ev"], model
        try:
            check_run(by_point[key], p, model)
        except (ValueError, KeyError, TypeError) as exc:
            raise ValueError(f"{key}: {exc}") from exc


def check(datasets):
    try:
        verify(json.loads(RESULTS.read_text()), datasets)
    except (ValueError, KeyError, TypeError, OSError) as exc:
        print(f"error: {RESULTS.name}: {exc}", file=sys.stderr)
        return 1
    print(f"ok: {RESULTS} matches the dataset")
    return 0


def simulate(binary, p, model):
    expected = setup(p, model)
    n = HISTORIES[p["target"]][p["energy_ev"]]
    label = bs.run_id(p, model) + "_aperture"
    name = "aperture.json"

    def launch(inp, out):
        args = [str(inp), "--aperture", "--window", *map(str, expected["window_ev"])]
        for interval in expected["exclude_ev"]:
            args.extend(["--exclude", *map(str, interval)])
        proc = cli.invoke(binary, args)
        if proc.returncode:
            cli.die(f"{label}: {proc.stderr}")
        (out / name).write_text(proc.stdout)

    def read(path):
        try:
            r = json.loads(path.read_text())
            if any(r[k] != v for k, v in expected.items()) or not r["version"]:
                return None
            derived(r["sums"], p)
            # run_dir's version field is informational; its actual build key is
            # the executable digest. The example has no embedded git description.
            r["software"] = {"git_describe": None}
            return r
        except (KeyError, TypeError, ValueError, OSError):
            return None

    raw, reused, fingerprints = cli.run_dir(
        bs.RUNS / label, bs.input_toml(p, n, model), launch, name, read, label,
        binary_id=binary.sha256, data_files=[bs.optical_elf(p)],
    )
    if reused:
        print(f"reused {label}", flush=True)
    raw.pop("software")
    return {**raw, "target": p["target"], "binary_sha256": fingerprints["binary_sha256"],
            "elf_sha256": fingerprints["data_files"][0]["sha256"], **derived(raw["sums"], p)}


def table(result):
    lines = [
        "| Target | Model | Beam (keV) | Window (keV) | Histories | Measured | Simulated ± MC SE | Ratio ± combined uncertainty | Point within 25% |",
        "|---|---|---:|---|---:|---:|---:|---:|---|",
    ]
    for r in result["runs"]:
        window = bs.energy_window_text({
            "window_kev": [v / 1000 for v in r["window_ev"]],
            "exclude_kev": [[v / 1000 for v in pair] for pair in r["exclude_ev"]],
        })
        lines.append(
            f"| {r['target']} | {r['brems_model']} | {r['beam_energy_ev'] / 1000:g} | {window} "
            f"| {r['sums']['histories']:,} | {r['measured_kev_per_sr_electron']:.3g} "
            f"| {r['simulated_kev_per_sr_electron']:.3g} ± {r['standard_error_kev_per_sr_electron']:.2g} "
            f"| {r['ratio']:.3f} ± {r['ratio_unc']:.3f} "
            f"| {'yes' if abs(r['ratio'] - 1) <= bs.REPRODUCTION_TOLERANCE else 'no'} |"
        )
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--run", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = ap.parse_args()
    datasets = bs.load_datasets()
    if args.check:
        return check(datasets)
    binary = cli.SweepBinary(bs.detector_binary())
    runs = []
    for p, model in cases(datasets):
        print(f"running {p['target']} at {p['energy_ev']:g} eV, {model}", flush=True)
        runs.append(simulate(binary, p, model))
    result = {"dataset": DATASET, "runs": runs}
    verify(result, datasets)
    bs.write_json_atomically(RESULTS, result)
    print(table(result))
    return 0


if __name__ == "__main__":
    sys.exit(main())
