#!/usr/bin/env python3
"""Derive the thick-target bremsstrahlung yields of `ttb_yield_an2018.json`
from the measured spectra of Z. An, L. Tian, J. Zhu and M. Liu, Data in Brief
17, 744-746 (2018), doi:10.1016/j.dib.2018.01.111.

Usage: ingest_an2018.py "Tian's bremsstrahlung data.zip" OUTPUT.json [--check OUTPUT.json]

The zip is the Mendeley Data dataset doi:10.17632/5zx3459bj3.1 (CC BY 4.0),
downloaded from https://data.mendeley.com/datasets/5zx3459bj3/1; a file of
another SHA-256 is refused, and the hash is recorded in the output as
`dataset_sha256`. It
holds 25 text files `<element><energy>.TXT`, two columns: photon energy in
keV and the measured bremsstrahlung intensity `dN/(dk dΩ)` in
1/(eV sr electron), multiplied by a factor (1, 3, 10, 30, 100 for 5, 10, 15,
20, 25 keV; the factor is in the file header). Nothing is smoothed or
refitted. Per point the photon yield and the energy yield are the integrals
of the spectrum and of `k` times the spectrum over a photon-energy window free
of characteristic lines (the target's own, and a line of the instrument that
the aluminium spectra carry near 8 keV: `exclude_kev`), computed twice
(trapezoid, and the midpoint rule on the same channels; the relative
difference is recorded).

The input is untrusted data: it is parsed as plain text, never executed.
Standard library only.
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
import zipfile
from pathlib import Path

ZIP_SHA256 = "17f2a9c6aab41da72c7fc0a580ffe63d6e5b304e2d06e8788e74ef0130cabbd3"
MEMBER = "Tian's bremsstrahlung data/"
FACTOR = {5: 1, 10: 3, 15: 10, 20: 30, 25: 100}
Z = {"Al": 13, "Ti": 22, "Zr": 40, "Mo": 42, "W": 74}
ENERGIES_KEV = [5, 10, 15, 20, 25]

# Photon-energy windows free of the target's characteristic lines, and the
# lines that keep a spectrum from having one. Line energies in keV.
LINES = {
    "Al": ["Al K alpha 1.487, K beta 1.557 (to about 1.95 keV with the detector resolution)"],
    "Ti": ["Ti K alpha 4.511, K beta 4.932"],
    "Zr": ["Zr L series 1.8 to 2.3", "Zr K alpha 15.7, K beta 17.7 (excited above the K edge, 18.0 keV)"],
    "Mo": ["Mo L series 2.3 to 2.8", "Mo K alpha 17.5, K beta 19.6 (excited above the K edge, 20.0 keV)"],
    "W": ["W M series 1.7 to 2.4", "W L series 8.4 to 11.3 (excited above the L edges, 10.2 to 12.1 keV)"],
}
WINDOW_LO_KEV = {"Al": 2.0, "Ti": 5.5, "Zr": 2.6, "Mo": 3.0, "W": 2.6}
# The (target, energy) pairs whose spectrum carries a line group inside the
# window: no bremsstrahlung-only yield can be read from them.
CONTAINS_LINES = {
    ("Zr", 20): "Zr K",
    ("Zr", 25): "Zr K",
    ("Mo", 25): "Mo K",
    ("W", 15): "W L",
    ("W", 20): "W L",
    ("W", 25): "W L",
}
# Photon-energy intervals left out of a window: a line that is not the
# target's. The aluminium spectra at 15, 20 and 25 keV carry a peak in the
# 7.5 to 8.5 keV channels, at the position of Cu K alpha (8.0 keV) and its
# beta line (8.9 keV); it is absent from the 10 and 5 keV spectra (only the
# 5 keV beam is below the Cu K edge, 9.0 keV) and from every other target. The data article does not
# say where it comes from. The whole 7 to 9 keV interval is left out.
EXCLUDE_KEV = {
    ("Al", 15): [7.0, 9.0],
    ("Al", 20): [7.0, 9.0],
    ("Al", 25): [7.0, 9.0],
}
EXCLUDED_NOTE = (
    "the spectrum carries a peak at the position of Cu K alpha (7.5 to 8.5 keV "
    "channels), which is not a line of the target; the interval is left out"
)


def read_spectrum(text: str, energy_kev: int) -> list[tuple[float, float]]:
    rows = []
    factor = FACTOR[energy_kev]
    for line in text.splitlines():
        parts = line.split()
        if len(parts) != 2:
            continue
        try:
            k, y = float(parts[0]), float(parts[1])
        except ValueError:
            continue
        if math.isfinite(k) and math.isfinite(y) and k > 0.0 and y >= 0.0:
            rows.append((k, y / factor))
    if len(rows) < 10:
        raise SystemExit(f"too few rows in a spectrum ({len(rows)})")
    return rows


def clip(rows, lo, hi):
    """The spectrum on `[lo, hi]`, with linear interpolation at the ends."""
    out = []
    for (k0, y0), (k1, y1) in zip(rows, rows[1:]):
        if k1 <= k0 or k1 < lo or k0 > hi:
            continue
        a, b = max(k0, lo), min(k1, hi)
        if a > b:
            continue
        ya = y0 + (y1 - y0) * (a - k0) / (k1 - k0)
        yb = y0 + (y1 - y0) * (b - k0) / (k1 - k0)
        out.append((a, ya, b, yb))
    return out


def yields(rows, lo, hi, exclude=()):
    """(photons, energy) yield per sr per electron over `[lo, hi]` keV minus
    the `exclude` intervals, by the trapezoid rule and by the midpoint rule;
    the intensity is per keV."""
    # The kept intervals: from the lower edge to the first excluded
    # interval, between consecutive excluded intervals, and from the last
    # one to the upper edge.
    edges = [lo] + [e for iv in sorted(exclude) for e in iv] + [hi]
    seg = []
    for a, b in zip(edges[::2], edges[1::2]):
        seg.extend(clip(rows, a, b))
    trap = [0.0, 0.0]
    mid = [0.0, 0.0]
    for a, ya, b, yb in seg:
        w = b - a
        trap[0] += 0.5 * (ya + yb) * w * 1000.0
        trap[1] += 0.5 * (ya * a + yb * b) * w * 1000.0
        m, ym = 0.5 * (a + b), 0.5 * (ya + yb)
        mid[0] += ym * w * 1000.0
        mid[1] += ym * m * w * 1000.0
    return trap, mid


def build(zip_path: Path) -> dict:
    points = []
    # The dataset is only the recorded one: a file with another content is
    # refused, so no number can enter that is not the published set.
    digest = hashlib.sha256(zip_path.read_bytes()).hexdigest()
    if digest != ZIP_SHA256:
        raise SystemExit(f"{zip_path}: SHA-256 {digest}, not the recorded dataset {ZIP_SHA256}")
    with zipfile.ZipFile(zip_path) as z:
        for target in ["Al", "Ti", "Zr", "Mo", "W"]:
            lo = WINDOW_LO_KEV[target]
            for e0 in ENERGIES_KEV:
                names = [f"{MEMBER}{target}{e0:02d}.TXT", f"{MEMBER}{target}{e0}.TXT"]
                name = next(n for n in names if n in z.namelist())
                rows = read_spectrum(z.read(name).decode("ascii"), e0)
                point = {
                    "target": target,
                    "z": Z[target],
                    "energy_ev": float(e0 * 1000),
                    "line_free": (target, e0) not in CONTAINS_LINES,
                }
                if (target, e0) in CONTAINS_LINES:
                    point["lines_inside"] = CONTAINS_LINES[(target, e0)]
                if lo >= e0:
                    point["window"] = None
                    point["note"] = (
                        "no line-free window: the K lines of the target lie at the "
                        "bremsstrahlung end point"
                    )
                else:
                    exclude = EXCLUDE_KEV.get((target, e0))
                    trap, mid = yields(rows, lo, float(e0), [exclude] if exclude else [])
                    point["window_kev"] = [lo, float(e0)]
                    if exclude:
                        point["exclude_kev"] = [list(exclude)]
                        point["excluded_note"] = EXCLUDED_NOTE
                    point["photons_per_sr_electron"] = trap[0]
                    point["energy_kev_per_sr_electron"] = trap[1]
                    point["unc_rel"] = 0.09
                    point["second_read_rel_diff"] = [
                        abs(mid[i] - trap[i]) / trap[i] if trap[i] else 0.0 for i in (0, 1)
                    ]
                points.append(point)
    return {
        "kind": "thick_target_bremsstrahlung_yield",
        "id": "ttb_yield_an2018",
        "targets": ["Al", "Ti", "Zr", "Mo", "W"],
        "target_state": "polished thick metallic targets (thick for the electrons), mounted in a Faraday cup in vacuum",
        "incidence_deg": 45.0,
        "detector": {
            "polar_deg": 45.0,
            "azimuth_deg": 0.0,
            "active_diameter_mm": 4.0,
            "solid_angle_sr": 0.00335,
            "solid_angle_unc_sr": 0.00017,
        },
        "incidence_note": (
            "The electron beam entered vertically through the top hole of the Faraday cup and "
            "the targets were tilted by 45 degrees, so the beam met the surface at 45 degrees "
            "from its normal. Photons were counted at 90 degrees from the incident beam "
            "direction, that is at 45 degrees from the surface normal on the specular side, by "
            "an ORTEC Si(Li) detector (SLP-04160; 4 mm active diameter, 12.7 um Be window, "
            "160 eV FWHM at 5.9 keV, 31.01 eV per channel) about 6.12 cm from the target "
            "(solid angle 0.00335 sr)."
        ),
        "observable": (
            "Absolute double-differential yield d^2N/(dk dOmega) of photons leaving the front "
            "face, per incident electron, in the detector direction: what escapes the target "
            "(not what is generated in it), target self-absorption included, charge collected "
            "on the Faraday cup and corrected for electrons escaping its apertures. Per point "
            "the photon yield and the energy yield are its integrals over the stated "
            "photon-energy window, less any `exclude_kev` interval."
        ),
        "uncertainty_note": (
            "The data article states a total uncertainty of 5 to 9 % at every energy except "
            "around the bremsstrahlung end points (statistics 2 to 8 %, efficiency "
            "calibration 5 %); 9 % is stored. No uncertainty is stated for the end-point "
            "region itself."
        ),
        "points": points,
        "original_reference": (
            "L. Tian, J. Zhu, M. Liu, Z. An, Bremsstrahlung spectra produced by kilovolt "
            "electron impact on thick targets, Nucl. Instrum. Methods Phys. Res. B 267, "
            "3495-3499 (2009), doi:10.1016/j.nimb.2009.08.009 (not read; the numbers come "
            "from the data article below)"
        ),
        "original_doi": "10.1016/j.nimb.2009.08.009",
        "data_reference": (
            "Z. An, L. Tian, J. Zhu, M. Liu, Bremsstrahlung spectrum data for thick Al, Ti, "
            "Zr, Mo, and W targets by keV electron impact, Data in Brief 17, 744-746 (2018), "
            "doi:10.1016/j.dib.2018.01.111 (read in its PMC copy, PMC5988503)"
        ),
        "data_doi": "10.1016/j.dib.2018.01.111",
        "dataset_doi": "10.17632/5zx3459bj3.1",
        "url": "https://data.mendeley.com/datasets/5zx3459bj3/1",
        "dataset_file": "Tian's bremsstrahlung data.zip",
        "dataset_sha256": ZIP_SHA256,
        "extraction": (
            "Mechanical: the 25 spectra of the dataset (25 text files of two columns, photon "
            "energy in keV and intensity in 1/(eV sr electron) times the factor in each file "
            "header) were read by ingest_an2018.py; per point the photon and energy "
            "yields over the line-free window (minus any excluded interval) are "
            "trapezoid integrals of the stored channels, compared with the midpoint "
            "rule on the same channels (second_read_rel_diff). No figure was "
            "digitized and no value was typed."
        ),
        "terms": (
            "CC BY 4.0 (the dataset's licence as recorded by Mendeley Data); facts, cited, "
            "credit to the authors"
        ),
        "added": "2026-12-06",
    }


def main(argv: list[str]) -> int:
    if not (len(argv) == 3 or (len(argv) == 5 and argv[3] == "--check")):
        print(__doc__)
        return 2
    out = build(Path(argv[1]))
    text = json.dumps(out, indent=1) + "\n"
    if len(argv) == 5:
        have = Path(argv[4]).read_text()
        if have != text:
            print("error: the committed dataset differs from what the zip gives", file=sys.stderr)
            return 1
        print(f"ok: {argv[4]} is what {argv[1]} gives")
        return 0
    Path(argv[2]).write_text(text)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
