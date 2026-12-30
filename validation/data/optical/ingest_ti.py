#!/usr/bin/env python3
"""Generate the Ti ELF and verify both parts against separate transcriptions.

Inputs, in order (versions and URLs in docs/data-provenance.md):
  1. Layout-preserving text of Werner et al. Table 11, pp. 1044–46
     (PDF SHA-256 c465cb715b23c22f2d69f0c51f113891b97fc75fdca7bcc358fd72952b127b31)
     (pdftotext -layout -f 33 -l 35 of the NIST PDF, or PyMuPDF sorted text).
  2. Ti/nk/Werner.yml from refractiveindex.info (REELS, not DFT).
  3. cctbx/reference/henke/tables/ti.nff.
  4. DABAX f1f2_Henke.dat, which independently distributes the CXRO tables.
  5. Destination TOML.

Take the printed REELS ELF through its last row. Above it use the CXRO
scattering factors at their own energies, including both sides of each edge.
"""

import hashlib
import math
from pathlib import Path
import sys

from ingest_hagemann import HC_EV_UM, read_elf, write

PROVENANCE = (
    "Ti optical energy-loss function. Through 70.5 eV: W. S. M. Werner, K. Glantschnig "
    "and C. Ambrosch-Draxl, J. Phys. Chem. Ref. Data 38 (2009), Table 11, pp. 1044-1046, "
    "doi:10.1063/1.3243762, printed REELS ELF column (inversion of reflection spectra). "
    "Above 70.5 eV through 30 keV: B. L. Henke, E. M. Gullikson and J. C. Davis, "
    "At. Data Nucl. Data Tables 54 (1993) 181-342, doi:10.1006/adnd.1993.1013, "
    "CXRO Ti atomic scattering factors as distributed in cctbx ti.nff. Converted from "
    "f1,f2 at 4.54 g/cm3 (NIST STAR Ti), 47.867 g/mol. Linear interpolation across the "
    "join, no rescaling or extrapolation. Every REELS row checked against the "
    "refractiveindex.info n,k transcription, every retained CXRO row against DABAX. "
    "See docs/data-provenance.md and validation/data/optical/ingest_ti.py. Issue #566."
)


def werner(text, nk):
    points = {}
    for line in text.splitlines():
        cols = line.replace("−", "-").split()
        if len(cols) == 10 and cols[0] == cols[4] and cols[0][0].isdigit():
            energy, loss = float(cols[4]), float(cols[7])
            if energy in points:
                raise ValueError(f"duplicate REELS row at {energy} eV")
            points[energy] = loss
    second = read_elf(nk)
    # Wavelengths in the transcription are rounded; all printed energies
    # are on a 0.25 eV grid. Require a one-to-one match, including the tails.
    if len(points) != 150 or len(second) != len(points) or min(points) != 0.5 or max(points) != 70.5:
        raise ValueError("incomplete Ti REELS table")
    checked = set()
    for e, loss in second.items():
        energy = round(e * 4) / 4
        if abs(e - energy) > 0.002 or abs(points[energy] - loss) > 0.002:
            raise ValueError(f"independent n,k conversion disagrees at {e} eV")
        checked.add(energy)
    if checked != points.keys():
        raise ValueError("REELS second read missed a row")
    return points


def henke(nff, dabax, above):
    def rows(lines):
        triples = (tuple(map(float, line.split())) for line in lines if line.strip())
        return [row for row in triples if row[0] > above]

    first = rows(nff.splitlines()[1:])
    block = dabax.split("#S  22  Ti\n")[1].split("#S", 1)[0]
    second = rows(line for line in block.splitlines() if not line.startswith("#"))
    if first != second or not first or first[-1][0] != 30_000:
        raise ValueError("CXRO and DABAX Ti factors disagree or are incomplete")
    points = {}
    # Complex refractive index from Henke's read.me, positive k convention:
    # n = 1 - scale*f1, k = scale*f2. CODATA 2022 r_e, exact SI N_A, hc.
    atoms_per_m3 = 4.54 / 47.867 * 6.02214076e23 * 1e6
    for e, f1, f2 in first:
        scale = atoms_per_m3 * 2.8179403205e-15 * (HC_EV_UM * 1e-6 / e) ** 2 / math.tau
        n, k = 1 - scale * f1, scale * f2
        points[e] = 2 * n * k / (n*n + k*k)**2
    if len(points) != len(first):
        raise ValueError("duplicate photon energy in CXRO Ti")
    return points


if __name__ == "__main__":
    if len(sys.argv) != 6:
        sys.exit("usage: ingest_ti.py TABLE11.txt Werner.yml ti.nff f1f2_Henke.dat OUTPUT.toml")
    table, nk, nff, dabax, out = map(Path, sys.argv[1:])
    for path, digest in [
        (nk, "72344399b51f8f5425780e880154f13554044339571ea01bf0c085175bd8fba4"),
        (nff, "f0b207a8f021191d2ee76c574ef960b32895ae2fe8c6c9becc2b4f0b1e589804"),
        (dabax, "fa76dce2adcdad7265e5c9dfbab2db9b3cf88703d6adfaff23d339bd0cbf4e91"),
    ]:
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            sys.exit(f"{path}: expected the cited edition with SHA-256 {digest}")
    points = werner(table.read_text(), nk)
    points.update(henke(nff.read_text(), dabax.read_text(), max(points)))
    write(out, "Ti", PROVENANCE, points)
    print(f"wrote {len(points)} second-read Ti ELF rows to {out}")
