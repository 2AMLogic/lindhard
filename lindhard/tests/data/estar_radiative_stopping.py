#!/usr/bin/env python3
"""Write `estar_radiative_stopping.toml` (next to this script) from saved NIST
ESTAR result pages.

    python3 estar_radiative_stopping.py PAGES_DIR OUTPUT.toml

`PAGES_DIR` holds, for each of C, Al, Ti, Cu, Zr, Mo, Ag, W, Au and Pb, the
text that ESTAR's table form returns for the element (the "Space" delimiter of
https://physics.nist.gov/cgi-bin/Star/e_table.pl, posted `matno` = the element
number, retrieved 2026-12-06) as `<symbol>.txt`. Per element the six rows
nearest 10, 20, 25, 30, 40 and 50 keV are copied: radiative stopping power
(MeV cm^2/g) and radiation yield. No value is typed or converted. The fixture
is code output admitted as data; its row is in docs/data-provenance.md.

Standard library only.
"""

from __future__ import annotations

import sys
from pathlib import Path

ELEMENTS = [
    ("C", 6),
    ("Al", 13),
    ("Ti", 22),
    ("Cu", 29),
    ("Zr", 40),
    ("Mo", 42),
    ("Ag", 47),
    ("W", 74),
    ("Au", 79),
    ("Pb", 82),
]
ENERGIES_EV = [10_000, 20_000, 25_000, 30_000, 40_000, 50_000]

PROVENANCE = (
    "NIST ESTAR (M. J. Berger, J. S. Coursey, M. A. Zucker, J. Chang, ESTAR, PSTAR and "
    "ASTAR: Computer Programs for Calculating Stopping-Power and Range Tables for Electrons, "
    "Protons and Helium Ions, NISTIR 4999, 2005; "
    "https://physics.nist.gov/PhysRefData/Star/Text/ESTAR.html), radiative stopping power in "
    "MeV cm^2/g and CSDA radiation yield of the element, retrieved 2026-12-06 from the table "
    "form of each element (POST matno to https://physics.nist.gov/cgi-bin/Star/e_table.pl, data "
    "from edata.pl), extracted by estar_radiative_stopping.py. ESTAR's radiative stopping power "
    "is the Seltzer-Berger bremsstrahlung spectrum (electron-nucleus from partial waves, "
    "electron-electron from Haug's formula) integrated over photon energy: code output, admitted "
    "as data (CONTRIBUTING.md, Data). Summary values only; the full tables were not committed. "
    "A consistency check of the Kramers spectrum in lindhard/tests/electron_bremsstrahlung.rs, "
    "not an independent validation. Issue #566."
)


def rows_of(text: str) -> dict[int, tuple[float, float]]:
    """`energy (eV) -> (radiative stopping power, radiation yield)`."""
    out = {}
    for line in text.splitlines():
        p = line.split()
        if len(p) == 7 and "E" in p[0] and "E" in p[2]:
            out[round(float(p[0]) * 1.0e6)] = (float(p[2]), float(p[5]))
    return out


def main(argv: list[str]) -> int:
    if len(argv) != 3:
        print(__doc__)
        return 2
    pages, out = Path(argv[1]), Path(argv[2])
    lines = [
        f'provenance = "{PROVENANCE}"',
        "",
        "# One table per element: `energy_ev`, `radiative_stopping_mev_cm2_g`, `radiation_yield`.",
    ]
    for symbol, z in ELEMENTS:
        rows = rows_of((pages / f"{symbol}.txt").read_text())
        lines += ["", "[[element]]", f'symbol = "{symbol}"', f"z = {z}", "rows = ["]
        for e in ENERGIES_EV:
            stopping, yield_ = rows[e]
            lines.append(
                f"    {{ energy_ev = {e}.0, radiative_stopping_mev_cm2_g = {stopping:.4e}, "
                f"radiation_yield = {yield_:.4e} }},"
            )
        lines.append("]")
    out.write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
