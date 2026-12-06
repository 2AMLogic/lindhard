#!/usr/bin/env python3
"""Unit test of bench_electron.py that needs no simulation: the timings
bench_electron.py reads from Nebula's stderr (#177).

    python3 validation/oracles/test_bench_electron.py
"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import bench_electron  # noqa: E402

# The lines of the stderr of nebula_cpu_edep v1.0.2-1-ga50a8e8 (BSD-3-Clause,
# Tier A) that the parser meets, as printed on 2026-12-06 for e_1keV_si.
NEBULA_STDERR = """\
This is Nebula version 1.0.2

Loading materials...
  Material 0:
    Name: silicon
    cstool version: 1.0.7
Loading primary electrons...

Creating 16 CPU drivers
Progress 100.00%

Timing (seconds):
              Loading triangles: 0.000
Building acceleration structure: 0.000
              Loading materials: 0.240
      Loading primary electrons: 0.000
                     Simulation: 1.001
"""


class NebulaTimings(unittest.TestCase):
    def test_the_timing_block_is_read(self):
        timings = bench_electron.nebula_timings(NEBULA_STDERR)
        self.assertEqual(timings["Simulation"], 1.001)
        self.assertEqual(timings["Loading materials"], 0.24)
        self.assertEqual(len(timings), 5)

    def test_the_material_property_lines_are_not_timings(self):
        # The first real Nebula run of #177 crashed on the cstool version line.
        timings = bench_electron.nebula_timings(NEBULA_STDERR)
        self.assertNotIn("cstool version", timings)
        self.assertNotIn("Name", timings)

    def test_without_the_block_a_numbered_line_is_taken(self):
        self.assertEqual(bench_electron.nebula_timings("Simulation: 2.5\ncstool version: 1.0.7\n"),
                         {"Simulation": 2.5})

    def test_no_timing_line_gives_no_simulation_time(self):
        self.assertEqual(bench_electron.nebula_timings("This is Nebula version 1.0.2\n"), {})


if __name__ == "__main__":
    unittest.main()
