#!/usr/bin/env python3
"""Tests of the thick-target bremsstrahlung comparison in bremsstrahlung.py
(issue #566): the dataset checks, the committed dataset, the excluded
intervals of the ingest script, the detector window, the generated input and
the committed results. Standard library only; run by validation/run.sh, or
directly:

    python3 validation/experiments/test_bremsstrahlung.py
"""

from __future__ import annotations

import json
import math
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bremsstrahlung as bs  # noqa: E402

sys.path.insert(0, str(bs.DATA))
import ingest_an2018 as ingest  # noqa: E402

FILE = bs.DATA / "ttb_yield_an2018.json"


def base() -> dict:
    return json.loads(FILE.read_text())


class DatasetChecks(unittest.TestCase):
    def setUp(self):
        self.provenance = bs.PROVENANCE.read_text()

    def errors(self, d: dict) -> list[str]:
        return bs.check_dataset(FILE, d, self.provenance)

    def test_committed_file_passes(self):
        self.assertEqual(self.errors(base()), [])

    def test_missing_required_text(self):
        d = base()
        d["observable"] = " "
        self.assertIn("`observable` missing or empty", self.errors(d))

    def test_id_must_be_the_file_name_and_have_a_row(self):
        d = base()
        d["id"] = "something_else"
        self.assertTrue(any("differs from the file name" in e for e in self.errors(d)))
        self.assertTrue(any("no row in docs/data-provenance.md" in e for e in bs.check_dataset(FILE, base(), "no rows here")))

    def test_wrong_kind(self):
        d = base()
        d["kind"] = "sputter_yield"
        self.assertTrue(any("`kind`" in e for e in self.errors(d)))

    def test_no_points(self):
        d = base()
        d["points"] = []
        self.assertIn("`points` missing or empty", self.errors(d))

    def test_window_must_end_at_the_electron_energy(self):
        d = base()
        d["points"][0]["window_kev"] = [2.0, 4.5]
        self.assertTrue(any("upper edge must be the electron energy" in e for e in self.errors(d)))

    def test_bad_window_and_yield(self):
        for lo, hi in [(5.0, 2.0), (0.0, 5.0), (-1.0, 5.0)]:
            d = base()
            d["points"][0]["window_kev"] = [lo, hi]
            self.assertTrue(any("`window_kev` must be" in e for e in self.errors(d)), (lo, hi))
        d = base()
        d["points"][0]["energy_kev_per_sr_electron"] = 0.0
        self.assertTrue(any("`energy_kev_per_sr_electron` must be positive" in e for e in self.errors(d)))
        d = base()
        d["points"][0]["unc_rel"] = 1.5
        self.assertTrue(any("`unc_rel` must be in (0, 1)" in e for e in self.errors(d)))

    def test_line_free_flag_is_required(self):
        d = base()
        del d["points"][0]["line_free"]
        self.assertTrue(any("`line_free` must be true or false" in e for e in self.errors(d)))

    def test_exclude_must_be_inside_the_window_and_on_bin_edges(self):
        d = base()
        d["points"][2]["exclude_kev"] = [[6.0, 16.0]]
        d["points"][2]["excluded_note"] = "x"
        self.assertTrue(any("`exclude_kev[0]` must lie inside the window" in e for e in self.errors(d)))
        d["points"][2]["exclude_kev"] = [[6.9, 9.0]]
        self.assertTrue(any("must be on multiples of 500 eV" in e for e in self.errors(d)))
        d["points"][2]["exclude_kev"] = [[7.0, 9.0]]
        self.assertEqual(self.errors(d), [])
        d["points"][2]["excluded_note"] = " "
        self.assertTrue(any("`excluded_note` missing or empty" in e for e in self.errors(d)))
        d["points"][2]["excluded_note"] = "x"
        self.assertEqual(self.errors(d), [])


class CommittedDataset(unittest.TestCase):
    def test_shape(self):
        d = base()
        self.assertEqual(d["id"], "ttb_yield_an2018")
        self.assertEqual(d["targets"], ["Al", "Ti", "Zr", "Mo", "W"])
        self.assertEqual(len(d["points"]), 25)
        self.assertEqual(d["incidence_deg"], 45.0)
        free = [p for p in d["points"] if p["line_free"]]
        self.assertEqual(len(free), 19)
        with_window = [p for p in free if p.get("window_kev")]
        self.assertEqual(len(with_window), 18)
        for p in with_window:
            self.assertEqual(p["window_kev"][1] * 1000.0, p["energy_ev"])
        for p in d["points"]:
            if not p["line_free"]:
                self.assertIn("lines_inside", p)
        self.assertIsNone(next(p for p in d["points"] if p["target"] == "Ti" and p["energy_ev"] == 5000.0)["window"])

    def test_windows_sit_above_the_lowest_line_group(self):
        lowest = {"Al": 1.96, "Ti": 5.0, "Zr": 2.35, "Mo": 2.9, "W": 2.45}
        for p in base()["points"]:
            if p.get("window_kev"):
                self.assertGreater(p["window_kev"][0], lowest[p["target"]], p)

    def test_aluminium_windows_exclude_the_line_near_8_kev(self):
        excluded = {(p["target"], p["energy_ev"]): p["exclude_kev"] for p in base()["points"] if p.get("exclude_kev")}
        self.assertEqual(excluded, {("Al", 15000.0): [[7.0, 9.0]], ("Al", 20000.0): [[7.0, 9.0]], ("Al", 25000.0): [[7.0, 9.0]]})
        for p in base()["points"]:
            if p.get("exclude_kev"):
                self.assertIn("Cu K alpha", p["excluded_note"])
                (lo, hi), (a, b) = p["window_kev"], p["exclude_kev"][0]
                self.assertTrue(lo < a < b < hi, p)

    def test_second_read_agrees(self):
        for p in base()["points"]:
            for diff in p.get("second_read_rel_diff", []):
                self.assertLess(diff, 1.0e-3)

    def test_yields_grow_with_energy(self):
        d = base()
        for target in d["targets"]:
            free = sorted((p for p in d["points"] if p["target"] == target and p["line_free"] and p.get("window_kev")), key=lambda p: p["energy_ev"])
            energies = [p["energy_kev_per_sr_electron"] for p in free]
            self.assertEqual(energies, sorted(energies), target)


class ExcludedEnergy(unittest.TestCase):
    def test_the_cut_weights_counts_by_photon_energy(self):
        # One 2.25 keV and one 8.25 keV photon in 0.5 keV bins; the 7-9 keV
        # interval removes the 8.25 keV one, which carries 78 % of the energy.
        bins = [(2000.0, 2500.0, 1.0), (8000.0, 8500.0, 1.0)]
        f = bs.kept_energy_fraction(bins, [[7.0, 9.0]])
        self.assertAlmostEqual(f, 2250.0 / 10500.0, places=12)
        # The count fraction (1/2) would have kept 5250 eV of 10500.
        self.assertNotAlmostEqual(f, 0.5, places=3)
        self.assertEqual(bs.kept_energy_fraction(bins, []), 1.0)
        self.assertTrue(math.isnan(bs.kept_energy_fraction([], [[7.0, 9.0]])))


class IngestIntervals(unittest.TestCase):
    def test_an_excluded_interval_is_left_out_of_the_integral(self):
        rows = [(0.1 * i, 1.0 + 0.5 * 0.1 * i) for i in range(1, 300)]
        full = ingest.yields(rows, 2.0, 25.0)[0]
        kept = ingest.yields(rows, 2.0, 25.0, [[7.0, 9.0]])[0]
        parts = [ingest.yields(rows, 2.0, 7.0)[0], ingest.yields(rows, 9.0, 25.0)[0]]
        self.assertAlmostEqual(kept[0], parts[0][0] + parts[1][0], delta=1e-12 * kept[0])
        self.assertAlmostEqual(kept[1], parts[0][1] + parts[1][1], delta=1e-12 * kept[1])
        self.assertLess(kept[0], full[0])
        two = ingest.yields(rows, 2.0, 25.0, [[7.0, 9.0], [12.0, 13.0]])[0]
        middle = ingest.yields(rows, 9.0, 12.0)[0]
        self.assertAlmostEqual(two[0], kept[0] - ingest.yields(rows, 12.0, 13.0)[0][0], delta=1e-12 * two[0])
        self.assertGreater(two[0], middle[0])
        self.assertEqual(ingest.EXCLUDE_KEV, {("Al", 15): [7.0, 9.0], ("Al", 20): [7.0, 9.0], ("Al", 25): [7.0, 9.0]})

    def test_exclusion_constants_match_the_dataset(self):
        for p in base()["points"]:
            want = ingest.EXCLUDE_KEV.get((p["target"], int(p["energy_ev"] // 1000)))
            self.assertEqual((p.get("exclude_kev") or []), ([want] if want else []), p)


class DetectorWindow(unittest.TestCase):
    def test_solid_angle(self):
        self.assertAlmostEqual(bs.solid_angle_sr(0.0, 90.0), 2.0 * math.pi, places=12)
        self.assertAlmostEqual(bs.solid_angle_sr(40.0, 50.0), 0.77445, places=4)
        self.assertAlmostEqual(bs.solid_angle_sr(40.0, 45.0) + bs.solid_angle_sr(45.0, 50.0), bs.solid_angle_sr(40.0, 50.0), places=12)

    def test_window_is_the_detector_direction(self):
        # 90 degrees from a 45-degree incident beam, on the specular side.
        self.assertEqual((bs.POLAR_LO_DEG, bs.POLAR_HI_DEG), (40.0, 50.0))


class Inputs(unittest.TestCase):
    def test_only_line_free_points_of_targets_with_optical_data_run(self):
        points = bs.runnable_points(bs.load_datasets())
        self.assertEqual({p["target"] for p in points}, {"Al"})
        self.assertEqual(len(points), 5)
        self.assertTrue(all(p["line_free"] for p in points))

    def test_input_puts_the_cutoff_at_the_window_and_the_beam_at_45_degrees(self):
        point = next(p for p in bs.runnable_points(bs.load_datasets()) if p["energy_ev"] == 25000.0)
        text = bs.input_toml(point, 123)
        self.assertIn("energy_ev = 25000.0\n", text)
        self.assertIn("tilt_deg = 45.0", text)
        self.assertIn("[electron.bremsstrahlung]\ncutoff_ev = 2000.0", text)
        self.assertIn("potential = \"salvat-dhfs\"", text)
        self.assertIn("polar_bins = 18", text)
        self.assertIn("energy_bins = 50", text)
        self.assertIn("histories = 123", text)
        self.assertIn('substrate = "Al"', text)
        self.assertIn("al_elf_hagemann1975.toml", text)
        self.assertEqual(bs.run_id(point), "al_25kev")

    def test_energy_bins_align_with_the_excluded_intervals(self):
        for point in bs.runnable_points(bs.load_datasets()):
            bins = int(point["energy_ev"] // bs.ENERGY_BIN_EV)
            self.assertIn(f"energy_bins = {bins}\n", bs.input_toml(point, 1), point)
            for a, b in point.get("exclude_kev") or []:
                for edge in (a, b):
                    self.assertEqual(edge * 1000.0, bs.ENERGY_BIN_EV * round(edge * 1000.0 / bs.ENERGY_BIN_EV))

    def test_window_text_names_the_excluded_intervals(self):
        point = next(p for p in bs.runnable_points(bs.load_datasets()) if p["energy_ev"] == 15000.0)
        self.assertEqual(bs.energy_window_text(point), "2–15 minus 7–9")
        point = dict(point, exclude_kev=None)
        self.assertEqual(bs.energy_window_text(point), "2–15")


class Results(unittest.TestCase):
    def test_committed_results_match_the_dataset(self):
        if not bs.RESULTS.exists():
            self.skipTest("no committed results")
        datasets = bs.load_datasets()
        self.assertEqual(bs.check(datasets), 0)
        runs = bs.load_results()["runs"]
        self.assertEqual(len(runs), len(bs.runnable_points(datasets)))
        for r in runs:
            self.assertAlmostEqual(r["ratio"], r["simulated_energy_kev_per_sr_electron"] / r["measured_energy_kev_per_sr_electron"], places=12)
            self.assertEqual(r["cutoff_ev"], r["window_kev"][0] * 1000.0)
            self.assertEqual(r["brems_model"], "kramers-born")
            point = next(p for p in bs.runnable_points(datasets) if (p["target"], p["energy_ev"]) == (r["target"], r["energy_ev"]))
            self.assertEqual(r.get("exclude_kev") or [], point.get("exclude_kev") or [])
            # A yield in the window cannot exceed the energy radiated in all
            # directions, and what escapes cannot exceed what was radiated.
            self.assertLess(r["simulated_energy_kev_per_sr_electron"] * 1000.0 * 2.0 * math.pi, r["radiated_ev_per_primary"])
            self.assertLess(r["escaped_ev_per_primary"], r["radiated_ev_per_primary"])

    def test_inconsistent_results_fail_the_check(self):
        if not bs.RESULTS.exists():
            self.skipTest("no committed results")
        saved = bs.RESULTS.read_text()
        try:
            d = json.loads(saved)
            d["runs"][0]["measured_energy_kev_per_sr_electron"] *= 1.1
            bs.RESULTS.write_text(json.dumps(d))
            self.assertEqual(bs.check(bs.load_datasets()), 1)
            d = json.loads(saved)
            d["runs"][2]["exclude_kev"] = []
            bs.RESULTS.write_text(json.dumps(d))
            self.assertEqual(bs.check(bs.load_datasets()), 1)
        finally:
            bs.RESULTS.write_text(saved)


if __name__ == "__main__":
    unittest.main()
