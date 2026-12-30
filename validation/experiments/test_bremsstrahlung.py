#!/usr/bin/env python3
"""Tests of the thick-target bremsstrahlung comparison in bremsstrahlung.py
(issue #566): the dataset checks, the committed dataset, the excluded
intervals of the ingest script, the detector window, the generated input and
the committed results. Standard library only; run by validation/run.sh, or
directly:

    python3 validation/experiments/test_bremsstrahlung.py
"""

from __future__ import annotations

import io
import json
import math
import subprocess
import sys
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bremsstrahlung as bs  # noqa: E402
import bremsstrahlung_aperture as aperture  # noqa: E402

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
        self.assertEqual(d["detector"], {
            "polar_deg": 45.0, "azimuth_deg": 0.0, "active_diameter_mm": 4.0,
            "solid_angle_sr": 0.00335, "solid_angle_unc_sr": 0.00017,
        })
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


class DetectorEnergy(unittest.TestCase):
    @staticmethod
    def cell(energy, angle=40):
        low = math.floor(energy / bs.ENERGY_BIN_EV) * bs.ENERGY_BIN_EV
        return {"energy_ev": [low, low + bs.ENERGY_BIN_EV],
                "polar_deg": [angle, angle + 5], "count": 1, "sum_ev": energy}

    def test_empty_detector_cone_has_zero_yield(self):
        front = {"joint_spectrum": [self.cell(2500, 50)]}
        self.assertEqual(bs.detector_yield(front, {"window_kev": [2, 5]}), (0, 0))

    def test_only_accepted_exit_energies_in_the_cone_contribute(self):
        cells = [self.cell(2123), self.cell(8250), self.cell(9999, 45),
                 self.cell(5250, 50), self.cell(10500)]
        point = {"window_kev": [2, 10], "exclude_kev": [[7, 9]]}
        self.assertEqual(bs.detector_yield({"joint_spectrum": cells}, point), (12122, 2))

    @staticmethod
    def summary(histories: int, model: str = "kramers-born") -> dict:
        return {
            "results": {"histories": histories},
            "run": {"threads": 1},
            "input": {"electron": {"bremsstrahlung": {"cutoff_ev": 2000}}},
            "physics": {"transport": {"bremsstrahlung": {"model": model}}},
            "software": {"git_describe": "fixture"},
        }

    def test_simulate_uses_joint_exit_energy_after_scattering(self):
        point = bs.runnable_points(bs.load_datasets())[0]
        summary = self.summary(100)
        front = {"count": 2, "joint_spectrum": [self.cell(1990), self.cell(2250)]}
        summary["results"]["photons"] = {
            "front": front, "generated_per_primary": 0.02, "radiated_ev": 4250,
            "escaped_ev": 4240,
        }

        def invoke(_, args):
            out = Path(args[3])
            (out / bs.SUMMARY).write_text(json.dumps(summary))
            return subprocess.CompletedProcess(args, 0)

        binary = bs.lindhard_cli.SweepBinary(Path(sys.executable))
        with tempfile.TemporaryDirectory() as tmp, patch.object(bs, "RUNS", Path(tmp)):
            with patch.object(bs.lindhard_cli, "invoke", side_effect=invoke):
                run = bs.simulate(binary, point, 100)
        self.assertEqual(run["escaped_energy_ev_in_window"], 2250)
        self.assertEqual(run["accepted_photons"], 1)
        self.assertEqual(run["counting_unc_rel"], 1.0)
        self.assertEqual(run["binary_sha256"], binary.sha256)

    def test_concurrent_runs_use_private_inputs_and_their_own_summaries(self):
        point = bs.runnable_points(bs.load_datasets())[0]
        binary = bs.lindhard_cli.SweepBinary(Path(sys.executable))
        paths = []

        def invoke(_, args):
            inp, out = Path(args[1]), Path(args[3])
            paths.append((inp, out))
            histories = int(next(line.split("=")[1] for line in inp.read_text().splitlines()
                                 if line.startswith("histories =")))
            (out / bs.SUMMARY).write_text(json.dumps(self.summary(histories)))
            return subprocess.CompletedProcess(args, 0)

        with tempfile.TemporaryDirectory() as tmp, patch.object(bs, "RUNS", Path(tmp)):
            with patch.object(bs.lindhard_cli, "invoke", side_effect=invoke):
                with ThreadPoolExecutor(max_workers=2) as pool:
                    runs = list(pool.map(lambda n: bs.simulate(binary, point, n), [100, 200]))
        self.assertEqual([r["histories"] for r in runs], [100, 200])
        self.assertEqual([r["simulated_energy_kev_per_sr_electron"] for r in runs], [0.0, 0.0])
        self.assertEqual(len({inp for inp, _ in paths}), 2)
        self.assertEqual(len({out for _, out in paths}), 2)

    def test_unexpected_history_count_is_rejected_before_publication(self):
        point = bs.runnable_points(bs.load_datasets())[0]
        binary = bs.lindhard_cli.SweepBinary(Path(sys.executable))

        def invoke(_, args):
            (Path(args[3]) / bs.SUMMARY).write_text(json.dumps(self.summary(200)))
            return subprocess.CompletedProcess(args, 0)

        with tempfile.TemporaryDirectory() as tmp, patch.object(bs, "RUNS", Path(tmp)):
            with (patch.object(bs.lindhard_cli, "invoke", side_effect=invoke),
                  redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit) as exit):
                bs.simulate(binary, point, 100)
            self.assertEqual(exit.exception.code, 2)
            self.assertIn("100 histories", err.getvalue())
            self.assertFalse((bs.RUNS / bs.run_id(point) / "out" / bs.SUMMARY).exists())

    def test_unexpected_model_is_rejected_before_publication(self):
        point = bs.runnable_points(bs.load_datasets())[0]
        binary = bs.lindhard_cli.SweepBinary(Path(sys.executable))
        for model, wrong_model in [("kramers-born", "elwert-born"), ("elwert-born", "kramers-born")]:
            with self.subTest(model=model):
                def invoke(_, args):
                    (Path(args[3]) / bs.SUMMARY).write_text(json.dumps(self.summary(100, wrong_model)))
                    return subprocess.CompletedProcess(args, 0)

                with tempfile.TemporaryDirectory() as tmp, patch.object(bs, "RUNS", Path(tmp)):
                    with (patch.object(bs.lindhard_cli, "invoke", side_effect=invoke),
                          redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit) as exit):
                        bs.simulate(binary, point, 100, model)
                    self.assertEqual(exit.exception.code, 2)
                    self.assertIn(model, err.getvalue())
                    self.assertIn(wrong_model, err.getvalue())
                    workdir = bs.RUNS / bs.run_id(point, model)
                    self.assertFalse((workdir / "out" / bs.SUMMARY).exists())
                    self.assertFalse((workdir / bs.lindhard_cli.MANIFEST_NAME).exists())

    def test_cached_summary_with_wrong_model_is_rerun(self):
        point = bs.runnable_points(bs.load_datasets())[0]
        binary = bs.lindhard_cli.SweepBinary(Path(sys.executable))
        model = "elwert-born"
        with tempfile.TemporaryDirectory() as tmp, patch.object(bs, "RUNS", Path(tmp)):
            workdir = bs.RUNS / bs.run_id(point, model)

            # Simulate a completed cache written before model validation existed.
            def launch(inp, out):
                (out / bs.SUMMARY).write_text(json.dumps(self.summary(100)))

            bs.lindhard_cli.run_dir(
                workdir, bs.input_toml(point, 100, model), launch, bs.SUMMARY,
                lambda path: json.loads(path.read_text()), workdir.name,
                binary_id=binary.sha256, data_files=[bs.optical_elf(point)],
            )

            def invoke(_, args):
                (Path(args[3]) / bs.SUMMARY).write_text(json.dumps(self.summary(100, model)))
                return subprocess.CompletedProcess(args, 0)

            with patch.object(bs.lindhard_cli, "invoke", side_effect=invoke) as run:
                self.assertEqual(bs.simulate(binary, point, 100, model)["brems_model"], model)
                run.assert_called_once()
                # A valid replacement is reusable under the same request.
                self.assertEqual(bs.simulate(binary, point, 100, model)["brems_model"], model)
                run.assert_called_once()

    def test_fresh_summary_removes_a_stale_photon_csv(self):
        point = bs.runnable_points(bs.load_datasets())[0]
        binary = bs.lindhard_cli.SweepBinary(Path(sys.executable))
        spectra = "electron_photon_spectra.csv"

        def invoke(_, args):
            out = Path(args[3])
            (out / bs.SUMMARY).write_text(json.dumps(self.summary(100)))
            return subprocess.CompletedProcess(args, 0)

        with tempfile.TemporaryDirectory() as tmp, patch.object(bs, "RUNS", Path(tmp)):
            out = bs.RUNS / bs.run_id(point) / "out"
            out.mkdir(parents=True)
            (out / spectra).write_text("stale photon spectra")
            (out / "notes.txt").write_text("user notes")
            with patch.object(bs.lindhard_cli, "invoke", side_effect=invoke):
                bs.simulate(binary, point, 100)
            self.assertFalse((out / spectra).exists())
            self.assertTrue((out / "notes.txt").exists())

    def test_old_marginal_histograms_cannot_supply_the_joint_yield(self):
        with self.assertRaisesRegex(ValueError, "joint"):
            bs.detector_yield({"count": 2}, {"window_kev": [2, 5]})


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
        self.assertNotIn("coulomb_correction", text)
        elwert = bs.input_toml(point, 123, "elwert-born")
        self.assertIn('cutoff_ev = 2000.0\ncoulomb_correction = "elwert"\n', elwert)
        self.assertEqual(bs.run_id(point, "elwert-born"), "al_25kev_elwert")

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


class Sector(unittest.TestCase):
    @staticmethod
    def cell(azimuth, energy):
        return {**DetectorEnergy.cell(energy), "azimuth_deg": [azimuth, azimuth + 45]}

    def test_only_the_azimuths_about_the_detector_are_kept(self):
        cells = [self.cell(a, 2250) for a in range(-180, 180, 45)]
        point = {"window_kev": [2, 5]}
        front = {"joint_spectrum": cells}
        self.assertEqual(bs.detector_yield(front, point), (8 * 2250, 8))
        self.assertEqual(bs.detector_yield(front, point, 45.0), (2 * 2250, 2))

    def test_a_spectrum_without_azimuth_bins_is_refused(self):
        front = {"joint_spectrum": [DetectorEnergy.cell(2250)]}
        with self.assertRaisesRegex(ValueError, "no azimuth bins"):
            bs.detector_yield(front, {"window_kev": [2, 5]}, 45.0)

    def test_only_sector_runs_bin_the_azimuth(self):
        point = bs.runnable_points(bs.load_datasets())[0]
        self.assertNotIn("azimuth_bins", bs.input_toml(point, 100))
        self.assertIn("azimuth_bins = 8\n", bs.input_toml(point, 100, sector=True))

    def check_edited(self, edit) -> str:
        data = json.loads(bs.SECTOR_RESULTS.read_text())
        edit(data["runs"])
        with tempfile.TemporaryDirectory() as tmp, patch.object(bs, "SECTOR_RESULTS", Path(tmp) / "s.json"):
            bs.SECTOR_RESULTS.write_text(json.dumps(data))
            with redirect_stderr(io.StringIO()) as err:
                self.assertEqual(bs.check(bs.load_datasets(), sector=True), 1)
        return err.getvalue()

    def test_committed_sector_results_match_the_dataset(self):
        with redirect_stdout(io.StringIO()):
            self.assertEqual(bs.check(bs.load_datasets(), sector=True), 0)

    def test_a_missing_sector_point_fails(self):
        self.assertIn("no result for Al", self.check_edited(lambda runs: runs.pop()))

    def test_an_inconsistent_sector_ratio_fails(self):
        def edit(runs):
            runs[0]["sector_ratio"] = 1.0
        self.assertIn("inconsistent azimuth-sector", self.check_edited(edit))

    def test_photons_outside_the_sector_must_fit_the_energy_window(self):
        # Reproduce the 5 keV case independently of future higher-statistics runs.
        ring_energy = 36_797.43
        histories = bs.SECTOR_HISTORIES
        ring = bs.yield_per_sr(ring_energy, histories, bs.solid_angle_sr(bs.POLAR_LO_DEG, bs.POLAR_HI_DEG))
        row = dict(window_kev=[2.0, 5.0], accepted_photons=14, escaped_energy_ev_in_window=ring_energy,
                   histories=histories, simulated_energy_kev_per_sr_electron=ring)
        measured = 1.5e-5
        # The remaining photons fall below the window, exceed it, or number
        # zero with positive energy. Recompute every derived sector field.
        for count, energy in [(5, 23_000.0), (12, 24_000.0), (14, 35_000.0)]:
            with self.subTest(count=count, energy=energy):
                row.update(bs.sector_fields(energy, count, histories, measured, ring))
                self.assertFalse(bs.consistent_sector(row, measured))

    def test_empty_complement_allows_roundoff_in_the_energy_sums(self):
        row = json.loads(bs.SECTOR_RESULTS.read_text())["runs"][0]
        measured = row["measured_energy_kev_per_sr_electron"]
        for direction in [0.0, math.inf]:
            with self.subTest(direction=direction):
                energy = math.nextafter(row["escaped_energy_ev_in_window"], direction)
                row.update(bs.sector_fields(energy, row["accepted_photons"], row["histories"],
                                            measured, row["simulated_energy_kev_per_sr_electron"]))
                self.assertTrue(bs.consistent_sector(row, measured))


class PointDetector(unittest.TestCase):
    def check_edited(self, edit) -> str:
        data = json.loads(bs.DETECTOR_RESULTS.read_text())
        edit(data["runs"])
        with tempfile.TemporaryDirectory() as tmp, patch.object(bs, "DETECTOR_RESULTS", Path(tmp) / "d.json"):
            bs.DETECTOR_RESULTS.write_text(json.dumps(data))
            with redirect_stderr(io.StringIO()) as err:
                self.assertEqual(bs.check_detector(bs.load_datasets()), 1)
        return err.getvalue()

    def test_committed_results_match_the_dataset(self):
        with redirect_stdout(io.StringIO()):
            self.assertEqual(bs.check_detector(bs.load_datasets()), 0)

    def test_a_missing_point_fails(self):
        self.assertIn("no result for", self.check_edited(lambda runs: runs.pop()))

    def test_an_edited_ratio_yield_or_sum_fails(self):
        for key in ["ratio", "uncollided_detector_kev_per_sr_electron", "ratio_range"]:
            with self.subTest(key=key):
                def edit(runs):
                    runs[0][key] = [1.0, 1.0] if key == "ratio_range" else 1.0
                self.assertIn(f"inconsistent `{key}`", self.check_edited(edit))

        def edit_sum(runs):
            runs[0]["sums"]["detector_ev_per_sr"] *= 1.1
        self.assertIn("inconsistent `ratio`", self.check_edited(edit_sum))

    def test_too_few_histories_fail(self):
        def edit(runs):
            runs[0]["sums"]["histories"] = 1000
        self.assertIn("too few histories", self.check_edited(edit))

    def test_impossible_counts_fail(self):
        def no_emissions(runs):
            runs[0]["sums"].update(emitted=0, ring_scattered=0)

        def no_scattered_photons(runs):
            runs[0]["sums"].update(ring_scattered=0, ring_scattered_ev=8899.0)

        def too_few_uncollided(runs):
            runs[0]["sums"]["ring_uncollided"] = 1

        def more_uncollided_than_emitted(runs):
            runs[0]["sums"]["emitted"] = runs[0]["sums"]["ring_uncollided"] - 1

        def fractional(runs):
            runs[0]["sums"]["emitted"] += 0.5

        for edit in [no_emissions, no_scattered_photons, too_few_uncollided,
                     more_uncollided_than_emitted, fractional]:
            with self.subTest(edit=edit.__name__):
                self.assertIn("missing or invalid sums", self.check_edited(edit))

    def test_detector_and_ring_scores_cannot_exceed_the_emissions(self):
        def too_few_emissions(runs):
            sums = runs[0]["sums"]
            sums["emitted"] = sums["ring_uncollided"]

        self.assertIn("missing or invalid sums", self.check_edited(too_few_emissions))

        window = [2.0, 5.0]
        sums = dict.fromkeys(bs.DETECTOR_SUMS, 0)
        sums.update(histories=1, emitted=1)
        limit = 5000.0 * 3.0 / (8.0 * math.pi)
        for key in ["detector_ev_per_sr", "ring_ev_per_sr"]:
            with self.subTest(key=key):
                self.assertTrue(bs.consistent_detector_sums({**sums, key: limit * (1.0 + 1e-12)}, window))
                self.assertFalse(bs.consistent_detector_sums({**sums, key: limit * 1.01}, window))

    def test_missing_invalid_and_mixed_builds_fail(self):
        def no_identity(runs):
            for run in runs:
                del run["version"], run["binary_sha256"]

        self.assertIn("missing build version or invalid executable SHA-256",
                      self.check_edited(no_identity))
        for key, value in [("version", " "), ("binary_sha256", "g" * 64)]:
            with self.subTest(key=key):
                def invalid(runs):
                    for run in runs:
                        run[key] = value

                self.assertIn("missing build version or invalid executable SHA-256",
                              self.check_edited(invalid))

        def mixed(runs):
            runs[-1]["binary_sha256"] = "0" * 64

        self.assertIn("requires one lindhard build", self.check_edited(mixed))

    def test_failed_write_preserves_published_detector_results(self):
        def fail_after_writing(_result, stream, **_kwargs):
            stream.write("{\n")
            raise OSError("short write")

        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "d.json"
            previous = bs.DETECTOR_RESULTS.read_bytes()
            output.write_bytes(previous)
            with patch.object(bs.json, "dump", side_effect=fail_after_writing), \
                    self.assertRaisesRegex(OSError, "short write"):
                bs.write_detector_results(output, [])
            self.assertEqual(output.read_bytes(), previous)
            self.assertEqual(list(Path(tmp).iterdir()), [output])

    def test_a_run_cannot_write_another_modes_results(self):
        with tempfile.TemporaryDirectory() as tmp:
            paths = {name: Path(tmp) / f"{name}.json"
                     for name in ["RESULTS", "SECTOR_RESULTS", "DETECTOR_RESULTS"]}
            modes = {"RESULTS": [], "SECTOR_RESULTS": ["--sector"], "DETECTOR_RESULTS": ["--detector"]}
            for name, flags in modes.items():
                for other in set(paths) - {name}:
                    paths[other].write_text("published")
                    args = ["b", "--run", *flags, "--energies", "5000", "--output", str(paths[other])]
                    with self.subTest(mode=name, output=other), patch.multiple(bs, **paths), \
                            patch.object(sys, "argv", args), \
                            patch.object(bs, "detector_binary", side_effect=AssertionError("started")), \
                            patch.object(bs.lindhard_cli, "lindhard_binary", side_effect=AssertionError("started")), \
                            redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit):
                        bs.main()
                    self.assertIn("reserved", err.getvalue())
                    self.assertEqual(paths[other].read_text(), "published")

    def test_detector_selections_are_honoured_or_rejected(self):
        for args, message in [(["--models", "kramers-born"], "elwert-born only"),
                              (["--sector"], "separate comparisons")]:
            with self.subTest(args=args), patch.object(sys, "argv", ["b", "--run", "--detector", *args]), \
                    patch.object(bs, "detector_binary", side_effect=AssertionError("started")), \
                    redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit):
                bs.main()
            self.assertIn(message, err.getvalue())
        # A requested check runs first, and its failure stops the runs.
        with patch.object(sys, "argv", ["b", "--check", "--run", "--detector"]), \
                patch.object(bs, "check_detector", return_value=1) as check, \
                patch.object(bs, "detector_binary", side_effect=AssertionError("started")), \
                redirect_stdout(io.StringIO()):
            self.assertEqual(bs.main(), 1)
        check.assert_called_once()

    def test_a_sparse_partial_run_is_written_and_tabulated(self):
        point = bs.runnable_points(bs.load_datasets())[0]
        empty = dict.fromkeys(bs.DETECTOR_SUMS, 0)
        one = {**empty, "histories": 100, "emitted": 1, "detector_ev_per_sr": 500.0,
               "ring_ev_per_sr": 600.0}
        for batches in [[one, {**empty, "histories": 100}], [{**empty, "histories": 100}] * 2]:
            out = {"histories": 200, "brems_model": bs.DETECTOR_MODEL, "cutoff_ev": 2000.0,
                   "seed": 1, "version": "0", "batches": batches}
            done = subprocess.CompletedProcess([], 0, stdout=json.dumps(out), stderr="")
            with tempfile.TemporaryDirectory() as tmp, patch.object(bs, "RUNS", Path(tmp) / "runs"), \
                    patch.object(bs, "detector_binary", return_value=Path(sys.executable)), \
                    patch.object(bs.lindhard_cli.subprocess, "run", return_value=done), \
                    patch.object(sys, "argv", ["b", "--run", "--detector", "--energies", str(point["energy_ev"]),
                                               "--histories", "200", "--output", str(Path(tmp) / "d.json")]), \
                    redirect_stdout(io.StringIO()) as stdout:
                self.assertEqual(bs.main(), 0)
            self.assertIn("| — |", stdout.getvalue())

    def test_a_detector_run_does_not_start_the_ring_runs(self):
        run = json.loads(bs.DETECTOR_RESULTS.read_text())["runs"][0]
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(sys, "argv", ["b", "--run", "--detector", "--output", str(Path(tmp) / "d.json")]), \
                patch.object(bs, "detector_binary", return_value=Path(sys.executable)), \
                patch.object(bs, "simulate_detector", return_value=run) as detector, \
                patch.object(bs, "simulate", side_effect=AssertionError("ring run")), \
                redirect_stdout(io.StringIO()):
            self.assertEqual(bs.main(), 0)
        self.assertEqual(detector.call_count, len(bs.runnable_points(bs.load_datasets())))

    def test_replaced_executable_stops_the_sweep_before_publishing(self):
        simulate = bs.simulate_detector
        histories = 100
        batch = {**dict.fromkeys(bs.DETECTOR_SUMS, 0), "histories": histories}
        payload = {"histories": histories, "brems_model": bs.DETECTOR_MODEL, "cutoff_ev": 2000.0,
                   "seed": 1, "version": "0", "batches": [batch]}
        done = subprocess.CompletedProcess([], 0, stdout=json.dumps(payload), stderr="")
        with tempfile.TemporaryDirectory() as tmp:
            binary = Path(tmp) / "detector"
            replacement = Path(tmp) / "detector-new"
            output = Path(tmp) / "d.json"
            binary.write_bytes(b"first build")
            replacement.write_bytes(b"next build")
            output.write_text("published")

            def simulate_and_replace(*args):
                row = simulate(*args)
                replacement.replace(binary)
                return row

            argv = ["b", "--run", "--detector", "--histories", str(histories), "--output", str(output)]
            with patch.object(bs, "RUNS", Path(tmp) / "runs"), \
                    patch.object(bs, "detector_binary", return_value=binary), \
                    patch.object(bs, "simulate_detector", side_effect=simulate_and_replace), \
                    patch.object(bs.lindhard_cli.subprocess, "run", return_value=done) as launch, \
                    patch.object(sys, "argv", argv), redirect_stdout(io.StringIO()), \
                    redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit):
                bs.main()
            self.assertIn("changed during the sweep", err.getvalue())
            launch.assert_called_once()
            self.assertEqual(output.read_text(), "published")

    def test_fields_from_known_sums(self):
        point = {"energy_kev_per_sr_electron": 1e-3, "unc_rel": 0.09}
        sums = dict(histories=1000, emitted=10, detector_ev_per_sr=900.0, ring_ev_per_sr=1000.0,
                    ring_uncollided_ev=200.0, ring_scattered_ev=10.0, ring_uncollided=4,
                    ring_scattered=1)
        got = bs.detector_fields(sums, 0.12, point)
        self.assertAlmostEqual(got["detector_over_ring"], 0.9)
        self.assertAlmostEqual(got["scattered_over_uncollided"], 0.05)
        self.assertAlmostEqual(got["ratio"], 0.945)
        self.assertAlmostEqual(got["ratio_range"][0], 0.9 * 0.85)
        self.assertAlmostEqual(got["ratio_range"][1], 0.99 * 1.15)

    def test_batch_standard_error(self):
        batch = dict.fromkeys(bs.DETECTOR_SUMS, 0)
        batches = [{**batch, "histories": 10, "detector_ev_per_sr": v} for v in [1.0, 3.0]]
        sums, se = bs.batch_sums(batches)
        self.assertEqual(sums["detector_ev_per_sr"], 4.0)
        self.assertAlmostEqual(se, 0.5)


class Results(unittest.TestCase):
    def test_committed_results_match_the_dataset(self):
        self.assertTrue(bs.RESULTS.is_file(), "missing committed bremsstrahlung results")
        datasets = bs.load_datasets()
        self.assertEqual(bs.check(datasets), 0)
        runs = bs.load_results()["runs"]
        self.assertEqual(len(runs), len(bs.MODELS) * len(bs.runnable_points(datasets)))
        for r in runs:
            self.assertAlmostEqual(r["ratio"], r["simulated_energy_kev_per_sr_electron"] / r["measured_energy_kev_per_sr_electron"], places=12)
            self.assertEqual(r["cutoff_ev"], r["window_kev"][0] * 1000.0)
            self.assertIn(r["brems_model"], bs.MODELS)
            point = next(p for p in bs.runnable_points(datasets) if (p["target"], p["energy_ev"]) == (r["target"], r["energy_ev"]))
            self.assertEqual(r.get("exclude_kev") or [], point.get("exclude_kev") or [])
            # What the detector accepts is part of what escapes, which is part
            # of what was radiated.
            self.assertLessEqual(r["escaped_energy_ev_in_window"] / r["histories"], r["escaped_ev_per_primary"])
            self.assertLess(r["escaped_ev_per_primary"], r["radiated_ev_per_primary"])

    def test_invalid_runs_preserve_both_published_results(self):
        original = bs.RESULTS.read_bytes()
        original_sector = bs.SECTOR_RESULTS.read_bytes()
        with tempfile.TemporaryDirectory() as tmp:
            published = Path(tmp) / "results.json"
            published.write_bytes(original)
            sector = Path(tmp) / "sector.json"
            sector.write_bytes(original_sector)
            selections = [
                (["--targets", "Ti"], "no runnable points"),
                (["--energies", "5000"], "requires --output"),
                (["--energies", "5000", "--output", str(published)], "requires --output"),
                (["--histories", "500000"], "requires --output"),
                (["--models", "elwert-born"], "requires --output"),
                (["--sector", "--energies", "5000"], "requires --output"),
                (["--sector", "--histories", "500000", "--output", str(sector)], "requires --output"),
                (["--sector", "--output", str(published)], "reserved"),
                (["--sector", "--energies", "5000", "--output", str(published)], "reserved"),
                (["--output", str(sector)], "reserved"),
                (["--energies", "5000", "--output", str(sector)], "reserved"),
            ]
            for args, message in selections:
                with self.subTest(args=args):
                    with (patch.multiple(bs, RESULTS=published, SECTOR_RESULTS=sector),
                          patch.object(sys, "argv", ["bremsstrahlung.py", "--run", *args]),
                          patch.object(bs.lindhard_cli, "lindhard_binary",
                                       side_effect=AssertionError("looked up the binary for an invalid run")) as binary,
                          redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit) as exit):
                        bs.main()
                    self.assertEqual(exit.exception.code, 2)
                    self.assertIn(message, err.getvalue())
                    binary.assert_not_called()
                    self.assertEqual(published.read_bytes(), original)
                    self.assertEqual(sector.read_bytes(), original_sector)

    def test_partial_results_write_only_to_the_requested_path(self):
        original = bs.RESULTS.read_bytes()
        rows = [r for r in json.loads(original)["runs"] if r["energy_ev"] == 5000]
        with tempfile.TemporaryDirectory() as tmp:
            published = Path(tmp) / "results.json"
            published.write_bytes(original)
            scratch = Path(tmp) / "partial.json"
            args = ["bremsstrahlung.py", "--run", "--energies", "5000", "--output", str(scratch)]
            with (patch.object(bs, "RESULTS", published), patch.object(sys, "argv", args),
                  patch.object(bs.lindhard_cli, "lindhard_binary", return_value=Path(sys.executable)),
                  patch.object(bs, "simulate", side_effect=rows) as simulate, redirect_stdout(io.StringIO())):
                self.assertEqual(bs.main(), 0)
            self.assertEqual(simulate.call_count, len(bs.MODELS))
            self.assertEqual(simulate.call_args.args[1]["energy_ev"], 5000)
            self.assertEqual(published.read_bytes(), original)
            result = json.loads(scratch.read_text())
            self.assertEqual(result["runs"], rows)
            for model in bs.MODELS:
                self.assertIn(model, result["physics"])

    def test_single_model_export_describes_only_that_model(self):
        rows = [r for r in bs.load_results()["runs"] if r["energy_ev"] == 5000]
        with tempfile.TemporaryDirectory() as tmp:
            scratch = Path(tmp) / "partial.json"
            for row in rows:
                model = row["brems_model"]
                with self.subTest(model=model):
                    args = ["bremsstrahlung.py", "--run", "--energies", "5000",
                            "--models", model, "--output", str(scratch)]
                    with (patch.object(sys, "argv", args),
                          patch.object(bs.lindhard_cli, "lindhard_binary", return_value=Path(sys.executable)),
                          patch.object(bs, "simulate", return_value=row) as simulate, redirect_stdout(io.StringIO())):
                        self.assertEqual(bs.main(), 0)
                    simulate.assert_called_once()
                    self.assertEqual(simulate.call_args.args[3], model)
                    result = json.loads(scratch.read_text())
                    self.assertEqual(result["runs"], [row])
                    self.assertIn(model, result["physics"])
                    for other in set(bs.MODELS) - {model}:
                        self.assertNotIn(other, result["physics"])

    def test_swapped_models_fail_the_results_check(self):
        datasets = bs.load_datasets()
        data = bs.load_results()
        born, elwert = [r for r in data["runs"] if r["energy_ev"] == 5000]
        born["brems_model"], elwert["brems_model"] = elwert["brems_model"], born["brems_model"]
        with tempfile.TemporaryDirectory() as tmp, patch.object(bs, "RESULTS", Path(tmp) / "results.json"):
            bs.RESULTS.write_text(json.dumps(data))
            with redirect_stderr(io.StringIO()) as err:
                self.assertEqual(bs.check(datasets), 1)
            self.assertIn("expected run ID", err.getvalue())

    def test_a_result_without_a_dataset_point_is_rejected(self):
        data = bs.load_results()
        data["runs"].append(dict(data["runs"][0], target="W", ratio=1.0))
        with tempfile.TemporaryDirectory() as tmp, patch.object(bs, "RESULTS", Path(tmp) / "results.json"):
            bs.RESULTS.write_text(json.dumps(data))
            with redirect_stderr(io.StringIO()) as err:
                self.assertEqual(bs.check(bs.load_datasets()), 1)
            self.assertIn("unexpected result for W", err.getvalue())

    def test_a_perfect_match_must_follow_from_the_accepted_energy(self):
        data = bs.load_results()
        row = data["runs"][0]
        row["simulated_energy_kev_per_sr_electron"] = row["measured_energy_kev_per_sr_electron"]
        row["ratio"] = 1.0
        with tempfile.TemporaryDirectory() as tmp, patch.object(bs, "RESULTS", Path(tmp) / "results.json"):
            bs.RESULTS.write_text(json.dumps(data))
            with redirect_stderr(io.StringIO()) as err:
                self.assertEqual(bs.check(bs.load_datasets()), 1)
            self.assertIn("inconsistent simulated yield or ratio", err.getvalue())

    def test_acceptance_is_not_extrapolated_over_the_hemisphere(self):
        # 50 photons of 3 keV in 10 million histories: 0.015 eV per primary,
        # inside the escaped energy although 2 pi / omega times it is not.
        row = dict(bs.load_results()["runs"][0], accepted_photons=50,
                   escaped_energy_ev_in_window=150_000.0)
        omega = row["polar_solid_angle_sr"]
        self.assertGreater(0.015 * 2.0 * math.pi / omega, row["radiated_ev_per_primary"])
        self.assertTrue(bs.consistent_acceptance(row))
        self.assertFalse(bs.consistent_acceptance(dict(row, escaped_ev_per_primary=0.014)))

    def test_accepted_count_must_fit_the_accepted_energy(self):
        datasets = bs.load_datasets()
        original = bs.RESULTS.read_text()
        with tempfile.TemporaryDirectory() as tmp, patch.object(bs, "RESULTS", Path(tmp) / "results.json"):
            front = json.loads(original)["runs"][0]["escapes_front"]
            # The front-face count in place of the detector's, too few photons
            # for the energy, and energy with no photons.
            for count in [front, 1, 0]:
                with self.subTest(count=count):
                    data = json.loads(original)
                    row = data["runs"][0]
                    row["accepted_photons"] = count
                    row["counting_unc_rel"] = bs.counting_uncertainty(count)
                    bs.RESULTS.write_text(json.dumps(data))
                    with redirect_stderr(io.StringIO()) as err:
                        self.assertEqual(bs.check(datasets), 1)
                    self.assertIn("accepted energy disagrees", err.getvalue())

    def test_measured_uncertainty_must_match_the_dataset(self):
        datasets = bs.load_datasets()
        original = bs.RESULTS.read_text()
        with tempfile.TemporaryDirectory() as tmp, patch.object(bs, "RESULTS", Path(tmp) / "results.json"):
            data = json.loads(original)
            data["runs"][0]["measured_unc_rel"] = 0.01
            bs.RESULTS.write_text(json.dumps(data))
            with redirect_stderr(io.StringIO()) as err:
                self.assertEqual(bs.check(datasets), 1)
            self.assertIn("measurement uncertainty differs", err.getvalue())

    def test_published_results_require_full_statistics_and_one_binary(self):
        datasets = bs.load_datasets()
        original = bs.RESULTS.read_text()
        with tempfile.TemporaryDirectory() as tmp, patch.object(bs, "RESULTS", Path(tmp) / "results.json"):
            for field, value in [
                ("histories", 500_000),
                ("binary_sha256", "a" * 64),
                ("version", "different-build"),
            ]:
                with self.subTest(field=field):
                    data = json.loads(original)
                    row = data["runs"][1]
                    if field == "histories":
                        # Keep the yield and ratio consistent, as in a shorter run.
                        row["escaped_energy_ev_in_window"] *= value / row["histories"]
                    row[field] = value
                    bs.RESULTS.write_text(json.dumps(data))
                    with redirect_stderr(io.StringIO()):
                        self.assertEqual(bs.check(datasets), 1)

    def test_inconsistent_results_fail_the_check(self):
        original = bs.RESULTS
        with tempfile.TemporaryDirectory() as tmp, patch.object(bs, "RESULTS", Path(tmp) / "results.json"):
            datasets = bs.load_datasets()
            self.assertEqual(bs.check(datasets), 1)
            for index, key, value in [
                (0, "measured_energy_kev_per_sr_electron", 0),
                (2, "exclude_kev", []),
                (1, "accepted_photons", -1),
                (0, "counting_unc_rel", -1.0),
                (0, "histories", 0),
                (0, "escaped_energy_ev_in_window", -1),
                (0, "polar_solid_angle_sr", 0.0),
                (0, "id", "al_5kev_elwert"),
            ]:
                data = json.loads(original.read_text())
                data["runs"][index][key] = value
                bs.RESULTS.write_text(json.dumps(data))
                self.assertEqual(bs.check(datasets), 1)


class ApertureResults(unittest.TestCase):
    def test_fresh_and_reused_scores_keep_the_validated_optical_digest(self):
        p, model = aperture.cases([base()])[0]
        n = aperture.HISTORIES[p["target"]][p["energy_ev"]]
        sums = dict(histories=n, emitted=1, collisions=0, direct_ev_per_sr=2.0,
                    scattered_ev_per_sr=0.0, history_score_squared=4.0)
        payload = {**aperture.setup(p, model), "sums": sums, "version": "fixture"}
        done = subprocess.CompletedProcess([], 0, stdout=json.dumps(payload))
        cli = aperture.cli
        binary = cli.SweepBinary(Path(sys.executable))
        run_dir = cli.run_dir

        with tempfile.TemporaryDirectory() as tmp:
            elf = Path(tmp) / "optical.toml"

            def replace_after_validation(*args, **kwargs):
                completed = run_dir(*args, **kwargs)
                elf.write_bytes(b"replacement")
                return completed

            with (patch.object(bs, "RUNS", Path(tmp) / "runs"),
                  patch.object(bs, "optical_elf", return_value=elf),
                  patch.object(cli, "invoke", return_value=done) as launch,
                  patch.object(cli, "run_dir", side_effect=replace_after_validation)):
                for case in ("fresh", "reused"):
                    with self.subTest(case=case):
                        # Restore the original input so the second call hits the cache.
                        elf.write_bytes(b"original")
                        digest = cli.sha256_file(elf)
                        row = aperture.simulate(binary, p, model)
                        launch.assert_called_once()
                        self.assertEqual(row["elf_sha256"], digest)
                        with self.assertRaisesRegex(ValueError, "optical input differs"):
                            aperture.check_run(row, p, model)

    def test_all_and_only_eligible_measurements_for_both_spectra(self):
        d = base()
        cases = aperture.cases([d])
        expected = {(target, e * 1000, model)
                    for target, energies in [("Al", [5, 10, 15, 20, 25]), ("Ti", [10, 15, 20, 25])]
                    for e in energies for model in bs.MODELS}
        self.assertEqual({(p["target"], p["energy_ev"], model) for p, model in cases}, expected)
        # Removing both a measurement and its simulations cannot shrink the sweep.
        d["points"].remove(next(p for p in d["points"] if p["target"] == "Ti" and p["energy_ev"] == 10000))
        with self.assertRaisesRegex(ValueError, "eligible"):
            aperture.cases([d])

    def test_committed_aperture_results_and_damaged_copies(self):
        raw = aperture.RESULTS.read_text()
        datasets = bs.load_datasets()
        aperture.verify(json.loads(raw), datasets)
        for key in ("ratio", "ratio_unc", "standard_error_kev_per_sr_electron",
                    "simulated_kev_per_sr_electron", "solid_angle_sr", "radius_m",
                    "incidence_deg", "detector_azimuth_deg", "cutoff_ev"):
            with self.subTest(key=key):
                result = json.loads(raw)
                result["runs"][0][key] += 1
                with self.assertRaisesRegex(ValueError, key):
                    aperture.verify(result, datasets)
        for key in ("direct_ev_per_sr", "scattered_ev_per_sr", "history_score_squared", "histories"):
            with self.subTest(key=key):
                result = json.loads(raw)
                result["runs"][0]["sums"][key] *= 2
                with self.assertRaises(ValueError):
                    aperture.verify(result, datasets)
        for damage in ("missing", "duplicate"):
            result = json.loads(raw)
            result["runs"].pop()
            if damage == "duplicate":
                result["runs"].append(result["runs"][0])
            with self.assertRaisesRegex(ValueError, "incomplete or duplicate"):
                aperture.verify(result, datasets)

    def test_elwert_reproduces_each_selected_absolute_yield_within_25_percent(self):
        for r in json.loads(aperture.RESULTS.read_text())["runs"]:
            if r["brems_model"] == "elwert-born":
                with self.subTest(target=r["target"], beam_energy_ev=r["beam_energy_ev"]):
                    self.assertLessEqual(abs(r["ratio"] - 1), bs.REPRODUCTION_TOLERANCE)

    def test_one_contributing_primary_keeps_covariance_and_zeros(self):
        p, _ = aperture.cases([base()])[0]
        n = aperture.HISTORIES[p["target"]][p["energy_ev"]]
        sums = dict(histories=n, emitted=1, collisions=1, direct_ev_per_sr=2.0,
                    scattered_ev_per_sr=3.0, history_score_squared=25.0)
        metrics = aperture.derived(sums, p)
        mean = 5.0 / n / 1000
        self.assertTrue(math.isclose(metrics["simulated_kev_per_sr_electron"], mean))
        self.assertTrue(math.isclose(metrics["standard_error_kev_per_sr_electron"], mean))
        # Omitting the cross term would claim two scoring primaries from one photon.
        with self.assertRaisesRegex(ValueError, "second moment"):
            aperture.derived(dict(sums, history_score_squared=13.0), p)

    def test_combined_check_requires_the_aperture_file(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(aperture, "RESULTS", Path(tmp) / "absent"), \
             patch.object(sys, "argv", ["b", "--check"]), redirect_stderr(io.StringIO()), redirect_stdout(io.StringIO()):
            self.assertEqual(bs.main(), 1)

    def test_other_sweeps_cannot_publish_over_the_aperture_results(self):
        for flags in ([], ["--sector"], ["--detector"]):
            with patch.object(sys, "argv", ["b", "--run", *flags, "--output", str(aperture.RESULTS)]), \
                 redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                bs.main()


if __name__ == "__main__":
    unittest.main()
