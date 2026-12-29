#!/usr/bin/env python3
"""Tests of the input generation of backscatter.py (#148): the baseline
variants and the fast-secondary sensitivity inputs; and of its run reuse
through the contract of validation/lib/lindhard_cli.py (#1046).
Standard library only; no simulation is run:

    python3 validation/experiments/test_backscatter.py
"""

from __future__ import annotations

import json
import multiprocessing
import os
import stat
import sys
import tempfile
import time
import tomllib
import unittest
from pathlib import Path
from unittest import mock

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import backscatter as bs  # noqa: E402
import lindhard_cli as lc  # noqa: E402
import se_yield  # noqa: E402


def committed(target: str) -> tuple[str, Path]:
    inp = bs.INPUTS / f"eta_{target.lower()}.toml"
    return inp.read_text(), inp.parent


class SecondaryInputs(unittest.TestCase):
    def test_band_provenance_per_material(self):
        # Al, Cu and Au use the single free-electron-metal string; Si is an
        # insulator with its own provenance (#149). The results JSON records
        # the per-target dict under "band_provenance".
        self.assertIsInstance(se_yield.METAL_BAND_PROVENANCE, str)
        for t in bs.SECONDARY_TARGETS:
            if t == "Si":
                self.assertEqual(se_yield.BAND[t]["kind"], "insulator")
            else:
                self.assertEqual(se_yield.BAND[t]["kind"], "free-electron-metal")
                self.assertIs(se_yield.BAND_PROVENANCE[t], se_yield.METAL_BAND_PROVENANCE)
        committed_meta = json.loads(bs.RESULTS.read_text())["secondary_sensitivity"]
        self.assertEqual(committed_meta["band_provenance"],
                         {t: se_yield.BAND_PROVENANCE[t] for t in bs.SECONDARY_TARGETS})

    def test_targets_and_gaps(self):
        self.assertEqual(bs.SECONDARY_TARGETS, ["Al", "Cu", "Si", "Au"])
        self.assertEqual(set(bs.SECONDARY_GAPS), {"C"})
        for t in bs.SECONDARY_TARGETS:
            self.assertIn(t, se_yield.BAND)
        for e in (1.0, 5.0, 10.0, 30.0):
            self.assertIn(e, bs.SECONDARY_ENERGIES_KEV)

    def test_only_secondaries_boundary_and_band_differ_from_the_baseline(self):
        for t in bs.SECONDARY_TARGETS:
            base, d = committed(t)
            plain = tomllib.loads(bs.variant_input(base, d, 5.0, 1000, True, True))
            sec = tomllib.loads(bs.secondary_input(base, d, t, 5.0, 1000))
            band = sec["electron"]["materials"][t].pop("band")
            expected = tomllib.loads(se_yield.band_line(t, "mid"))["band"]
            self.assertEqual(band, expected)
            self.assertEqual(band["provenance"], se_yield.BAND_PROVENANCE[t].replace('"', "'"))
            if t == "Si":
                self.assertEqual(band["kind"], "insulator")
            else:
                self.assertEqual(band["kind"], "free-electron-metal")
                self.assertEqual(band["valence_electrons_per_atom"],
                                 se_yield.BAND[t]["valence_electrons_per_atom"])
                self.assertEqual(band["work_function_ev"], se_yield.BAND[t]["work_function_ev"]["mid"])
            tr = sec["electron"]["transport"]
            self.assertEqual(tr.pop("secondaries"), "kieft-bosch")
            self.assertEqual(tr.pop("boundary"), "step-barrier")
            ptr = plain["electron"]["transport"]
            self.assertEqual(ptr.pop("secondaries"), "off")
            self.assertEqual(ptr.pop("boundary"), "transparent")
            self.assertEqual(sec, plain)
            self.assertEqual(sec["electron"]["beam"]["energy_ev"], 5000.0)
            self.assertEqual(sec["run"]["histories"], 1000)


def _run_competing_build(binary, text, work, ready, eta):
    build = lc.SweepBinary(binary)
    ready.set()
    eta.value = bs.run_one(build, build.sha256, text, work, None)["eta"]


class ReuseManifest(unittest.TestCase):
    """`run_one` reuses a finished run through the contract of
    validation/lib/lindhard_cli.py (validation/README.md, "Resuming a sweep"):
    only a run of this executable's bytes, this exact input and these
    optical_elf bytes. The stand-in for the CLI is a throwaway script, and
    by default stand-ins share the git description "v1", as two builds of
    one commit do (#1046)."""

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.root = Path(self._tmp.name)
        self.elf = self.root / "a.elf"
        self.elf.write_bytes(b"data-1")
        self.text = f'[x]\noptical_elf = {json.dumps(str(self.elf))}\n'
        self.work = self.root / "run"
        self.binary = self.root / "fake"
        self.log = self.root / "launches"

    def fake(self, code: int = 0, write_summary: bool = True, pre: str = "", eta: float = 0.5,
             git_describe: str = "v1", post: str = "") -> str:
        """Write the stand-in executable and return the SHA-256 of its bytes."""
        summary = f'{{"software":{{"git_describe":"{git_describe}"}},"results":{{"histories":100,' \
                  f'"yields":{{"backscatter_eta":{eta},"secondary_delta":0.0}},' \
                  '"front":{"fast":{"count":1}},' \
                  '"budget":{"relative_imbalance":0.0}},"physics":{"transport":{"layers":[{"elastic_model":"m"}]}},' \
                  '"run":{"table_build_s":0.0}}'
        body = f'mkdir -p "$4"\necho run >> {json.dumps(str(self.log))}\n' + (
            f"echo '{summary}' > \"$4/{bs.SUMMARY}\"\n" if write_summary else "")
        version = f'if [ "$1" = --version ]; then echo "lindhard {git_describe}"; exit 0; fi\n'
        self.binary.write_text(f"#!/bin/sh\n{version}{pre}{body}{post}exit {code}\n")
        self.binary.chmod(self.binary.stat().st_mode | stat.S_IXUSR)
        return lc.binary_sha256(self.binary)

    def launches(self) -> int:
        return len(self.log.read_text().splitlines()) if self.log.exists() else 0

    def run_it(self, binary_id, *, reuse=True):
        return bs.run_one(self.binary, binary_id, self.text, self.work, None, reuse=reuse)

    def manifest(self) -> Path:
        return self.work / lc.MANIFEST_NAME

    def test_unchanged_reused(self):
        binary_id = self.fake()
        self.run_it(binary_id)
        self.binary.unlink()  # a rerun would fail now
        self.assertEqual(self.run_it(binary_id)["histories"], 100)
        self.assertEqual(self.launches(), 1)

    def test_default_sweep_can_be_resumed(self):
        self.fake()
        results = self.root / "baseline.json"
        baseline = {"histories": 100, "eta": 0.5, "secondary_delta": 0.0}
        runs = {f"{e:g}": baseline for e in bs.SECONDARY_ENERGIES_KEV}
        results.write_text(json.dumps({"histories": 100, "targets": [{"target": "Si", "runs": runs}]}))
        argv = ["backscatter.py", "--verify-baseline-only", "--targets", "Si", "--histories", "100"]
        with (
            mock.patch.dict(os.environ, LINDHARD_BIN=str(self.binary)),
            mock.patch.object(lc, "RUNS", self.root),
            mock.patch.object(bs, "TABLE_CACHE", self.root / "tables"),
            mock.patch.object(bs, "RESULTS", results),
        ):
            for flags, launches in [([], len(runs)), (["--reuse"], len(runs)), ([], 2 * len(runs))]:
                with mock.patch.object(sys, "argv", argv + flags):
                    self.assertEqual(bs.main(), 0)
                self.assertEqual(self.launches(), launches)

    def test_same_describe_different_executable_reruns(self):
        self.run_it(self.fake())      # build A
        build_b = self.fake(code=1)   # build B: other bytes, same version text; it fails if launched
        with self.assertRaises(SystemExit):
            self.run_it(build_b)
        self.assertEqual(self.launches(), 2)

    def test_replacement_between_runs_keeps_only_the_first_result_for_resume(self):
        self.fake(eta=0.75, git_describe="v2")
        rebuilt = self.binary.rename(self.root / "rebuilt")
        build_a = self.fake(eta=0.25)
        original = self.root / "original"
        results = self.root / "results.json"
        input_dir = self.root / "inputs"
        input_dir.mkdir()
        (input_dir / "eta_si.toml").write_text(
            f'energy_ev = 1000.0\nhistories = 100\nexchange = true\n'
            f'optical_elf = {json.dumps(str(self.elf))}\n'
        )
        run_one = bs.run_one

        def replace_after_first(*args, **kwargs):
            result = run_one(*args, **kwargs)
            if self.launches() == 1:
                self.binary.rename(original)
                rebuilt.replace(self.binary)
            return result

        argv = ["backscatter.py", "--skip-secondaries"]
        with (
            mock.patch.dict(os.environ, LINDHARD_BIN=str(self.binary)),
            mock.patch.object(lc, "REPO", self.root),
            mock.patch.object(lc, "RUNS", self.root),
            mock.patch.object(bs, "TABLE_CACHE", self.root / "tables"),
            mock.patch.object(bs, "RESULTS", results),
            mock.patch.object(bs, "INPUTS", input_dir),
            mock.patch.object(bs, "TARGETS", ["Si"]),
            mock.patch.object(bs, "ENERGIES_KEV", [1.0, 5.0]),
            mock.patch.object(bs, "SENSITIVITY_ENERGIES_KEV", []),
        ):
            with (
                mock.patch.object(bs, "run_one", replace_after_first),
                mock.patch.object(sys, "argv", argv),
                self.assertRaises(SystemExit),
            ):
                bs.main()
            self.assertEqual(self.launches(), 1)
            self.assertFalse(results.exists())
            first = self.root / "backscatter" / "Si_1keV_both" / lc.MANIFEST_NAME
            self.assertEqual(json.loads(first.read_text())["binary_sha256"], build_a)
            second = self.root / "backscatter" / "Si_5keV_both" / lc.MANIFEST_NAME
            self.assertFalse(second.exists())

            original.replace(self.binary)
            with mock.patch.object(sys, "argv", argv + ["--reuse"]):
                self.assertEqual(bs.main(), 0)
            self.assertEqual(self.launches(), 2)  # only the second result needed a launch
            out = json.loads(results.read_text())
            self.assertEqual(out["lindhard"], "lindhard v1")
            self.assertEqual([row["eta"] for row in out["targets"][0]["runs"].values()], [0.25, 0.25])

    def test_rebuilt_executable_reports_its_own_result(self):
        self.assertEqual(self.run_it(self.fake(eta=0.25))["eta"], 0.25)
        # Another build of the same commit reports another coefficient.
        self.assertEqual(self.run_it(self.fake(eta=0.75))["eta"], 0.75)
        self.assertEqual(self.launches(), 2)

    def test_resume_after_overlapping_builds_returns_its_own_result(self):
        self.fake(eta=0.75)
        binary_b = self.binary.rename(self.root / "build-b")
        build_a = self.fake(eta=0.25)
        ctx = multiprocessing.get_context("spawn")
        ready, eta_b = ctx.Event(), ctx.Value("d", 0)
        other = ctx.Process(target=_run_competing_build, args=(binary_b, self.text, self.work, ready, eta_b))
        invoke = lc.invoke

        def overlap(binary, args):
            result = invoke(binary, args)
            # A has written its summary. Give B a chance to finish in the
            # same directory before A reads that summary and publishes it.
            other.start()
            self.assertTrue(ready.wait(10), "build B did not start")
            other.join(timeout=1)
            return result

        try:
            with mock.patch.object(lc, "invoke", overlap):
                first = self.run_it(build_a, reuse=False)
            other.join(timeout=10)
            self.assertEqual(other.exitcode, 0)
        finally:
            if other.is_alive():
                other.terminate()
                other.join()
        self.assertEqual(self.run_it(build_a)["eta"], 0.25)
        self.assertEqual(first["eta"], 0.25)
        self.assertEqual(eta_b.value, 0.75)
        self.assertEqual(self.launches(), 3)
        self.assertEqual(self.run_it(build_a)["eta"], 0.25)
        self.assertEqual(self.launches(), 3)

    def test_resume_after_interrupted_driver_returns_its_own_result(self):
        started, release, finished = (self.root / name for name in ("started", "release", "finished"))

        def wait_for(path):
            # Bound the stand-in's wait even if the test fails before signaling.
            return (f'i=0; while [ ! -f "{path}" ]; do sleep 0.05; i=$((i + 1)); '
                    f'[ "$i" -lt 200 ] || exit 1; done\n')

        self.fake(eta=0.25, git_describe="A",
                  pre=f'touch "{started}"\n' + wait_for(release),
                  post=f'touch "{finished}"\n')
        binary_a = self.binary.rename(self.root / "build-a")
        # B writes first, releases A's surviving CLI, and exits only after A
        # has written its own summary. Both drivers use the same run directory.
        build_b = self.fake(eta=0.75, git_describe="B",
                            post=f'touch "{release}"\n' + wait_for(finished))
        ctx = multiprocessing.get_context("spawn")
        ready, eta_a = ctx.Event(), ctx.Value("d", 0)
        driver = ctx.Process(target=_run_competing_build,
                             args=(binary_a, self.text, self.work, ready, eta_a))
        driver.start()
        try:
            deadline = time.monotonic() + 10
            while not started.exists() and driver.is_alive() and time.monotonic() < deadline:
                time.sleep(0.05)
            self.assertTrue(started.exists(), "build A did not launch")
            driver.terminate()
            driver.join(timeout=10)
            self.assertIsNotNone(driver.exitcode)
            self.assertNotEqual(driver.exitcode, 0)
            self.assertFalse(finished.exists(), "build A should still be waiting")
            first_b = self.run_it(build_b, reuse=False)
            resumed_b = self.run_it(build_b)
            self.assertEqual(resumed_b["eta"], 0.75)
            self.assertEqual(resumed_b["version"], "B")
            self.assertEqual(first_b["eta"], 0.75)
            self.assertEqual(self.launches(), 2)
            self.assertEqual(json.loads(self.manifest().read_text())["binary_sha256"], build_b)
        finally:
            release.touch()
            if driver.is_alive():
                driver.terminate()
                driver.join()
            deadline = time.monotonic() + 10
            while started.exists() and not finished.exists() and time.monotonic() < deadline:
                time.sleep(0.05)

    def test_changed_input_reruns(self):
        binary_id = self.fake()
        self.run_it(binary_id)
        self.text += "x = 1\n"
        self.run_it(binary_id)
        self.assertEqual(self.launches(), 2)

    def test_edited_elf_reruns(self):
        binary_id = self.fake()
        self.run_it(binary_id)
        self.elf.write_bytes(b"data-2")
        self.run_it(binary_id)
        self.assertEqual(self.launches(), 2)

    def test_missing_elf_is_an_error(self):
        binary_id = self.fake()
        self.run_it(binary_id)
        self.elf.unlink()
        with self.assertRaises(SystemExit):
            self.run_it(binary_id)
        self.assertEqual(self.launches(), 1)  # never launched

    def test_missing_malformed_obsolete_manifest_reruns(self):
        binary_id = self.fake()
        self.run_it(binary_id)
        m = self.manifest()
        good = json.loads(m.read_text())
        wrong_hash, wrong_elf = "0" * 64, [{"path": str(self.elf), "sha256": "0" * 64}]
        bad = [None, "{not json", "[]",
               json.dumps({**good, "manifest_version": 99}),
               json.dumps({**good, "complete": False}),
               json.dumps({**good, "binary_sha256": wrong_hash}),
               json.dumps({**good, "input_sha256": wrong_hash}),
               json.dumps({**good, "data_files": wrong_elf}),
               json.dumps({**good, "summary": "summary.json"}),
               json.dumps({k: v for k, v in good.items() if k != "summary_sha256"})]
        for n, text in enumerate(bad, 2):
            if text is None:
                m.unlink()
            else:
                m.write_text(text)
            self.run_it(binary_id)
            self.assertEqual(self.launches(), n, text)
        m.write_text(json.dumps(good))
        self.run_it(binary_id)
        self.assertEqual(self.launches(), len(bad) + 1)

    def test_altered_summary_reruns(self):
        binary_id = self.fake()
        self.run_it(binary_id)
        summary = self.work / "out" / bs.SUMMARY
        summary.write_text(summary.read_text() + " ")  # bytes differ from the manifest
        self.run_it(binary_id)
        self.assertEqual(self.launches(), 2)

    def test_failed_rerun_leaves_no_manifest(self):
        binary_id = self.fake()
        self.run_it(binary_id)
        self.elf.write_bytes(b"data-2")
        self.fake(code=1)
        with self.assertRaises(SystemExit):
            self.run_it(binary_id)
        self.assertFalse(self.manifest().exists())
        self.elf.write_bytes(b"data-1")
        self.run_it(self.fake())  # the first run's outputs are not certified: it launches
        self.assertEqual(self.launches(), 3)

    def test_rerun_after_edit_rewrites_manifest(self):
        binary_id = self.fake()
        self.run_it(binary_id)
        self.elf.write_bytes(b"data-2")
        self.run_it(binary_id)
        self.run_it(binary_id)
        self.assertEqual(self.launches(), 2)

    def test_rerun_reconciles_only_electron_outputs(self):
        self.run_it(self.fake())
        out = self.work / "out"
        # The next CLI launch produces a new Cartesian grid and no other
        # optional files. Outputs from another mode and user data survive.
        grid = out / "electron_deposition_cartesian.csv"
        grid.write_text("old grid")
        stale = ("electron_deposition_cylindrical.csv", "electron_charge_cartesian.csv",
                 "electron_charge_cylindrical.csv", "electron_psf_profile.csv",
                 "electron_psf_parameters.csv", "electron_depth_dose.csv",
                 "electron_interface_transmission.csv", "electron_exposure_histogram.csv",
                 "damage_export.csv")
        for name in stale:
            (out / name).write_text("previous run")
        (out / "ions.csv").write_text("ion data")
        (out / "summary.json").write_text("ion summary")
        (out / "notes.txt").write_text("user notes")
        binary_id = self.fake(post='printf "new grid" > "$4/electron_deposition_cartesian.csv"\n')
        self.run_it(binary_id, reuse=False)
        self.assertEqual(grid.read_text(), "new grid")
        for name in stale:
            self.assertFalse((out / name).exists(), name)
        self.assertEqual((out / "ions.csv").read_text(), "ion data")
        self.assertEqual((out / "summary.json").read_text(), "ion summary")
        self.assertEqual((out / "notes.txt").read_text(), "user notes")
        self.run_it(binary_id)
        self.assertEqual(self.launches(), 2)

    def test_elf_edited_during_run_writes_no_manifest(self):
        # The CLI "reads" data-1, the file becomes data-2 mid-run, the CLI
        # exits 0: the result must not be recorded as a run of data-2.
        binary_id = self.fake(pre=f"printf data-2 > {json.dumps(str(self.elf))}\n")
        with self.assertRaises(SystemExit):
            self.run_it(binary_id)
        self.assertEqual(self.elf.read_bytes(), b"data-2")
        self.assertFalse(self.manifest().exists())
        self.run_it(self.fake())
        self.assertEqual(self.launches(), 2)

    def test_elf_edited_during_run_without_reuse_is_rejected(self):
        self.run_it(self.fake())
        binary_id = self.fake(pre=f"printf data-2 > {json.dumps(str(self.elf))}\n")
        with self.assertRaises(SystemExit):
            self.run_it(binary_id, reuse=False)
        self.assertEqual(self.launches(), 2)
        self.assertEqual(self.elf.read_bytes(), b"data-2")
        self.assertFalse(self.manifest().exists())

    def test_rerun_without_a_new_summary_publishes_nothing(self):
        self.run_it(self.fake())
        binary_id = self.fake(write_summary=False)
        with self.assertRaises(SystemExit):
            self.run_it(binary_id)
        self.assertEqual(self.launches(), 2)
        self.assertFalse(self.manifest().exists())

    def test_manifest_records_the_run(self):
        binary_id = self.fake()
        self.run_it(binary_id)
        m = json.loads(self.manifest().read_text())
        self.assertEqual(m["binary_sha256"], binary_id)
        self.assertEqual(m["data_files"], [{"path": str(self.elf), "sha256": lc.sha256_file(self.elf)}])
        self.assertEqual(m["summary"], bs.SUMMARY)
        self.assertEqual(m["git_describe"], "v1")  # provenance only


if __name__ == "__main__":
    unittest.main()
