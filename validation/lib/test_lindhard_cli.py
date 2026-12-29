#!/usr/bin/env python3
"""Tests of the run-reuse contract in lindhard_cli (`run_dir`, which `run`
uses for the ion problems; validation/README.md, "Resuming a sweep") and of
the file fingerprinting both level-2 runners share (#778). Temporary files and
a mocked subprocess only; standard library only:

    python3 validation/lib/test_lindhard_cli.py
"""

from __future__ import annotations

import hashlib
import json
import os
import sys
import tempfile
import unittest
from contextlib import chdir
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lindhard_cli as lc  # noqa: E402

SUMMARY = {
    "software": {"git_describe": "v0-dirty"},
    "results": {
        "histories": 10,
        "recoils": {"sputtered": 4},
        "primaries": {"stopped_depth_mean_nm": 1.0, "stopped_depth_std_nm": 0.1},
        "yields": {"backscattered_per_ion": 0.1, "sputtered_per_ion": 0.4},
    },
    "physics": {"target": [{"material": {"elements": []}}]},
    "run": {"ions_per_s": 1.0},
}


def problem(tables=()):
    return {
        "id": "p",
        "beam": {"ion": "Ar"},
        "target": {"substrate": "Si"},
        "physics": {},
        "run": {"ions": 10},
        "stopping_tables": list(tables),
    }


class Fixture(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)
        self.exe = self.tmp / "lindhard"
        self.exe.write_bytes(b"build-1")
        self.work = self.tmp / "w"
        self.calls = 0
        self.fail = False
        self.summary = SUMMARY

    def fake(self, argv, **kw):
        self.calls += 1
        if self.fail:
            return mock.Mock(returncode=1, stderr="boom")
        out = Path(argv[argv.index("--out") + 1])
        out.mkdir(parents=True, exist_ok=True)
        (out / "summary.json").write_text(json.dumps(self.summary))
        return mock.Mock(returncode=0, stderr="")

    def go(self, p=None, exe_bytes=None):
        if exe_bytes is not None:
            self.exe.write_bytes(exe_bytes)
        bid = lc.binary_sha256(self.exe)
        with mock.patch.object(lc.subprocess, "run", self.fake):
            return lc.run(p or problem(), self.work, self.exe, binary_id=bid)


class ResumeContract(Fixture):
    def test_identical_reuses_without_launching(self):
        first = self.go()
        resumed = self.go()
        self.assertEqual(first["summary"], SUMMARY)
        self.assertEqual(resumed["summary"], SUMMARY)
        self.assertEqual(self.calls, 1)

    def test_same_describe_different_executable_reruns(self):
        self.go()
        self.go(exe_bytes=b"build-2")  # summary git_describe is unchanged
        self.assertEqual(self.calls, 2)

    def test_changed_input_reruns(self):
        self.go()
        p = problem()
        p["run"]["ions"] = 11
        self.go(p)
        self.assertEqual(self.calls, 2)

    def test_changed_stopping_table_reruns(self):
        t = self.tmp / "t.toml"
        t.write_text("a")
        p = problem([t])
        self.go(p)
        self.go(p)
        self.assertEqual(self.calls, 1)
        t.write_text("b")  # same path, new bytes
        self.go(p)
        self.assertEqual(self.calls, 2)

    def test_missing_stopping_table_is_an_error(self):
        with self.assertRaises(SystemExit), mock.patch.object(lc.subprocess, "run", self.fake):
            lc.run(problem([self.tmp / "nope.toml"]), self.work, self.exe, binary_id="x")
        self.assertEqual(self.calls, 0)

    def test_relative_stopping_table_without_reuse(self):
        self.work.mkdir()
        (self.work / "stop.toml").write_text("input table")
        p = problem(["stop.toml"])

        def launch(argv, **kwargs):
            inp, out = Path(argv[2]), Path(argv[4])
            self.assertEqual(inp.parent, self.work)
            self.assertEqual(inp.read_text(), lc.to_toml(p))
            self.assertEqual((inp.parent / "stop.toml").read_text(), "input table")
            result = self.fake(argv, **kwargs)
            (out / "depth.csv").write_text("generated output")
            return result

        with chdir(self.tmp), mock.patch.object(lc.subprocess, "run", launch):
            result = lc.run(p, self.work, self.exe)
        self.assertEqual(result["ions"], 10)
        self.assertEqual(self.calls, 1)
        self.assertEqual((self.work / "input.toml").read_text(), lc.to_toml(p))
        self.assertEqual((self.work / "out" / "depth.csv").read_text(), "generated output")
        self.assertEqual(list(self.work.glob(".launch-*")), [])
        self.assertEqual(list((self.work / "out").glob(".launch-*")), [])

    def test_rerun_preserves_unowned_outputs_and_referenced_data(self):
        for symlink in (False, True):
            with self.subTest(symlink=symlink):
                self.work = self.tmp / f"run-{symlink}"
                self.work.mkdir()
                out = self.work / "out"
                if symlink:
                    destination = self.tmp / "external-output"
                    destination.mkdir()
                    out.symlink_to(destination, target_is_directory=True)
                else:
                    out.mkdir()
                table = out / "reference.toml"
                table.write_text("input table")
                (out / "notes.txt").write_text("user notes")
                (out / "electron_charge_cartesian.csv").write_text("other mode")
                (out / "electron_summary.json").write_text("other summary")
                (out / "archive").mkdir()
                (out / "archive" / "log.txt").write_text("archived")
                p = problem(["out/reference.toml"])
                calls = self.calls
                self.go(p, exe_bytes=b"build-1")
                # These optional ion files are absent from the next launch.
                stale = ("ions.csv", "energy_split_profile.csv", "voxel_tally.csv",
                         "voxel_tally.vtk", "damage_export.csv")
                for name in stale:
                    (out / name).write_text("previous run")
                self.go(p, exe_bytes=b"build-2")
                self.assertEqual(table.read_text(), "input table")
                self.assertEqual((out / "notes.txt").read_text(), "user notes")
                self.assertEqual((out / "electron_charge_cartesian.csv").read_text(), "other mode")
                self.assertEqual((out / "electron_summary.json").read_text(), "other summary")
                self.assertEqual((out / "archive" / "log.txt").read_text(), "archived")
                for name in stale:
                    self.assertFalse((out / name).exists(), name)
                self.assertEqual(out.is_symlink(), symlink)
                self.go(p)
                self.assertEqual(self.calls, calls + 2)

    def test_failed_output_publication_leaves_no_summary_or_manifest(self):
        self.go()
        out = self.work / "out"
        # A stale reserved filename cannot be unlinked as a file.
        (out / "ions.csv").mkdir()
        with self.assertRaises(OSError):
            self.go(exe_bytes=b"build-2")
        self.assertFalse((out / "summary.json").exists())
        self.assertFalse((self.work / lc.MANIFEST_NAME).exists())
        (out / "ions.csv").rmdir()
        self.go()
        self.go()
        self.assertEqual(self.calls, 3)

    def test_relative_stopping_table_reuse_tracks_the_input_directory(self):
        self.work.mkdir()
        input_table = self.work / "stop.toml"
        input_table.write_text("input table")
        (self.tmp / "stop.toml").write_text("unrelated table in the caller's directory")
        p = problem(["stop.toml"])
        with chdir(self.tmp):
            self.go(p)
            self.go(p)
            self.assertEqual(self.calls, 1)
            input_table.write_text("edited input table")
            self.go(p)
        self.assertEqual(self.calls, 2)

    def test_unreadable_binary_is_an_error(self):
        with self.assertRaises(SystemExit):
            lc.binary_sha256(self.tmp / "absent")

    def test_data_edited_during_run_publishes_nothing(self):
        # lindhard "reads" the table, the file changes while it runs, it exits
        # 0: the result is not reported and not certified as a run of either.
        self.work.mkdir()
        t = self.work / "t.toml"
        t.write_text("a")
        fake = self.fake

        def editing(argv, **kw):
            t.write_text("b")
            return fake(argv, **kw)

        with chdir(self.tmp), mock.patch.object(lc.subprocess, "run", editing), self.assertRaises(SystemExit):
            lc.run(problem(["t.toml"]), self.work, self.exe, binary_id=lc.binary_sha256(self.exe))
        self.assertEqual(self.calls, 1)
        self.assertFalse((self.work / lc.MANIFEST_NAME).exists())

    def test_executable_replaced_during_ion_run_publishes_nothing(self):
        build = lc.SweepBinary(self.exe)
        replacement = self.tmp / "rebuilt"
        replacement.write_bytes(b"build-2")

        def rebuild(argv, **kw):
            result = self.fake(argv, **kw)
            replacement.replace(self.exe)
            return result

        with mock.patch.object(lc.subprocess, "run", rebuild), self.assertRaises(SystemExit):
            lc.run(problem(), self.work, build, binary_id=build.sha256)
        self.assertEqual(self.calls, 1)
        self.assertFalse((self.work / lc.MANIFEST_NAME).exists())

    def test_manifest_records_the_fingerprints_and_the_summary(self):
        t = self.tmp / "t.toml"
        t.write_text("a")
        p = problem([t])
        self.go(p)
        m = json.loads((self.work / lc.MANIFEST_NAME).read_text())
        self.assertEqual(m, {
            "manifest_version": 5,
            "complete": True,
            **lc.fingerprints(lc.to_toml(p), lc.binary_sha256(self.exe), [t]),
            "summary": "summary.json",
            "summary_sha256": lc.sha256_file(self.work / "out" / "summary.json"),
            "git_describe": "v0-dirty",  # provenance only
        })

    def test_missing_malformed_obsolete_manifest_is_a_miss(self):
        self.go()
        m = self.work / lc.MANIFEST_NAME
        good = json.loads(m.read_text())
        n = 1
        for bad in (None, "{not json", "[]", json.dumps({**good, "manifest_version": 1}),
                    json.dumps({**good, "manifest_version": 2}),
                    json.dumps({**good, "manifest_version": 3}),
                    json.dumps({**good, "manifest_version": 4}),
                    json.dumps({**good, "complete": False}),
                    json.dumps({k: v for k, v in good.items() if k != "binary_sha256"})):
            if bad is None:
                m.unlink()
            else:
                m.write_text(bad)
            self.go()
            n += 1
            self.assertEqual(self.calls, n)

    def test_incomplete_or_altered_summary_is_a_miss(self):
        self.go()
        s = self.work / "out" / "summary.json"
        s.write_text(json.dumps({"software": SUMMARY["software"]}))
        self.go()
        self.assertEqual(self.calls, 2)
        s.write_text(s.read_text() + " ")  # bytes differ from the manifest
        self.go()
        self.assertEqual(self.calls, 3)

    def test_failed_rerun_leaves_no_manifest(self):
        self.go()
        self.fail = True
        with self.assertRaises(SystemExit):
            self.go(exe_bytes=b"build-2")
        self.assertFalse((self.work / lc.MANIFEST_NAME).exists())
        self.fail = False
        self.go(exe_bytes=b"build-1")  # old outputs must not be certified
        self.assertEqual(self.calls, 3)

    def test_unreadable_summary_after_run_publishes_nothing(self):
        self.summary = {"software": {}}
        with self.assertRaises(SystemExit):
            self.go()
        self.assertFalse((self.work / lc.MANIFEST_NAME).exists())

    def test_rerun_must_write_its_own_summary(self):
        self.go()
        self.exe.write_bytes(b"build-2")
        with (
            mock.patch.object(lc.subprocess, "run", return_value=mock.Mock(returncode=0)),
            self.assertRaises(SystemExit),
        ):
            lc.run(problem(), self.work, self.exe, binary_id=lc.binary_sha256(self.exe))
        self.assertFalse((self.work / lc.MANIFEST_NAME).exists())

    def test_without_binary_id_always_runs(self):
        with mock.patch.object(lc.subprocess, "run", self.fake):
            lc.run(problem(), self.work, self.exe)
            lc.run(problem(), self.work, self.exe)
        self.assertEqual(self.calls, 2)
        self.assertFalse((self.work / lc.MANIFEST_NAME).exists())


class Sha256File(unittest.TestCase):
    """`sha256_file` is the harness's only file fingerprint: both level-2
    runners hash the oracle inputs they record with it."""

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)

    def test_configured_command_on_path_is_hashed_and_run(self):
        exe = self.tmp / "test-lindhard"
        exe.write_text("#!/bin/sh\necho from-path\n")
        exe.chmod(0o755)
        with mock.patch.dict(os.environ, LINDHARD_BIN=exe.name, PATH=str(self.tmp)):
            binary = lc.lindhard_binary()
            self.assertEqual(lc.binary_sha256(binary), hashlib.sha256(exe.read_bytes()).hexdigest())
            self.assertEqual(lc.version(binary), "from-path")

    def test_it_is_the_sha256_of_the_bytes_whatever_the_size(self):
        # Straddle the 1 MiB read chunk: the digest must not depend on it.
        for n in (0, 1, (1 << 20) - 1, 1 << 20, (1 << 20) + 7):
            with self.subTest(size=n):
                p = self.tmp / f"f{n}"
                data = bytes(range(256)) * (n // 256) + bytes(range(n % 256))
                p.write_bytes(data)
                self.assertEqual(lc.sha256_file(p), hashlib.sha256(data).hexdigest())

    def test_an_unreadable_file_is_an_error_never_a_miss(self):
        # A silent "unknown" hash would put a wrong fingerprint in a committed
        # summary; the harness exits with its own message instead.
        with self.assertRaises(SystemExit):
            lc.sha256_file(self.tmp)  # a directory: open() raises OSError
        with self.assertRaises(SystemExit):
            lc.sha256_file(self.tmp / "absent")


if __name__ == "__main__":
    unittest.main()
