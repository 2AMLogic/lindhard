#!/usr/bin/env python3
"""Tests for workspace_version.py: the tag check both release preflights share,
and the rust-version reader of the MSRV job; and for the site assembler's
reader of the workspace version.

Needs PyYAML (CI installs it); otherwise standard library only.
Run: python3 .github/scripts/test_workspace_version.py
"""
import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile
import tomllib
import unittest
from pathlib import Path
from unittest import mock

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import workspace_version as W  # noqa: E402

WF = os.path.join(HERE, "..", "workflows")
ROOT = os.path.join(HERE, "..", "..")
HELPER = ".github/scripts/workspace_version.py"
SCRIPT = os.path.join(ROOT, HELPER)
TESTS = ".github/scripts/test_workspace_version.py"
WHEELS_CHECK = "v<tag> == [workspace.package] version in Cargo.toml"
ASSEMBLER = os.path.join(ROOT, "validation", "assemble_site.py")

VERSION = "0.0.1"
MISMATCH = ("::error::tag v9.9.9 does not match Cargo.toml version 0.0.1"
            " (expected v0.0.1)")
NO_VERSION = "::error::no version under [workspace.package] in Cargo.toml"
SECTION = f"'## [{VERSION}]' section"

MANIFESTS = {
    "header alone on its line": b'[workspace.package]\nversion = "0.0.1"\n',
    "header with a trailing comment (issue #1011)":
        b'[workspace.package] # shared release metadata\nversion = "0.0.1"\n',
    "indented header and key": b'  [workspace.package]\n    version = "0.0.1"\n',
    "literal string": b"[workspace.package]\nversion = '0.0.1'\n",
    "inline table": b'[workspace]\npackage = { version = "0.0.1" }\n',
    "dotted key": b'[workspace]\npackage.version = "0.0.1"\n',
}
NO_VERSION_MANIFESTS = {
    "no [workspace.package] table": b"[workspace]\nmembers = []\n",
    "table without a version": b'[workspace.package]\nedition = "2021"\n',
    "version only under [package]": b'[package]\nversion = "0.0.1"\n',
    "version is not a string": b"[workspace.package]\nversion = 1\n",
    "version is empty": b'[workspace.package]\nversion = ""\n',
    "workspace is not a table": b"workspace = 1\n",
    "package is not a table": b"[workspace]\npackage = 1\n",
}

RUST_VERSION = "1.89"
NO_RUST_VERSION = "::error::no rust-version under [workspace.package] in Cargo.toml"
# The spellings of the table that the MSRV job's line-based reader used to
# fail on (issue #1054): it needed `[workspace.package]` alone on its line and
# a double-quoted value.
RUST_VERSION_MANIFESTS = {
    "header alone on its line":
        b'[workspace.package]\nversion = "0.0.1"\nrust-version = "1.89"\n',
    "header with a trailing comment":
        b'[workspace.package] # shared release metadata\nversion = "0.0.1"\n'
        b'rust-version = "1.89"\n',
    "literal string":
        b"[workspace.package]\nversion = '0.0.1'\nrust-version = '1.89'\n",
}
NO_RUST_VERSION_MANIFESTS = {
    "table without rust-version": b'[workspace.package]\nversion = "0.0.1"\n',
    "rust-version only under [package]":
        b'[workspace.package]\nversion = "0.0.1"\n'
        b'\n[package]\nrust-version = "1.89"\n',
    "rust-version is not a string": b"[workspace.package]\nrust-version = 1.89\n",
}
INVALID_MANIFESTS = {
    "incomplete value": b"[workspace.package]\nversion =\n",
    "duplicate key":
        b'[workspace.package]\nversion = "0.0.1"\nversion = "0.0.2"\n',
}
LATER_TABLE_VERSION = (
    b"[workspace.package]\nversion = '0.0.1'\n\n[other]\nversion = \"9.9.9\"\n")
SITE_NO_VERSION_MANIFESTS = {
    **NO_VERSION_MANIFESTS,
    "no version in the table, one in a later table":
        b'[workspace.package]\nedition = "2021"\n\n[package]\nversion = "9.9.9"\n',
}

TAG_PUSH = {"EVENT": "push", "REF_TYPE": "tag", "REF_NAME": f"v{VERSION}"}
DRY_RUNS = {
    "pull_request": {"EVENT": "pull_request", "REF_TYPE": "branch",
                     "REF_NAME": "1011/merge"},
    "workflow_dispatch": {"EVENT": "workflow_dispatch", "REF_TYPE": "branch",
                          "REF_NAME": "main"},
}


def load_workflow(name):
    with open(os.path.join(WF, name)) as f:
        return yaml.safe_load(f)


def step(workflow, job, key, value):
    """The step of `job` in workflow `workflow` whose `key` equals `value`."""
    steps = load_workflow(workflow)["jobs"][job]["steps"]
    return next(s for s in steps if s.get(key) == value)


def triggers(doc):
    """A workflow's `on:` mapping, which PyYAML reads under the key True."""
    return doc.get("on", doc.get(True))


def run(*argv, cwd=None, env=None):
    """(return code, stdout, stderr) of a command."""
    proc = subprocess.run(argv, cwd=cwd, env=env, capture_output=True, text=True,
                          check=False)
    return proc.returncode, proc.stdout, proc.stderr


def write(path, content):
    with open(path, "wb") as f:
        f.write(content)


def changelog_with(section):
    """A CHANGELOG.md whose only released section is `section`."""
    return f"# Changelog\n\n## [{section}] - 2026-11-19\n\n- First release.\n"


def run_step(workflow, job, key, value, manifest, env, notes=changelog_with(VERSION)):
    """(return code, logged output, step outputs) of one workflow step.

    The step is the one in `job` whose `key` equals `value`. It runs in a
    scratch checkout holding the helper, the manifest and the changelog, with
    an empty $GITHUB_OUTPUT created up front.
    """
    script = step(workflow, job, key, value)["run"]
    with tempfile.TemporaryDirectory() as tmp:
        os.makedirs(os.path.join(tmp, ".github", "scripts"))
        shutil.copy(SCRIPT, os.path.join(tmp, HELPER))
        write(os.path.join(tmp, "Cargo.toml"), manifest)
        write(os.path.join(tmp, "CHANGELOG.md"), notes.encode())
        output = os.path.join(tmp, "output")
        write(output, b"")
        code, out, err = run("bash", "-e", "-c", script, cwd=tmp,
                             env={**os.environ, "GITHUB_OUTPUT": output, **env})
        with open(output) as f:
            outputs = dict(line.split("=", 1) for line in f.read().splitlines())
    return code, out + err, outputs


def load_module(name, path):
    """The Python module at `path`, which is not on this script's path."""
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


A = load_module("assemble_site", ASSEMBLER)


class WorkspaceVersionTests(unittest.TestCase):
    def test_every_valid_spelling_of_the_table_yields_the_version(self):
        """MANIFESTS are one manifest in six valid TOML spellings.

        Only the first satisfied the line-based reader the CLI release used
        before issue #1011, which needed `[workspace.package]` alone on its
        line and a double-quoted version.
        """
        for case, manifest in MANIFESTS.items():
            with self.subTest(case=case):
                self.assertEqual(W.workspace_version(manifest), VERSION)

    def test_the_workspace_table_decides_not_a_later_table(self):
        manifest = ('[workspace.package]\nversion = "0.0.1"\n'
                    '\n[workspace.dependencies]\n'
                    'lindhard = { path = "lindhard", version = "9.9.9" }\n'
                    '\n[package]\nversion = "9.9.9"\n')
        self.assertEqual(W.workspace_version(manifest.encode()), VERSION)

    def test_no_version_under_workspace_package_is_none(self):
        for case, manifest in NO_VERSION_MANIFESTS.items():
            with self.subTest(case=case):
                self.assertIsNone(W.workspace_version(manifest))

    def test_another_key_of_the_table_is_read_by_name(self):
        manifest = ('[workspace.package] # shared release metadata\n'
                    'version = "0.0.1"\n'
                    "rust-version = '1.89'\n"
                    '\n[workspace.dependencies]\n'
                    'lindhard = { path = "lindhard", version = "9.9.9" }\n'
                    '\n[package]\nversion = "9.9.9"\nrust-version = "9.99"\n')
        data = manifest.encode()
        self.assertEqual(W.workspace_key(data, "version"), VERSION)
        self.assertEqual(W.workspace_key(data, "rust-version"), RUST_VERSION)
        self.assertIsNone(W.workspace_key(data, "edition"))

    def test_no_rust_version_under_workspace_package_is_none(self):
        for case, manifest in NO_RUST_VERSION_MANIFESTS.items():
            with self.subTest(case=case):
                self.assertIsNone(W.workspace_key(manifest, "rust-version"))

    def test_invalid_toml_is_an_error_not_a_missing_version(self):
        duplicate = b'[workspace.package]\nversion = "0.0.1"\nversion = "0.0.2"\n'
        with self.assertRaises(tomllib.TOMLDecodeError):
            W.workspace_version(duplicate)


class CommandLineTests(unittest.TestCase):
    def helper(self, args, manifest=MANIFESTS["header alone on its line"]):
        """(return code, stdout, stderr) of the helper run against a manifest."""
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "Cargo.toml")
            write(path, manifest)
            return run(sys.executable, "-I", SCRIPT, "--manifest", path, *args)

    def test_without_a_tag_it_prints_the_version_for_a_dry_run(self):
        for case, manifest in MANIFESTS.items():
            with self.subTest(case=case):
                self.assertEqual(self.helper((), manifest), (0, VERSION + "\n", ""))

    def test_a_matching_tag_passes(self):
        for case, manifest in MANIFESTS.items():
            with self.subTest(case=case):
                self.assertEqual(self.helper((f"v{VERSION}",), manifest),
                                 (0, VERSION + "\n", ""))

    def test_a_mismatched_tag_fails_and_names_both_values(self):
        for case, manifest in MANIFESTS.items():
            with self.subTest(case=case):
                self.assertEqual(self.helper(("v9.9.9",), manifest),
                                 (1, "", MISMATCH + "\n"))

    def test_an_empty_tag_is_a_mismatch_not_a_dry_run(self):
        code, out, err = self.helper(("",))
        self.assertEqual((code, out), (1, ""))
        self.assertIn("::error::tag  does not match", err)

    def test_a_missing_version_fails_with_the_preflight_message(self):
        for args in ((), (f"v{VERSION}",)):
            with self.subTest(args=args):
                self.assertEqual(self.helper(args, b"[workspace]\nmembers = []\n"),
                                 (1, "", NO_VERSION + "\n"))

    def test_another_key_is_printed_on_every_spelling(self):
        for case, manifest in RUST_VERSION_MANIFESTS.items():
            with self.subTest(case=case):
                self.assertEqual(self.helper(("--key", "rust-version"), manifest),
                                 (0, RUST_VERSION + "\n", ""))

    def test_a_tag_is_compared_with_the_version_only(self):
        manifest = RUST_VERSION_MANIFESTS["literal string"]
        code, out, err = self.helper(("--key", "rust-version", f"v{RUST_VERSION}"),
                                     manifest)
        self.assertEqual((code, out), (2, ""))
        self.assertIn("--key rust-version takes no TAG", err)

    def test_a_missing_rust_version_fails_and_names_the_key(self):
        for case, manifest in NO_RUST_VERSION_MANIFESTS.items():
            with self.subTest(case=case):
                self.assertEqual(self.helper(("--key", "rust-version"), manifest),
                                 (1, "", NO_RUST_VERSION + "\n"))

    def test_an_invalid_manifest_is_reported_as_unparsable(self):
        for case, manifest in INVALID_MANIFESTS.items():
            with self.subTest(case=case):
                code, out, err = self.helper((), manifest)
                self.assertEqual((code, out), (1, ""))
                self.assertTrue(
                    err.startswith("::error::Cargo.toml is not valid TOML"), err)

    def test_an_unreadable_manifest_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            missing = os.path.join(tmp, "Cargo.toml")
            code, out, err = run(sys.executable, "-I", SCRIPT, "--manifest", missing)
        self.assertEqual((code, out), (1, ""))
        self.assertTrue(err.startswith("::error::cannot read"), err)

    def test_the_checked_in_manifest_is_the_default_whatever_the_cwd(self):
        with open(os.path.join(ROOT, "Cargo.toml"), "rb") as f:
            version = W.workspace_version(f.read())
        self.assertTrue(version)
        for args, code in (((), 0), ((f"v{version}",), 0), ((f"v{version}-nope",), 1)):
            with self.subTest(args=args):
                actual_code, out, err = run(sys.executable, "-I", SCRIPT, *args,
                                            cwd=tempfile.gettempdir())
                self.assertEqual(actual_code, code, err)
                self.assertEqual(out, (version + "\n") if code == 0 else "")


class PreflightStepTests(unittest.TestCase):
    """Each preflight's step script, run as the runner does (`bash -e`)."""

    def release(self, manifest, env, notes=changelog_with(VERSION)):
        return run_step("release.yml", "preflight", "id", "check", manifest, env,
                        notes)

    def wheels(self, manifest, tag):
        return run_step("wheels.yml", "preflight", "name", WHEELS_CHECK, manifest,
                        {"GITHUB_REF_NAME": tag})

    def test_release_dry_run_warns_when_the_changelog_section_is_missing(self):
        for event, env in DRY_RUNS.items():
            for case, manifest in MANIFESTS.items():
                with self.subTest(event=event, case=case):
                    code, logged, outputs = self.release(manifest, env,
                                                         changelog_with("Unreleased"))
                    self.assertEqual(code, 0, logged)
                    self.assertEqual(outputs, {"version": VERSION, "dry_run": "true"})
                    self.assertIn(f"::warning::CHANGELOG.md has no {SECTION}", logged)

    def test_release_dry_run_with_the_section_does_not_warn(self):
        for event, env in DRY_RUNS.items():
            with self.subTest(event=event):
                code, logged, outputs = self.release(
                    MANIFESTS["header alone on its line"], env)
                self.assertEqual(code, 0, logged)
                self.assertEqual(outputs, {"version": VERSION, "dry_run": "true"})
                self.assertNotIn("::warning::", logged)

    def test_release_tag_push_fails_when_the_changelog_section_is_missing(self):
        for case, manifest in MANIFESTS.items():
            with self.subTest(case=case):
                code, logged, _ = self.release(manifest, TAG_PUSH,
                                               changelog_with("Unreleased"))
                self.assertEqual(code, 1)
                self.assertIn(f"::error::CHANGELOG.md has no {SECTION}", logged)

    def test_release_tag_push_passes_on_every_manifest_with_a_matching_tag(self):
        for case, manifest in MANIFESTS.items():
            with self.subTest(case=case):
                code, logged, outputs = self.release(manifest, TAG_PUSH)
                self.assertEqual(code, 0, logged)
                self.assertEqual(outputs, {"version": VERSION, "dry_run": "false"})

    def test_release_tag_push_fails_on_a_mismatched_tag(self):
        code, logged, _ = self.release(MANIFESTS["header alone on its line"],
                                       {**TAG_PUSH, "REF_NAME": "v9.9.9"})
        self.assertEqual(code, 1)
        self.assertIn(MISMATCH, logged)

    def test_release_fails_without_a_version_on_a_dry_run_too(self):
        code, logged, _ = self.release(b"[workspace]\nmembers = []\n",
                                       DRY_RUNS["pull_request"])
        self.assertEqual(code, 1)
        self.assertIn(NO_VERSION, logged)

    def test_wheels_tag_check_passes_on_every_manifest(self):
        for case, manifest in MANIFESTS.items():
            with self.subTest(case=case):
                code, logged, _ = self.wheels(manifest, f"v{VERSION}")
                self.assertEqual(code, 0, logged)
                self.assertIn(f"tag v{VERSION} matches version {VERSION}", logged)

    def test_wheels_tag_check_fails_on_a_mismatched_tag(self):
        code, logged, _ = self.wheels(MANIFESTS["header alone on its line"], "v9.9.9")
        self.assertEqual(code, 1)
        self.assertIn(MISMATCH, logged)


class MsrvStepTests(unittest.TestCase):
    """The MSRV job's reader step, run as the runner does (`bash -e`)."""

    def msrv(self, manifest):
        return run_step("ci.yml", "msrv", "id", "msrv", manifest, {})

    def test_the_checked_in_manifest_gives_the_declared_toolchain(self):
        with open(os.path.join(ROOT, "Cargo.toml"), "rb") as f:
            manifest = f.read()
        declared = W.workspace_key(manifest, "rust-version")
        self.assertTrue(declared)
        code, logged, outputs = self.msrv(manifest)
        self.assertEqual(code, 0, logged)
        self.assertEqual(outputs, {"version": declared})

    def test_every_spelling_gives_the_declared_toolchain(self):
        for case, manifest in RUST_VERSION_MANIFESTS.items():
            with self.subTest(case=case):
                code, logged, outputs = self.msrv(manifest)
                self.assertEqual(code, 0, logged)
                self.assertEqual(outputs, {"version": RUST_VERSION})

    def test_a_missing_rust_version_fails_the_step(self):
        for case, manifest in NO_RUST_VERSION_MANIFESTS.items():
            with self.subTest(case=case):
                code, logged, outputs = self.msrv(manifest)
                self.assertEqual(code, 1)
                self.assertIn(NO_RUST_VERSION, logged)
                self.assertEqual(outputs, {})


class SiteAssemblerTests(unittest.TestCase):
    """The site assembler's workspace_version(), the landing page's version.

    It came from a regex that needed `[workspace.package]` alone on its line
    and a double-quoted value, and that took the first `version = "..."`
    after the header, whichever table it was in (issue #1060).
    """

    def site_version(self, manifest):
        """The assembler's workspace_version(), with `manifest` as Cargo.toml."""
        with (
            tempfile.TemporaryDirectory() as tmp,
            mock.patch.object(A, "CARGO_TOML", Path(tmp, "Cargo.toml")),
        ):
            write(A.CARGO_TOML, manifest)
            return A.workspace_version()

    def test_every_valid_spelling_yields_the_version(self):
        for case, manifest in MANIFESTS.items():
            with self.subTest(case=case):
                self.assertEqual(self.site_version(manifest), VERSION)

    def test_a_later_tables_version_is_not_taken_for_the_workspaces(self):
        self.assertEqual(self.site_version(LATER_TABLE_VERSION), VERSION)

    def test_no_version_under_workspace_package_is_an_error(self):
        for case, manifest in SITE_NO_VERSION_MANIFESTS.items():
            with (
                self.subTest(case=case),
                self.assertRaisesRegex(ValueError, r"no \[workspace\.package\] version"),
            ):
                self.site_version(manifest)

    def test_an_invalid_manifest_is_an_error_naming_the_file(self):
        for case, manifest in INVALID_MANIFESTS.items():
            with (
                self.subTest(case=case),
                self.assertRaisesRegex(ValueError, r"^Cargo\.toml is not valid TOML"),
            ):
                self.site_version(manifest)

    def test_the_checked_in_manifest_supplies_the_landing_page_version(self):
        version = A.workspace_version()
        self.assertTrue(version)
        with open(os.path.join(ROOT, "Cargo.toml"), "rb") as f:
            self.assertEqual(version, W.workspace_version(f.read()))


class WorkflowWiringTests(unittest.TestCase):
    def test_both_preflights_call_the_helper_and_keep_no_private_version_reader(self):
        for name in ("release.yml", "wheels.yml"):
            with self.subTest(workflow=name):
                runs = "\n".join(s.get("run", "") for s in
                                 load_workflow(name)["jobs"]["preflight"]["steps"])
                self.assertIn(HELPER, runs)
                self.assertNotIn("awk", runs)
                self.assertNotIn("tomllib", runs)

    def test_pull_request_filters_include_the_helper(self):
        for name in ("release.yml", "wheels.yml"):
            with self.subTest(workflow=name):
                paths = triggers(load_workflow(name))["pull_request"]["paths"]
                self.assertIn(HELPER, paths)

    def test_the_msrv_job_reads_rust_version_through_the_helper(self):
        runs = "\n".join(s.get("run", "") for s in
                         load_workflow("ci.yml")["jobs"]["msrv"]["steps"])
        self.assertIn(f"{HELPER} --key rust-version", runs)
        self.assertNotIn("awk", runs)

    def test_ci_runs_these_tests(self):
        runs = [s.get("run", "") for s in
                load_workflow("ci.yml")["jobs"]["workflow-checks"]["steps"]]
        self.assertIn(f"python3 {TESTS}", runs)


if __name__ == "__main__":
    unittest.main()
