#!/usr/bin/env python3
"""Print the workspace version from Cargo.toml, and check a release tag against it.

Both release preflights call this one helper, so they share one tag rule:
.github/workflows/release.yml (the lindhard command, the GitHub Release and
crates.io) and .github/workflows/wheels.yml (the Python wheels on PyPI). Each
used to read the version its own way, and the line-based reader in release.yml
accepted only a `[workspace.package]` header that stood alone on its line: a
trailing comment on that header stopped the command release at "no version"
while the wheel preflight, which parses TOML, accepted the same manifest
(issue #1011).

    python3 .github/scripts/workspace_version.py           prints 0.0.1
    python3 .github/scripts/workspace_version.py v0.0.1    prints 0.0.1, exit 0
    python3 .github/scripts/workspace_version.py v9.9.9    exit 1
    python3 .github/scripts/workspace_version.py --key rust-version
                                                         prints the rust-version

The version is the `version` under `[workspace.package]`, read with tomllib,
so every valid TOML spelling of the table gives the same answer. `--key` reads
another key of that table instead: the MSRV job of .github/workflows/ci.yml
takes the toolchain it tests from `rust-version` this way. That job used to
keep a line-based reader of its own, which failed on two spellings tomllib
accepts, a trailing comment on the header and a single-quoted value (issue
#1054). A tag is compared with the version only, so TAG cannot accompany
another `--key`. Standard output is the value and nothing else, so a shell can
capture it with `$(...)`; a failed check exits 1 with a `::error::` annotation
on standard error.

Python standard library only; tomllib needs Python 3.11 or newer.
"""
import argparse
import io
import os
import sys
import tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
MANIFEST = os.path.join(HERE, "..", "..", "Cargo.toml")


def workspace_key(data, key):
    """The `key` under `[workspace.package]` in Cargo.toml bytes, or None.

    Invalid TOML raises tomllib.TOMLDecodeError. A missing table, or a `key`
    that is missing or not a non-empty string, gives None.
    """
    try:
        value = tomllib.load(io.BytesIO(data))["workspace"]["package"][key]
    except (KeyError, TypeError):
        return None
    return value if isinstance(value, str) and value else None


def workspace_version(data):
    """The `version` under `[workspace.package]` in Cargo.toml bytes, or None."""
    return workspace_key(data, "version")


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Print a key of [workspace.package] in Cargo.toml, the version "
                    "by default, and fail unless TAG equals the version.")
    parser.add_argument("tag", nargs="?", metavar="TAG",
                        help="release tag; must equal v<version> when given")
    parser.add_argument("--manifest", default=MANIFEST,
                        help="Cargo.toml to read (default: the repository's)")
    parser.add_argument("--key", default="version",
                        help="key under [workspace.package] to print "
                             "(default: version)")
    args = parser.parse_args(argv)
    if args.tag is not None and args.key != "version":
        parser.error(f"TAG is compared with the version, "
                     f"so --key {args.key} takes no TAG")
    try:
        with open(args.manifest, "rb") as f:
            data = f.read()
    except OSError as exc:
        print(f"::error::cannot read {args.manifest}: {exc.strerror}", file=sys.stderr)
        return 1
    try:
        value = workspace_key(data, args.key)
    except tomllib.TOMLDecodeError as exc:
        print(f"::error::{os.path.basename(args.manifest)} is not valid TOML: {exc}",
              file=sys.stderr)
        return 1
    if value is None:
        print(f"::error::no {args.key} under [workspace.package] in Cargo.toml",
              file=sys.stderr)
        return 1
    if args.tag is not None and args.tag != f"v{value}":
        print(f"::error::tag {args.tag} does not match Cargo.toml version {value}"
              f" (expected v{value})", file=sys.stderr)
        return 1
    print(value)
    return 0


if __name__ == "__main__":
    sys.exit(main())
