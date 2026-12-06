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

The version is the `version` under `[workspace.package]`, read with tomllib,
so every valid TOML spelling of the table gives the same answer. Standard
output is the version and nothing else, so a shell can capture it with `$(...)`;
a failed check exits 1 with a `::error::` annotation on standard error.

Python standard library only; tomllib needs Python 3.11 or newer.
"""
import argparse
import io
import os
import sys
import tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
MANIFEST = os.path.join(HERE, "..", "..", "Cargo.toml")


def workspace_version(data):
    """The `version` under `[workspace.package]` in Cargo.toml bytes, or None.

    Invalid TOML raises tomllib.TOMLDecodeError. A missing table, or a
    `version` that is missing or not a non-empty string, gives None.
    """
    try:
        version = tomllib.load(io.BytesIO(data))["workspace"]["package"]["version"]
    except (KeyError, TypeError):
        return None
    return version if isinstance(version, str) and version else None


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Print the workspace version, and fail unless TAG equals it.")
    parser.add_argument("tag", nargs="?", metavar="TAG",
                        help="release tag; must equal v<version> when given")
    parser.add_argument("--manifest", default=MANIFEST,
                        help="Cargo.toml to read (default: the repository's)")
    args = parser.parse_args(argv)
    try:
        with open(args.manifest, "rb") as f:
            data = f.read()
    except OSError as exc:
        print(f"::error::cannot read {args.manifest}: {exc.strerror}", file=sys.stderr)
        return 1
    try:
        version = workspace_version(data)
    except tomllib.TOMLDecodeError as exc:
        print(f"::error::{os.path.basename(args.manifest)} is not valid TOML: {exc}",
              file=sys.stderr)
        return 1
    if version is None:
        print("::error::no version under [workspace.package] in Cargo.toml",
              file=sys.stderr)
        return 1
    if args.tag is not None and args.tag != f"v{version}":
        print(f"::error::tag {args.tag} does not match Cargo.toml version {version}"
              f" (expected v{version})", file=sys.stderr)
        return 1
    print(version)
    return 0


if __name__ == "__main__":
    sys.exit(main())
