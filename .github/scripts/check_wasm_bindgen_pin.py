#!/usr/bin/env python3
"""Assert the shared installer's wasm-bindgen CLI version equals the crate's `=` pin.

The wasm-bindgen command-line tool refuses a module built by a different
version, and Dependabot bumps only the `=` pin in lindhard-wasm/Cargo.toml —
the WASM_BINDGEN_VERSION in .github/actions/install-wasm-bindgen/action.yml
must be bumped by hand or every WASM build fails 40 s in with an opaque
"rust Wasm file schema version" error (issue #868). That composite action is
the one installer behind the Book (book.yml) and WASM (wasm.yml) jobs (issue
#1007), so these two files are the whole pin. This check turns drift into an
immediate failure naming every value and file, in either direction.

Python standard library only; regex parse, no TOML/YAML dependency.
Run: python3 .github/scripts/check_wasm_bindgen_pin.py
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")

CRATE_TOML = os.path.join(ROOT, "lindhard-wasm", "Cargo.toml")
# Repository-relative: every message names the file as the checkout shows it.
INSTALLER = ".github/actions/install-wasm-bindgen/action.yml"

# A `wasm-bindgen = "=..."` dependency line. Anchored so that the key must
# start the line: `wasm-bindgen-futures = ...` is a different crate and the
# prose comments never carry `= "..."` right after the name.
PIN_RE = re.compile(r'^[ \t]*wasm-bindgen[ \t]*=[ \t]*"([^"]*)"[ \t]*$', re.MULTILINE)
# The env definition in the installer's step, not the `${{ env.WASM_BINDGEN_VERSION }}` /
# `$WASM_BINDGEN_VERSION` uses in run scripts (no colon after the name there).
VERSION_RE = re.compile(r"^[ \t]*WASM_BINDGEN_VERSION:[ \t]*(.*?)[ \t]*$", re.MULTILINE)
SEMVER_RE = re.compile(r"\d+\.\d+\.\d+$")


def parse_crate_pin(text):
    """The pinned release ("0.2.129") from Cargo.toml text, or None.

    Only the exact-pin form `=0.2.<n>` counts: anything else (a range, no
    dependency line, two contradicting pins) is unparseable for this gate's
    purpose and must fail loudly, not silently pass.
    """
    specs = PIN_RE.findall(text)
    if len(set(specs)) != 1:
        return None
    match = re.fullmatch(r"=(\d+\.\d+\.\d+)", specs[0])
    return match.group(1) if match else None


def parse_installer_version(text):
    """The WASM_BINDGEN_VERSION release from the installer text, or None."""
    raws = VERSION_RE.findall(text)
    if len(set(raws)) != 1:
        return None
    raw = raws[0].strip()
    if raw and raw[0] in "\"'":
        end = raw.find(raw[0], 1)
        if end == -1:
            return None
        version = raw[1:end]
    else:
        version = raw.split("#", 1)[0].strip()
    if not SEMVER_RE.fullmatch(version):
        return None
    return version


def check(crate_text, installer_text):
    """Compare the pins; None on agreement, else an error naming both files."""
    crate = parse_crate_pin(crate_text)
    installer = parse_installer_version(installer_text)
    problems = []
    if crate is None:
        problems.append("lindhard-wasm/Cargo.toml: cannot parse the wasm-bindgen `=` pin"
                        "\n  expected exactly one `wasm-bindgen = \"=<major>.<minor>.<patch>\"`"
                        " dependency line")
    if installer is None:
        problems.append(f"{INSTALLER}: cannot parse WASM_BINDGEN_VERSION"
                        "\n  expected exactly one"
                        " `WASM_BINDGEN_VERSION: \"<major>.<minor>.<patch>\"` env value")
    if problems:
        return "\n".join(problems)
    if installer == crate:
        return None
    return "\n".join([
        "wasm-bindgen pin mismatch: the installer's CLI version must equal the crate pin",
        f"  {INSTALLER}: {installer}",
        f"  lindhard-wasm/Cargo.toml: ={crate}",
    ])


def collect(root=ROOT):
    """Read the pinned files from a checkout; (crate text, installer text)."""
    with open(os.path.join(root, "lindhard-wasm", "Cargo.toml")) as f:
        crate_text = f.read()
    with open(os.path.join(root, INSTALLER)) as f:
        return crate_text, f.read()


def main():
    crate_text, installer_text = collect()
    error = check(crate_text, installer_text)
    if error is None:
        print(f"wasm-bindgen pin consistent across {INSTALLER} and"
              f" lindhard-wasm/Cargo.toml: {parse_crate_pin(crate_text)}")
        return 0
    print("::error::" + error.splitlines()[0], file=sys.stderr)
    print(error, file=sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main())
