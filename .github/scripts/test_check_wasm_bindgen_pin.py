#!/usr/bin/env python3
"""Tests for check_wasm_bindgen_pin.py: the installer/crate wasm-bindgen pin gate.

Standard library only. Run: python3 .github/scripts/test_check_wasm_bindgen_pin.py
"""
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_wasm_bindgen_pin as C  # noqa: E402

INSTALLER = ".github/actions/install-wasm-bindgen/action.yml"


def crate(version):
    return (
        "[dependencies]\n"
        "lindhard = { workspace = true }\n"
        f'wasm-bindgen = "{version}"\n'
    )


def installer(version):
    """The shared installer with WASM_BINDGEN_VERSION set to `version`."""
    return (
        "runs:\n"
        "  using: composite\n"
        "  steps:\n"
        "    - shell: bash\n"
        "      env:\n"
        f'        WASM_BINDGEN_VERSION: "{version}"\n'
        '        WASM_BINDGEN_SHA256: "82d12"\n'
    )


class CheckWasmBindgenPinTests(unittest.TestCase):
    def test_agreement_passes(self):
        self.assertIsNone(C.check(crate("=0.2.129"), installer("0.2.129")))

    def test_crate_ahead_of_installer_names_both_files_and_values(self):
        error = C.check(crate("=0.2.130"), installer("0.2.129"))
        self.assertIn(f"{INSTALLER}: 0.2.129", error)
        self.assertIn("lindhard-wasm/Cargo.toml: =0.2.130", error)

    def test_installer_ahead_of_crate_names_both_files_and_values(self):
        error = C.check(crate("=0.2.129"), installer("0.2.130"))
        self.assertIn(f"{INSTALLER}: 0.2.130", error)
        self.assertIn("lindhard-wasm/Cargo.toml: =0.2.129", error)

    def test_unparsable_crate_fails_loudly(self):
        # Only the `=` form is the pin: any other spec cannot be turned into
        # the exact release the installer must match, so the gate must fail
        # rather than silently pass.
        for spec in ("0.2.129", "^0.2.129", "0.2", "0.2.129-beta.1"):
            with self.subTest(spec=spec):
                error = C.check(crate(spec), installer("0.2.129"))
                self.assertIsNotNone(error, spec)
                self.assertIn("lindhard-wasm/Cargo.toml", error)
        # No dependency line at all.
        error = C.check("[dependencies]\nserde = \"1\"\n",
                        installer("0.2.129"))
        self.assertIn("lindhard-wasm/Cargo.toml", error)

    def test_unparsable_installer_fails_loudly(self):
        bad = {
            "missing line": "      env:\n        WASM_BINDGEN_SHA256: \"82d12\"\n",
            "empty file": "",
            "not semver": "        WASM_BINDGEN_VERSION: \"latest\"\n",
            "two different values":
                "        WASM_BINDGEN_VERSION: \"0.2.129\"\n"
                "        WASM_BINDGEN_VERSION: \"0.2.130\"\n",
        }
        for case, text in bad.items():
            with self.subTest(case=case):
                error = C.check(crate("=0.2.129"), text)
                self.assertIsNotNone(error, case)
                self.assertIn(INSTALLER, error)

    def test_both_unparsable_names_both_files(self):
        error = C.check("[dependencies]\nserde = \"1\"\n", "")
        self.assertIn(INSTALLER, error)
        self.assertIn("lindhard-wasm/Cargo.toml", error)

    def test_references_in_the_run_script_do_not_count_as_the_env_pin(self):
        text = (installer("0.2.129")
                + "      run: |\n"
                + "        tarball=\"wasm-bindgen-$WASM_BINDGEN_VERSION-x86_64-unknown-linux-musl\"\n"
                + "        echo $WASM_BINDGEN_VERSION\n")
        self.assertIsNone(C.check(crate("=0.2.129"), text))

    def test_unquoted_installer_value_is_accepted(self):
        text = "        WASM_BINDGEN_VERSION: 0.2.129\n"
        self.assertIsNone(C.check(crate("=0.2.129"), text))

    def test_installer_rejects_trailing_characters(self):
        for value in ("0.2.130#pin", '"0.2.130"oops', "'0.2.130'#pin"):
            with self.subTest(value=value):
                text = f"WASM_BINDGEN_VERSION: {value}\n"
                error = C.check(crate("=0.2.130"), text)
                self.assertIsNotNone(error)
                self.assertIn(INSTALLER, error)

    def test_installer_accepts_whitespace_separated_comments(self):
        for value in ("0.2.130 # pin", '"0.2.130"  # pin', "'0.2.130'\t# pin"):
            with self.subTest(value=value):
                text = f"WASM_BINDGEN_VERSION: {value}\n"
                self.assertIsNone(C.check(crate("=0.2.130"), text))

    def test_wasm_bindgen_futures_is_not_the_pin(self):
        text = ('[dependencies]\nwasm-bindgen-futures = "0.2.129"\n'
                'wasm-bindgen = "=0.2.129"\n')
        self.assertIsNone(C.check(text, installer("0.2.129")))

    def test_real_tree_is_consistent(self):
        crate_text, installer_text = C.collect()
        self.assertIsNone(C.check(crate_text, installer_text))


if __name__ == "__main__":
    unittest.main()
