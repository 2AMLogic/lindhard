"""Shared fixtures: the example inputs and the `lindhard` command to compare with."""

import os
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
EXAMPLES = REPO / "examples"


def _target_dir() -> Path:
    env = os.environ.get("CARGO_TARGET_DIR")
    return Path(env) if env else REPO / "target"


@pytest.fixture(scope="session")
def cli() -> Path:
    """Path of the `lindhard` binary: $LINDHARD_BIN, an existing build, or a fresh
    `cargo build -p lindhard-cli`."""
    env = os.environ.get("LINDHARD_BIN")
    if env:
        return Path(env)
    for profile in ("debug", "release"):
        p = _target_dir() / profile / "lindhard"
        if p.exists():
            return p
    if shutil.which("cargo") is None:
        pytest.skip("no lindhard binary and no cargo to build one")
    subprocess.run(
        ["cargo", "build", "-p", "lindhard-cli", "-j", "2"], cwd=REPO, check=True
    )
    return _target_dir() / "debug" / "lindhard"


@pytest.fixture(params=sorted(EXAMPLES.glob("*.toml")), ids=lambda p: p.stem)
def example(request) -> Path:
    return request.param


@pytest.fixture(params=["example", "gas", "user-table"])
def stopping_input(request, tmp_path):
    if request.param == "example":
        return EXAMPLES / "stopping-table" / "b_si.toml"
    if request.param == "gas":
        text = """
            targets = ["air"]
            ions = [{ ion = "B", mass_amu = 11.0 }, { ion = "P" }]
            [materials.air]
            elements = [{ symbol = "N", atom_fraction = 0.79 }, { symbol = "O", atom_fraction = 0.21 }]
            gas = { pressure_pa = 101325.0, temperature_k = 300.0, molar_mass_g_mol = 28.85 }
            [energy]
            start_ev = 100.0
            stop_ev = 400.0
            points = 3
            scale = "linear"
            [units]
            stopping = "MeV/(mg/cm^2)"
            range = "mg/cm^2"
            [range]
            from_ev = 100.0
        """
    else:
        # The table covers one pair. The CLI warns for the other pair.
        (tmp_path / "data.toml").write_text("""
            provenance = "synthetic test values"
            ion_z = 5
            target_z = 14
            energy_ev = [1000.0, 2000.0]
            stopping_ev_1e15_cm2 = [1.5, 2.5]
        """)
        text = """
            targets = ["Si", "Al"]
            ions = [{ ion = "B" }]
            [stopping]
            tables = ["data.toml"]
            [energy]
            values_ev = [1000.0, 1500.0, 2000.0]
            [units]
            stopping = "eV/1e15 atoms/cm^2"
            [range]
            enabled = false
        """
    path = tmp_path / "input.toml"
    path.write_text(text)
    return path
