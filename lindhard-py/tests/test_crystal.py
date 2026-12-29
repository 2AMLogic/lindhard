"""`Crystal` and `Run(..., crystal=)`: the classes and the TOML describe the
same `[[crystal]]` runs."""

import json
import re
import runpy
import sys

import lindhard as lh
import pytest
from conftest import EXAMPLES

IONS = 100

TOML = """
[beam]
ion = "B"
energy_ev = 5000.0
tilt_deg = 7.0
azimuth_deg = 22.0

[target]
substrate = "Si"

[[crystal]]
layers = [0]
preset = "Si"
normal = [0, 0, 1]
reference = [0, 1, 0]
wafer_rotation_deg = 15.0
p_max_nm = 0.2
q_max_nm = 0.02
search_length_nm = 0.6

[crystal.thermal]
temperature_k = 300.0
debye_temperature_k = 600.0

[physics]
primary_cutoff_ev = 5.0
recoil_cutoff_ev = 2.0

[physics.energies.Si]
e_d_ev = 15.0

[run]
ions = 100
seed = 1
"""

VALUES = {
    "layers": [0],
    "preset": "Si",
    "normal": [0, 0, 1],
    "reference": [0, 1, 0],
    "wafer_rotation_deg": 15.0,
    "temperature_k": 300.0,
    "debye_temperature_k": 600.0,
    "p_max_nm": 0.2,
    "q_max_nm": 0.02,
    "search_length_nm": 0.6,
}


def crystal(**changes):
    return lh.Crystal(**{**VALUES, **changes})


def build(crystals):
    return lh.Run(
        lh.Beam("B", 5000.0, tilt_deg=7.0, azimuth_deg=22.0),
        lh.Target(substrate="Si"),
        lh.Physics(5.0, 2.0, energies={"Si": {"e_d_ev": 15.0}}),
        ions=IONS,
        seed=1,
        crystal=crystals,
    )


def files(run, out):
    run.run(threads=1).write(out)
    found = {p.name: p.read_bytes() for p in out.iterdir()}
    summary = json.loads(found["summary.json"])
    summary.pop("run")  # wall-clock timings
    found["summary.json"] = summary
    return found


def test_classes_and_toml_give_the_same_run(tmp_path):
    built, parsed = build([crystal()]), lh.Run.from_toml(TOML)
    assert built.to_toml() == parsed.to_toml()
    assert files(built, tmp_path / "a") == files(parsed, tmp_path / "b")


def test_from_toml_fills_the_property_and_it_can_be_reassigned():
    parsed = lh.Run.from_toml(TOML)
    (entry,) = parsed.crystal
    assert {k: getattr(entry, k) for k in VALUES} == VALUES
    other = build(None)
    assert other.crystal == []
    other.crystal = parsed.crystal
    assert other.to_toml() == parsed.to_toml()


def test_optional_keys_default_as_in_toml():
    c = lh.Crystal([0], "Si", [0, 0, 1], [0, 1, 0])
    assert c.wafer_rotation_deg == 0.0
    for k in ("temperature_k", "debye_temperature_k", "p_max_nm", "q_max_nm",
              "search_length_nm"):
        assert getattr(c, k) is None
    text = build([c]).to_toml()
    assert "thermal" not in text and "_nm = " not in text.split("[[crystal]]")[1].split("[run]")[0]


def schema_keys(table):
    """The keys the schema accepts in `table`, from its unknown-key message."""
    text = TOML.replace(f"{table}\n", f"{table}\nbogus = 1\n")
    with pytest.raises(lh.InputError) as err:
        lh.Run.from_toml(text)
    expected = str(err.value).split("unknown field `bogus`, expected", 1)[1]
    return set(re.findall(r"`(\w+)`", expected))


def test_the_class_has_every_schema_key():
    keys = schema_keys("[[crystal]]")
    thermal = schema_keys("[crystal.thermal]")
    assert "layers" in keys and "temperature_k" in thermal
    attributes = {a for a in dir(lh.Crystal) if not a.startswith("_")}
    assert attributes == (keys - {"thermal"}) | thermal
    assert attributes == set(VALUES)


@pytest.mark.parametrize(
    "changes, key, message",
    [
        ({"reference": [0, 0, 1]}, "crystal[0].reference", "plane"),
        ({"layers": [1]}, "crystal[0].layers", "layer 1 does not exist"),
    ],
)
def test_resolver_errors(changes, key, message):
    run = build([crystal(**changes)])
    for call in (run.validate, run.run):
        with pytest.raises(lh.InputError) as err:
            call()
        assert key in str(err.value) and message in str(err.value)


def test_unknown_preset():
    with pytest.raises(lh.InputError) as err:
        build([crystal(preset="Unobtainium")])
    assert "crystal[0].preset" in str(err.value) and "Unobtainium" in str(err.value)


def test_debye_temperature_alone_is_rejected():
    alone = crystal(temperature_k=None)
    with pytest.raises(lh.InputError, match="temperature_k"):
        build([alone])
    run = build([crystal()])
    before = run.to_toml()
    with pytest.raises(lh.InputError, match=r"crystal\[1\]\.thermal\.temperature_k"):
        run.crystal = [crystal(), alone]
    assert run.to_toml() == before


def test_tilt_scan_example(monkeypatch, capsys):
    script = EXAMPLES / "python" / "crystal_tilt_scan.py"
    monkeypatch.setattr(sys, "argv", [str(script), "20"])
    runpy.run_path(str(script), run_name="__main__")
    assert capsys.readouterr().out.count("mean projected range") == 5
