"""Configuration, error handling and GIL release for stopping tables."""

import threading
import time

import lindhard as lh
import pytest
from conftest import EXAMPLES

SINGLE = """
targets = ["Si"]
ions = [{ ion = "B" }]
[energy]
values_ev = [1000.0, 2000.0]
"""


def test_round_trip(stopping_input):
    config = lh.StoppingTable.from_toml_file(stopping_input)
    assert config.base_dir == stopping_input.parent
    text = config.to_toml()
    assert lh.StoppingTable.from_toml(text).to_toml() == text


@pytest.mark.parametrize(("text", "field"), [
    (SINGLE.replace("2000.0", "500.0"), r"energy.values_ev\[1\]"),
    (SINGLE.replace('"Si"', '"Missing"'), r"targets\[0\]"),
    (SINGLE.replace('"B"', '"Missing"'), r"ions\[0\].ion"),
    (SINGLE + "points = 2\n", "energy"),
])
def test_bad_input_writes_nothing(text, field, tmp_path):
    with pytest.raises(lh.InputError, match=field):
        lh.StoppingTable.from_toml(text).run().write(tmp_path)
    assert not list(tmp_path.iterdir())


def test_file_errors(tmp_path):
    path = tmp_path / "bad.toml"
    with pytest.raises(FileNotFoundError, match="bad.toml"):
        lh.StoppingTable.from_toml_file(path)
    path.write_text(SINGLE.replace("values_ev", "enrgies"))
    with pytest.raises(lh.InputError, match="enrgies"):
        lh.StoppingTable.from_toml_file(path)


def test_model_error_retains_pair_and_energy(tmp_path):
    config = lh.StoppingTable.from_toml(SINGLE.replace("1000.0", "1.0") + """
        [physics]
        stopping = "bethe-bloch"
        [range]
        enabled = false
    """)
    with pytest.raises(lh.InputError) as exc:
        config.run().write(tmp_path)
    assert "ions[0]" in str(exc.value) and "energy.values_ev[0]" in str(exc.value)
    assert not list(tmp_path.iterdir())


def test_write_failure_invalidates_summary(tmp_path):
    result = lh.StoppingTable.from_toml(SINGLE + "[range]\nenabled = false").run()
    result.write(tmp_path)
    csv = tmp_path / "stopping_table.csv"
    csv.unlink()
    csv.mkdir()
    with pytest.raises(OSError, match="stopping_table.csv"):
        result.write(tmp_path)
    assert not (tmp_path / "stopping_table.json").exists()


def test_releases_gil():
    config = lh.StoppingTable.from_toml_file(EXAMPLES / "stopping-table" / "b_si.toml")
    results = []
    worker = threading.Thread(target=lambda: results.append(config.run()))
    worker.start()
    ticks = 0
    while worker.is_alive():
        time.sleep(0.001)
        ticks += 1
    worker.join()
    assert len(results[0].tables) == 4
    assert ticks >= 10
