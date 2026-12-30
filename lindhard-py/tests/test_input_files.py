"""The path policy and file errors shared by the `from_toml_file` constructors."""

import shutil
from pathlib import Path

import lindhard as lh
import pytest
from conftest import EXAMPLES

LOADERS = [
    (lh.Run, EXAMPLES / "ar_1keV_cu.toml"),
    (lh.ElectronRun, EXAMPLES / "electron" / "e_10keV_si.toml"),
    (lh.StoppingTable, EXAMPLES / "stopping-table" / "b_si.toml"),
]


@pytest.mark.parametrize(("cls", "example"), LOADERS, ids=lambda v: getattr(v, "__name__", ""))
@pytest.mark.parametrize("name", ["input.toml", "sub/input.toml"])
def test_relative_path_base_dir(cls, example, name, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    Path("sub").mkdir()
    shutil.copy(example, name)
    if cls is lh.StoppingTable:
        expected = (Path.cwd() / name).parent
    else:
        expected = Path(name).parent if "/" in name else None
    assert cls.from_toml_file(name).base_dir == expected


@pytest.mark.parametrize("cls", [c for c, _ in LOADERS], ids=lambda c: c.__name__)
def test_file_errors_name_the_path(cls, tmp_path):
    missing = tmp_path / "missing.toml"
    with pytest.raises(FileNotFoundError) as exc:
        cls.from_toml_file(missing)
    assert str(exc.value).startswith(f"{missing}: ")

    with pytest.raises(OSError) as exc:
        cls.from_toml_file(tmp_path)
    assert not isinstance(exc.value, FileNotFoundError)
    assert str(exc.value).startswith(f"{tmp_path}: ")

    bad = tmp_path / "bad.toml"
    bad.write_text("not = = toml")
    with pytest.raises(lh.InputError) as exc:
        cls.from_toml_file(bad)
    assert str(exc.value).startswith(f"{bad}: invalid input: ")
