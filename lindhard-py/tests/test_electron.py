"""Electron runs through ElectronRun: CLI parity, thread invariance,
file-relative data paths, optional tallies and error mapping."""

import csv
import hashlib
import json
import shutil
import subprocess
import sys
import warnings
from pathlib import Path

import lindhard as lh
import numpy as np
import pytest
from conftest import EXAMPLES

HISTORIES = 40
SEED = 11
CARTESIAN = """
[electron.tally.cartesian]
x = { lo_nm = 0.0, hi_nm = 1500.0, bins = 5 }
y = { lo_nm = -500.0, hi_nm = 500.0, bins = 4 }
z = { lo_nm = -500.0, hi_nm = 500.0, bins = 3 }
"""
DOSE = """
[electron.tally.dose]
depth_bins_per_layer = 6
refine_width_nm = 20.0
refine_bins = 3
substrate_depth_nm = 1500.0
transmission = true
"""


def _small_input() -> str:
    """The CLI example on a coarser table grid, with a Cartesian tally added
    (the example has a cylindrical one). Debug builds build tables slowly."""
    text = (EXAMPLES / "electron" / "e_10keV_si.toml").read_text()
    assert "points_per_decade = 8.0" in text
    text = text.replace("points_per_decade = 8.0", "points_per_decade = 3.0")
    return text.replace("[electron.tally.cylindrical]", CARTESIAN + DOSE + "\n[electron.tally.cylindrical]")


@pytest.fixture(scope="module")
def case(tmp_path_factory):
    """A directory holding the input and its optical-ELF data file."""
    d = tmp_path_factory.mktemp("electron")
    shutil.copy(EXAMPLES / "electron" / "synthetic_plasmon_elf.toml", d)
    (d / "e.toml").write_text(_small_input())
    return d / "e.toml"


@pytest.fixture(scope="module")
def cli_out(cli, case, tmp_path_factory):
    out = tmp_path_factory.mktemp("cli")
    subprocess.run(
        [str(cli), "run", str(case), "--out", str(out), "--histories", str(HISTORIES),
         "--seed", str(SEED), "--threads", "1"],
        check=True, capture_output=True,
    )
    return out


@pytest.fixture(scope="module")
def res1(case):
    return lh.ElectronRun.from_toml_file(case).run(histories=HISTORIES, seed=SEED, threads=1)


def read_csv(path):
    with open(path, newline="") as f:
        rows = list(csv.reader(f))
    return rows[0], rows[1:]


def floats(col):
    return np.array([np.nan if x == "" else float(x) for x in col])


def strip_nondeterministic(summary):
    """Drop the measured/thread-dependent parts: the `run` block (threads and
    timings) and the table origin (built or cached)."""
    summary = json.loads(json.dumps(summary))
    summary.pop("run")
    for m in summary["physics"]["materials"]:
        for t in ("elastic_table", "inelastic_table"):
            m[t].pop("source", None)
            m[t].pop("cache", None)
    return summary


def test_summary_matches_cli(cli_out, res1):
    cli = json.loads((cli_out / "electron_summary.json").read_text())
    assert strip_nondeterministic(res1.summary()) == strip_nondeterministic(cli)
    assert res1.summary()["run"]["threads"] == 1


def test_escape_spectra_equal_the_csv(cli_out, res1):
    _, rows = read_csv(cli_out / "electron_escape_spectra.csv")
    sp = res1.escape_spectra
    assert set(sp) == {"front", "back"}
    for face in ("front", "back"):
        for key, spectrum, cls in (
            ("energy", "energy_ev", "all"),
            ("polar_slow", "polar_deg", "slow"),
            ("polar_fast", "polar_deg", "fast"),
        ):
            sel = [r for r in rows if r[:3] == [face, spectrum, cls]]
            h = sp[face][key]
            n = len(h)
            body = list(zip(*sel[:n]))
            assert len(sel) == n + 2
            assert np.array_equal(h.edges[:-1], floats(body[3]))
            assert np.array_equal(h.edges[1:], floats(body[4]))
            assert np.array_equal(h.counts, np.array(body[5], dtype=np.uint64))
            assert np.array_equal(h.density, floats(body[6]))
            assert h.underflow == int(sel[n][5]) and h.overflow == int(sel[n + 1][5])
    assert sp["front"]["energy"].unit == "eV" and sp["front"]["polar_fast"].unit == "deg"


def test_cylindrical_equals_the_csv(cli_out, res1):
    _, rows = read_csv(cli_out / "electron_deposition_cylindrical.csv")
    cols = list(zip(*rows))
    c = res1.cylindrical
    assert c["energy_ev"].shape == (20, 40)
    assert c["r_edges_nm"].shape == (21,) and c["depth_edges_nm"].shape == (41,)
    assert np.array_equal(c["energy_ev"].ravel(), floats(cols[6]))
    assert np.array_equal(c["ev_per_primary_per_nm3"].ravel(), floats(cols[7]))
    assert np.array_equal(c["r_edges_nm"][:-1], floats(cols[2])[::40])
    assert np.array_equal(c["depth_edges_nm"][:-1], floats(cols[4])[:40])
    # The grid plus what fell outside is everything deposited in the layers.
    assert c["outside_ev"] == res1.summary()["results"]["deposition"]["cylindrical"]["outside_ev"]


def test_cartesian_equals_the_csv(cli_out, res1):
    _, rows = read_csv(cli_out / "electron_deposition_cartesian.csv")
    cols = list(zip(*rows))
    c = res1.cartesian
    assert c["energy_ev"].shape == (5, 4, 3)
    assert c["ev_per_primary_per_nm3"].shape == (5, 4, 3)
    # CSV rows run ix, iy, iz with iz fastest: C order.
    assert np.array_equal(c["energy_ev"].ravel(), floats(cols[9]))
    assert np.array_equal(c["ev_per_primary_per_nm3"].ravel(), floats(cols[10]))
    ix = np.array(cols[0], dtype=int).reshape(5, 4, 3)
    assert (ix[:, 0, 0] == np.arange(5)).all()
    assert np.array_equal(c["x_edges_nm"][:-1], floats(cols[3]).reshape(5, 4, 3)[:, 0, 0])
    assert np.array_equal(c["z_edges_nm"][1:], floats(cols[8]).reshape(5, 4, 3)[0, 0, :])


def test_thread_count_does_not_change_results(case, res1):
    four = lh.ElectronRun.from_toml_file(case).run(histories=HISTORIES, seed=SEED, threads=2)
    assert four.summary()["run"]["threads"] == 2
    assert strip_nondeterministic(four.summary()) == strip_nondeterministic(res1.summary())
    assert np.array_equal(four.cylindrical["energy_ev"], res1.cylindrical["energy_ev"])
    assert np.array_equal(four.cartesian["energy_ev"], res1.cartesian["energy_ev"])
    for face in ("front", "back"):
        for key, h in res1.escape_spectra[face].items():
            g = four.escape_spectra[face][key]
            assert np.array_equal(g.counts, h.counts)
            assert np.array_equal(g.density, h.density)


def test_disabled_tallies_are_none(case):
    head = _small_input().split("[electron.tally.cartesian]")[0]
    tail = '[target]\nsubstrate = "Si"\n[run]\nhistories = 5\nseed = 1\n'
    res = lh.ElectronRun.from_toml(head + "\n" + tail, base_dir=case.parent).run(threads=1)
    assert res.cartesian is None and res.cylindrical is None
    files = res.summary()["files"]
    assert files["deposition_cartesian"] is None and files["deposition_cylindrical"] is None
    # The escape spectra are always present.
    assert len(res.escape_spectra["front"]["energy"]) == 100


def test_roundtrip_and_overrides(case):
    run = lh.ElectronRun.from_toml_file(case)
    assert (run.histories, run.seed, run.threads) == (1000, 1, None)
    again = lh.ElectronRun.from_toml(run.to_toml(), base_dir=case.parent)
    assert again.to_toml() == run.to_toml()
    run.histories, run.seed, run.threads = 7, 3, 2
    assert (run.histories, run.seed, run.threads) == (7, 3, 2)
    assert "ElectronRun" in repr(run)


def test_file_relative_data_works_from_another_directory(case, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    run = lh.ElectronRun.from_toml_file(case)
    assert run.base_dir == case.parent
    assert isinstance(run.validate(), list)
    # Without the base directory the relative data file is not found.
    with pytest.raises(lh.InputError, match="synthetic_plasmon_elf"):
        lh.ElectronRun.from_toml(case.read_text()).validate()
    # An explicit base directory works for text input.
    assert isinstance(lh.ElectronRun.from_toml(case.read_text(), base_dir=case.parent).validate(), list)


def test_errors(tmp_path, case):
    with pytest.raises(FileNotFoundError, match="missing.toml"):
        lh.ElectronRun.from_toml_file(tmp_path / "missing.toml")
    with pytest.raises(lh.InputError, match="bogus"):
        lh.ElectronRun.from_toml(case.read_text().replace("[run]", "[run]\nbogus = 1"))
    with pytest.raises(lh.InputError):
        lh.ElectronRun.from_toml("not = = toml")
    bad = lh.ElectronRun.from_toml_file(case)
    with pytest.raises(lh.InputError, match="histories"):
        bad.run(histories=0)
    with pytest.raises(lh.InputError, match="threads"):
        bad.run(histories=1, threads=0)
    # An ion input is not an electron input.
    with pytest.raises(lh.InputError):
        lh.ElectronRun.from_toml_file(next(EXAMPLES.glob("*.toml")))


def test_releases_the_gil(case):
    import threading
    import time

    run = lh.ElectronRun.from_toml_file(case)
    ticks = []
    stop = threading.Event()

    def tick():
        while not stop.is_set():
            ticks.append(time.perf_counter())
            time.sleep(0.01)

    t = threading.Thread(target=tick)
    t.start()
    try:
        run.run(histories=2, threads=1)
    finally:
        stop.set()
        t.join()
    assert len(ticks) > 5


def test_missing_data_file_names_it(case, tmp_path):
    (tmp_path / "e.toml").write_text(case.read_text())
    with pytest.raises(lh.InputError, match="synthetic_plasmon_elf"):
        lh.ElectronRun.from_toml_file(tmp_path / "e.toml").run(histories=1)


def test_dose_tallies_equal_the_cli_outputs(cli_out, res1):
    _, rows = read_csv(cli_out / "electron_depth_dose.csv")
    cols = list(zip(*rows))
    d = res1.depth_dose
    assert np.array_equal(d["x_edges_nm"][:-1], floats(cols[2]))
    assert np.array_equal(d["x_edges_nm"][1:], floats(cols[3]))
    assert np.array_equal(d["energy_ev"], floats(cols[4]))
    assert np.array_equal(d["energy_ev_std_err"], floats(cols[5]))
    assert np.array_equal(d["ev_per_nm"], floats(cols[6]))
    # A semi-infinite substrate has no dose: an empty CSV cell, NaN here.
    assert np.isnan(d["dose_gy_m2"]).all() and np.isnan(floats(cols[8])).all()
    summary = json.loads((cli_out / "electron_summary.json").read_text())
    dose = summary["results"]["dose"]
    assert "depth" not in dose
    (layer,) = res1.layer_dose
    assert layer["dose_gy_m2"] is None
    assert layer["energy_ev"][0] == dose["layers"][0]["energy_ev"]["mean"]
    # The bins and the outside energy sum to the layer's energy.
    assert np.isclose(d["energy_ev"].sum() + d["outside_ev"][0], layer["energy_ev"][0], rtol=1e-12)
    assert summary["files"]["depth_dose"] == "electron_depth_dose.csv"
    # One layer, so no interface to cross.
    assert res1.transmission is None
    assert summary["files"]["interface_transmission"] is None


VOXEL = """
[electron.tally.voxel]
origin_nm = [0.0, -500.0, -500.0]
spacing_nm = [300.0, 500.0, 500.0]
dims = [5, 2, 2]
"""


@pytest.fixture(scope="module")
def voxel_case(case):
    p = case.parent / "e_voxel.toml"
    p.write_text(case.read_text() + VOXEL)
    return p


def same(a, b):
    """Compare two damage-export dicts: arrays bit for bit, nested dicts recursively."""
    assert a.keys() == b.keys()
    for k in a:
        if isinstance(a[k], np.ndarray):
            assert a[k].dtype == b[k].dtype and a[k].shape == b[k].shape, k
            assert a[k].tobytes() == b[k].tobytes(), k
        elif isinstance(a[k], dict):
            same(a[k], b[k])
        else:
            assert a[k] == b[k], k


def test_damage_export_matches_the_cli_file(cli, voxel_case, tmp_path):
    subprocess.run(
        [str(cli), "run", str(voxel_case), "--out", str(tmp_path), "--histories", str(HISTORIES),
         "--seed", str(SEED), "--threads", "1"],
        check=True, capture_output=True,
    )
    assert "damage_export.csv" in json.loads(
        (tmp_path / "electron_summary.json").read_text())["files"].values()
    res = lh.ElectronRun.from_toml_file(voxel_case).run(histories=HISTORIES, seed=SEED, threads=1)
    live = res.damage_export()
    assert live is not None
    back = lh.read_damage_export(tmp_path / "damage_export.csv")
    same(live, back)
    assert back["provenance"]["engine"] == "electron"
    assert back["dims"] == (5, 2, 2)
    # voxels plus outside carry the energy budget's deposited energy
    budget = res.summary()["results"]["budget"]["deposited_ev"]
    total = back["deposited_ev"].sum() + back["outside"]["deposited_ev"]
    assert total == pytest.approx(budget, rel=1e-9)


def test_damage_export_is_thread_invariant_and_optional(voxel_case, res1):
    run = lh.ElectronRun.from_toml_file(voxel_case)
    a = run.run(histories=HISTORIES, seed=SEED, threads=1).damage_export()
    b = run.run(histories=HISTORIES, seed=SEED, threads=4).damage_export()
    same(a, b)
    assert res1.damage_export() is None


ALL_TALLIES = """
[electron.tally.psf]
depth_lo_nm = 0.0
depth_hi_nm = 300.0
r_min_nm = 0.001
r_max_nm = 2000.0
bins = 30
fits = ["double", "triple"]

[electron.tally.exposure]
lambda = 5.0
bins = 8
beam = { model = "rectangle", width_y_nm = 240.0, width_z_nm = 240.0 }
[[electron.tally.exposure.volumes]]
name = "centre"
shape = "box"
half_y_nm = 40.0
half_z_nm = 40.0
depth_lo_nm = 0.0
depth_hi_nm = 100.0
[[electron.tally.exposure.volumes]]
name = "offset"
shape = "cylinder"
radius_nm = 50.0
offset_y_nm = 100.0
depth_lo_nm = 0.0
depth_hi_nm = 50.0
"""

OPTIONAL_FILES = [
    "electron_deposition_cartesian.csv",
    "electron_deposition_cylindrical.csv",
    "electron_charge_cartesian.csv",
    "electron_charge_cylindrical.csv",
    "electron_psf_profile.csv",
    "electron_psf_parameters.csv",
    "electron_depth_dose.csv",
    "electron_interface_transmission.csv",
    "electron_exposure_histogram.csv",
    "damage_export.csv",
]


@pytest.fixture(scope="module")
def full_case(case):
    """Every electron tally at once, on a film over a substrate (so there is an
    interface to cross)."""
    text = case.read_text()
    old = '[target]\nsubstrate = "Si"\n'
    assert old in text
    text = text.replace(old, old + '[[target.layers]]\nmaterial = "Si"\nthickness_nm = 100.0\n')
    p = case.parent / "e_full.toml"
    p.write_text(text + VOXEL + ALL_TALLIES)
    return p


@pytest.fixture(scope="module")
def full_cli(cli, full_case, tmp_path_factory):
    out = tmp_path_factory.mktemp("cli_full")
    subprocess.run(
        [str(cli), "run", str(full_case), "--out", str(out), "--histories", str(HISTORIES),
         "--seed", str(SEED), "--threads", "1"],
        check=True, capture_output=True,
    )
    return out


@pytest.fixture(scope="module", params=[1, 4])
def full_res(request, full_case):
    run = lh.ElectronRun.from_toml_file(full_case)
    return run.run(histories=HISTORIES, seed=SEED, threads=request.param)


def bits(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    assert a.shape == b.shape and a.tobytes() == b.tobytes(), (a, b)


def test_write_matches_the_cli_files(full_cli, full_res, tmp_path):
    out = tmp_path / "new" / "dir"
    full_res.write(out)
    names = sorted(p.name for p in full_cli.iterdir())
    assert sorted(p.name for p in out.iterdir()) == names
    assert set(OPTIONAL_FILES) <= set(names)
    for name in names:
        if name.endswith(".csv"):
            assert (out / name).read_bytes() == (full_cli / name).read_bytes(), name
    mine = json.loads((out / "electron_summary.json").read_text())
    theirs = json.loads((full_cli / "electron_summary.json").read_text())
    assert strip_nondeterministic(mine) == strip_nondeterministic(theirs)


def test_charge_equals_the_csv(full_cli, full_res):
    keys = ["stopped_primary", "stopped_secondary", "created_by_primary",
            "created_by_secondary", "net", "net_per_primary", "net_per_primary_se"]
    for attr, name, shape, edges in (
        ("charge_cartesian", "electron_charge_cartesian.csv", (5, 4, 3), ("x", "y", "z")),
        ("charge_cylindrical", "electron_charge_cylindrical.csv", (20, 40), ("r", "depth")),
    ):
        header, rows = read_csv(full_cli / name)
        cols = dict(zip(header, zip(*rows)))
        c = getattr(full_res, attr)
        for k in keys:
            assert c[k].shape == shape, k
            bits(c[k].ravel(), floats(cols[k]))
        for axis, edge in enumerate(edges):
            index = tuple(slice(None) if i == axis else 0 for i in range(len(shape)))
            for end, sl in (("lo", slice(None, -1)), ("hi", slice(1, None))):
                bits(c[f"{edge}_edges_nm"][sl], floats(cols[f"{edge}_{end}_nm"]).reshape(shape)[index])


def test_psf_equals_the_csv(full_cli, full_res):
    psf = full_res.psf
    header, rows = read_csv(full_cli / "electron_psf_profile.csv")
    cols = dict(zip(header, zip(*rows)))
    bits(psf["r_edges_m"][:-1], floats(cols["r_lo_m"]))
    bits(psf["r_edges_m"][1:], floats(cols["r_hi_m"]))
    for k in ("r_center_m", "area_m2", "energy_ev", "std_err_ev", "density_ev_per_m2",
              "density_std_err_ev_per_m2"):
        bits(psf[k], floats(cols[k]))
    assert "double_gaussian" in psf["fits"]
    models = {h[len("model_"):-len("_ev")] for h in header if h.startswith("model_")}
    assert set(psf["fits"]) == models

    _, prows = read_csv(full_cli / "electron_psf_parameters.csv")
    table = {(m, p): (v, e) for m, p, v, e in prows}
    excluded = psf["std_err_ev"] == 0.0
    assert excluded.any() and not excluded.all()
    for model, f in psf["fits"].items():
        bits(f["model_ev"], floats(cols[f"model_{model}_ev"]))
        r = f["normalized_residual"]
        assert np.array_equal(np.isnan(r), excluded)
        keep = ~excluded
        bits(r[keep], (psf["energy_ev"][keep] - f["model_ev"][keep]) / psf["std_err_ev"][keep])
        for name, pair in f["parameters"].items():
            bits(pair, floats(table[model, name]))
        for name in ("chi2", "dof", "reduced_chi2", "converged", "iterations"):
            bits(float(f[name]), float(table[model, name][0]))


def test_exposure_histogram_equals_the_csv(full_cli, full_res):
    _, rows = read_csv(full_cli / "electron_exposure_histogram.csv")
    hist = full_res.exposure_histogram
    assert [h["volume"] for h in hist] == ["centre", "offset"]
    assert len(rows) == 2 * 9
    for h in hist:
        cols = list(zip(*[r for r in rows if r[0] == h["volume"]]))
        for k, col in (("lo_ev", 2), ("hi_ev", 3), ("count", 4), ("fraction", 5)):
            bits(h[k], floats(cols[col]))


def test_new_accessors_are_none_without_their_tally(case, res1):
    assert res1.psf is None and res1.exposure_histogram is None
    head = _small_input().split("[electron.tally.cartesian]")[0]
    tail = '[target]\nsubstrate = "Si"\n[run]\nhistories = 5\nseed = 1\n'
    res = lh.ElectronRun.from_toml(head + "\n" + tail, base_dir=case.parent).run(threads=1)
    assert res.charge_cartesian is None and res.charge_cylindrical is None
    assert res.psf is None and res.exposure_histogram is None


def test_write_removes_stale_files(case, full_res, tmp_path):
    full_res.write(tmp_path)
    (tmp_path / "unrelated.txt").write_text("keep")
    head = _small_input().split("[electron.tally.cartesian]")[0]
    tail = '[target]\nsubstrate = "Si"\n[run]\nhistories = 5\nseed = 1\n'
    res = lh.ElectronRun.from_toml(head + "\n" + tail, base_dir=case.parent).run(threads=1)
    res.write(tmp_path)
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        "electron_escape_spectra.csv", "electron_summary.json", "electron_tables.csv",
        "unrelated.txt",
    ]


def test_write_to_a_file_path_fails(res1, tmp_path):
    target = tmp_path / "not-a-dir"
    target.write_text("x")
    with pytest.raises(OSError, match="not-a-dir"):
        res1.write(target)
    assert target.read_text() == "x"
    assert not list(tmp_path.rglob("electron_summary.json"))


def origins(res):
    return [m[t]["source"] for m in res.summary()["physics"]["materials"]
            for t in ("elastic_table", "inelastic_table")]


def test_resolver_warnings_precede_table_cache(case, tmp_path, monkeypatch):
    monkeypatch.chdir(case.parent)
    # Both ends of the grid miss part of the energy range.
    text = case.read_text().replace(
        "min_energy_ev = 10.0", "min_energy_ev = 100.0\nmax_energy_ev = 1000.0"
    )
    run = lh.ElectronRun.from_toml(text)
    expected = run.validate()
    assert len(expected) == 2
    with pytest.warns(UserWarning) as caught:
        run.run(histories=1)
    assert [str(w.message) for w in caught] == expected

    cache = tmp_path / "tables"
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        with pytest.raises(UserWarning) as exc:
            run.run(histories=1, table_cache=cache)
    assert str(exc.value) == expected[0]
    assert not cache.exists()


def test_table_cache(case, res1, tmp_path):
    run = lh.ElectronRun.from_toml_file(case)
    cache = tmp_path / "tables"
    kw = dict(histories=HISTORIES, seed=SEED, threads=1, table_cache=cache)
    first, second = run.run(**kw), run.run(**kw)
    assert origins(first) == ["built", "built"]
    assert origins(second) == ["cache", "cache"]
    for res in (first, second):
        assert strip_nondeterministic(res.summary()) == strip_nondeterministic(res1.summary())
        bits(res.cylindrical["energy_ev"], res1.cylindrical["energy_ev"])
        bits(res.cartesian["energy_ev"], res1.cartesian["energy_ev"])
        for face in ("front", "back"):
            for key, h in res1.escape_spectra[face].items():
                bits(res.escape_spectra[face][key].density, h.density)

    # The key names the extension module's bytes, not the interpreter's.
    def sha(path):
        return hashlib.sha256(Path(path).read_bytes()).hexdigest()

    keys = list(cache.glob("*.key.json"))
    assert len(keys) == 2
    for key in keys:
        build = json.loads(key.read_text())["build"]
        assert build["executable_sha256"] == sha(lh._lindhard.__file__)
        assert build["executable_sha256"] != sha(sys.executable)


def test_table_cache_that_is_a_file_fails(case, tmp_path):
    target = tmp_path / "not-a-dir"
    target.write_text("x")
    with pytest.raises(OSError, match="not-a-dir"):
        lh.ElectronRun.from_toml_file(case).run(histories=1, table_cache=target)
    assert target.read_text() == "x"
    assert list(tmp_path.iterdir()) == [target]
