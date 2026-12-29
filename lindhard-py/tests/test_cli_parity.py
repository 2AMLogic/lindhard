"""A run matches the `lindhard` command bit for bit for the same seed, at any
thread count."""

import csv
import json
import subprocess
import warnings

import lindhard as lh
import numpy as np
import pytest
from conftest import EXAMPLES

IONS = 100
SEED = 7


def run_cli(cli, example, out, threads=1):
    subprocess.run(
        [str(cli), "run", str(example), "--out", str(out), "--ions", str(IONS),
         "--seed", str(SEED), "--threads", str(threads)],
        check=True, capture_output=True,
    )


def python_run(example, threads=1):
    return lh.Run.from_toml_file(example).run(ions=IONS, seed=SEED, threads=threads)


def strip_run(summary):
    summary = dict(summary)
    summary.pop("run")
    return summary


def read_csv(path):
    with open(path, newline="") as f:
        rows = list(csv.reader(f))
    return rows[0], rows[1:]


def floats(col):
    return np.array([np.nan if x == "" else float(x) for x in col])


def test_files_are_byte_identical(cli, example, tmp_path):
    cli_out, py_out = tmp_path / "cli", tmp_path / "py"
    run_cli(cli, example, cli_out)
    python_run(example).write(py_out)
    names = sorted(p.name for p in cli_out.iterdir())
    assert names == sorted(p.name for p in py_out.iterdir())
    for name in names:
        a, b = (cli_out / name).read_bytes(), (py_out / name).read_bytes()
        if name == "summary.json":
            a, b = (strip_run(json.loads(x)) for x in (a, b))
            # `software.git_describe` is compared too. Two builds of the same
            # commit must agree; a wheel built without git (a manylinux
            # container) reports "unknown", so CI passes one
            # LINDHARD_GIT_DESCRIBE to both builds (lindhard-cli/build.rs).
            assert a["software"] == b["software"], (
                "build provenance differs between the CLI and the wheel; build "
                "both with the same LINDHARD_GIT_DESCRIBE"
            )
        assert a == b, name


def test_arrays_equal_the_csv_values(cli, example, tmp_path):
    run_cli(cli, example, tmp_path)
    res = python_run(example)

    _, rows = read_csv(tmp_path / "depth_profile.csv")
    cols = list(zip(*rows))
    h = res.depth
    assert h.counts.dtype == np.uint64
    assert np.array_equal(h.counts, np.array(cols[2], dtype=np.uint64))
    assert np.array_equal(h.edges[:-1], floats(cols[0]))
    assert np.array_equal(h.edges[1:-1], floats(cols[1])[:-1]) and np.isinf(h.edges[-1])
    assert np.array_equal(h.density, floats(cols[3]), equal_nan=True)

    _, rows = read_csv(tmp_path / "lateral_profile.csv")
    for name, hist in (("y", res.lateral_y), ("z", res.lateral_z), ("radial", res.radial)):
        sel = [r for r in rows if r[0] == name]
        body = sel[:-2]
        assert np.array_equal(hist.counts, np.array([r[3] for r in body], dtype=np.uint64))
        assert np.array_equal(hist.edges[:-1], floats([r[1] for r in body]))
        assert np.array_equal(hist.edges[1:], floats([r[2] for r in body]))
        assert np.array_equal(hist.density, floats([r[4] for r in body]))
        assert (hist.underflow, hist.overflow) == (int(sel[-2][3]), int(sel[-1][3]))

    _, rows = read_csv(tmp_path / "damage_profile.csv")
    cols = list(zip(*rows[:-1]))
    for k, hist in ((2, res.vacancies), (3, res.interstitials), (4, res.replacements)):
        assert np.array_equal(hist.counts, np.array(cols[k], dtype=np.uint64))
        assert np.array_equal(hist.density, floats(cols[k + 3]))
    assert np.array_equal(res.vacancies.edges[:-1], floats(cols[0]))

    _, rows = read_csv(tmp_path / "energy_profile.csv")
    body = list(zip(*rows[:-2]))
    for k, key in ((2, "electronic"), (3, "lattice"), (4, "recoil")):
        hist = res.energy_profile[key]
        assert np.array_equal(hist.energy, floats(body[k]))
        assert np.array_equal(hist.density, floats(body[k + 3]))
        assert np.array_equal(hist.edges[:-1], floats(body[0]))
        assert hist.underflow == float(rows[-2][k])
        assert hist.overflow == float(rows[-1][k])

    _, rows = read_csv(tmp_path / "energy_split_profile.csv")
    body = list(zip(*rows[:-2]))
    for k, key in ((2, "electronic_by_ions"), (3, "electronic_by_recoils"),
                   (4, "lattice_by_ions"), (5, "lattice_by_recoils")):
        hist = res.energy_split[key]
        assert np.array_equal(hist.energy, floats(body[k]))
        assert np.array_equal(hist.density, floats(body[k + 4]))
        assert np.array_equal(hist.edges[:-1], floats(body[0]))
        assert hist.underflow == float(rows[-2][k])
        assert hist.overflow == float(rows[-1][k])

    _, rows = read_csv(tmp_path / "escape_spectra.csv")
    assert res.escapes
    for esc in res.escapes:
        for spec, key in (("energy_ev", "energy"), ("polar_deg", "polar")):
            sel = [r for r in rows if (r[0], r[3], r[4]) == (str(esc["z"]), esc["face"], spec)]
            body = sel[:-2]
            h = esc[key]
            assert np.array_equal(h.counts, np.array([r[7] for r in body], dtype=np.uint64))
            assert np.array_equal(h.edges[:-1], floats([r[5] for r in body]))
            assert np.array_equal(h.density, floats([r[8] for r in body]))


def test_ions_arrays_equal_ions_csv(cli, tmp_path):
    example = EXAMPLES / "ar_1keV_cu.toml"
    run_cli(cli, example, tmp_path)
    ions = python_run(example).ions
    head, rows = read_csv(tmp_path / "ions.csv")
    cols = list(zip(*rows))
    assert np.array_equal(ions["index"], np.array(cols[0], dtype=np.uint64))
    assert [lh.FATE_NAMES[c] for c in ions["fate"]] == list(cols[1])
    assert np.array_equal(ions["position_nm"], np.column_stack([floats(cols[i]) for i in (2, 3, 4)]))
    assert np.array_equal(ions["energy_ev"], floats(cols[5]))
    assert np.array_equal(ions["direction"], np.column_stack([floats(cols[i]) for i in (6, 7, 8)]))
    assert np.array_equal(ions["layer"], np.array(cols[9], dtype=np.uint64))


def test_summary_dict(example):
    res = python_run(example)
    s = res.summary()
    assert s["format"]["name"] == "lindhard-summary"
    assert s["results"]["histories"] == IONS == res.histories
    assert "yields" in s["results"] and "run" in s
    assert json.loads(res.summary_json()) == s


def test_independent_of_thread_count(example):
    one, three = python_run(example, 1), python_run(example, 3)
    assert strip_run(one.summary()) == strip_run(three.summary())
    assert np.array_equal(one.depth.counts, three.depth.counts)
    assert np.array_equal(one.vacancies.counts, three.vacancies.counts)
    assert one.summary()["run"]["threads"] == 1
    assert three.summary()["run"]["threads"] == 3


def test_energy_profiles_sum_to_the_budget(example):
    res = python_run(example)
    b = res.summary()["results"]["energy_budget_ev_per_ion"]
    n = res.histories
    ep = res.energy_profile
    assert set(ep) == {"electronic", "lattice", "recoil"}

    def total(h):
        return h.energy.sum() + h.underflow + h.overflow

    incident = b["incident"] * n
    for key, want in (
        ("electronic", (b["electronic_nonlocal"] + b["electronic_local"]) * n),
        ("lattice", (b["lattice"] + b["rest"]) * n),
        ("recoil", res.summary()["results"]["damage"]["nrt"]["pka_energy_ev"]),
    ):
        assert abs(total(ep[key]) - want) <= 1e-9 * incident, key


def test_side_escape_energy_budget_matches_the_cli(cli, tmp_path):
    narrow = (EXAMPLES / "b_5keV_si_masked.toml").read_text()
    for wide, thin in (("[0.0, 0.0, -500.0]", "[0.0, 0.0, -5.0]"),
                       ("[40.0, 500.0, 500.0]", "[40.0, 5.0, 5.0]"),
                       ("[0.0, -500.0, -500.0]", "[0.0, -5.0, -5.0]"),
                       ("[500.0, 500.0, 500.0]", "[500.0, 5.0, 5.0]")):
        assert wide in narrow
        narrow = narrow.replace(wide, thin)
    example = tmp_path / "narrow.toml"
    example.write_text(narrow)
    run_cli(cli, example, tmp_path / "cli")
    want = json.loads((tmp_path / "cli" / "summary.json").read_text())
    res = python_run(example)
    assert strip_run(res.summary()) == strip_run(want)
    assert strip_run(json.loads(res.summary_json())) == strip_run(want)
    assert res.summary()["results"]["energy_budget_ev_per_ion"]["lateral"] > 0


def test_energy_profiles_independent_of_thread_count(example):
    one, three = python_run(example, 1), python_run(example, 3)
    for key in ("electronic", "lattice", "recoil"):
        assert np.array_equal(one.energy_profile[key].energy, three.energy_profile[key].energy)
    for key in ("electronic_by_ions", "electronic_by_recoils", "lattice_by_ions",
                "lattice_by_recoils"):
        assert np.array_equal(one.energy_split[key].energy, three.energy_split[key].energy)


def test_energy_split_parts_sum_to_the_profiles(example):
    res = python_run(example)
    ep, sp = res.energy_profile, res.energy_split
    assert set(sp) == {"electronic_by_ions", "electronic_by_recoils",
                       "lattice_by_ions", "lattice_by_recoils"}
    incident = res.summary()["results"]["energy_budget_ev_per_ion"]["incident"] * res.histories
    for (ions, recoils), whole in ((("electronic_by_ions", "electronic_by_recoils"), "electronic"),
                                   (("lattice_by_ions", "lattice_by_recoils"), "lattice")):
        a, b, w = sp[ions], sp[recoils], ep[whole]
        parts = a.energy + b.energy
        assert np.all(np.abs(parts - w.energy) <= 1e-9 * incident)
        assert abs(a.underflow + b.underflow - w.underflow) <= 1e-9 * incident
        assert abs(a.overflow + b.overflow - w.overflow) <= 1e-9 * incident


def test_damage_by_element_arrays_equal_the_csv(cli, example, tmp_path):
    run_cli(cli, example, tmp_path)
    res = python_run(example)
    head, rows = read_csv(tmp_path / "damage_by_element_profile.csv")
    by, knock_ons = res.damage_by_element, res.primary_knock_ons
    species = res.summary()["results"]["escapes"]["species"]
    assert list(by) == [s["species"] for s in species]
    body = rows[:-2]
    ncols = (len(head) - 2) // 2

    def column(name):
        j = head.index(name) - 2
        counts = np.array([r[2 + j] for r in body], dtype=np.uint64)
        dens = floats([r[2 + ncols + j] for r in body])
        edge = (int(rows[-2][2 + j]), int(rows[-1][2 + j]))
        return counts, dens, edge

    for s in species:
        entry = by[s["species"]]
        assert (entry["species"], entry["symbol"], entry["z"], entry["beam"]) == (
            s["species"], s["symbol"], s["z"], s["beam"])
        for kind in ("displacements", "vacancies", "interstitials", "replacements"):
            hist = entry[kind]
            if s["beam"]:
                # The beam has no columns: it is never a displaced target atom.
                assert hist.counts.sum() == 0 and hist.underflow == hist.overflow == 0
                continue
            counts, dens, edge = column(f"{kind}_{s['species']}_{s['symbol']}")
            assert np.array_equal(hist.counts, counts), (s["symbol"], kind)
            assert np.array_equal(hist.density, dens), (s["symbol"], kind)
            assert (hist.underflow, hist.overflow) == edge
            assert np.array_equal(hist.edges[:-1], floats([r[0] for r in body]))
            assert np.array_equal(hist.edges[1:], floats([r[1] for r in body]))
    counts, dens, edge = column("primary_knock_ons")
    assert np.array_equal(knock_ons.counts, counts)
    assert np.array_equal(knock_ons.density, dens)
    assert (knock_ons.underflow, knock_ons.overflow) == edge
    # Summed over the elements, the vacancies are the all-element profile,
    # and the knock-ons add up to the summary's count.
    vacancies = res.vacancies.counts.astype(np.int64)
    assert sum(by[s["species"]]["vacancies"].counts.astype(np.int64)
               for s in species if not s["beam"]).tolist() == vacancies.tolist()
    assert knock_ons.counts.sum() + knock_ons.underflow + knock_ons.overflow == (
        res.summary()["results"]["damage"]["nrt"]["pka_count"])


def test_damage_by_element_keeps_beam_and_target_of_the_same_element(cli, tmp_path):
    example = tmp_path / "si_5keV_si.toml"
    example.write_text((EXAMPLES / "b_5keV_si.toml").read_text().replace(
        'ion = "B"', 'ion = "Si"'))
    out = tmp_path / "cli"
    run_cli(cli, example, out)
    by = python_run(example).damage_by_element

    assert list(by) == [0, 1]
    assert (by[0]["symbol"], by[0]["beam"]) == ("Si", True)
    assert (by[1]["symbol"], by[1]["beam"]) == ("Si", False)
    for kind in ("displacements", "vacancies", "interstitials", "replacements"):
        beam = by[0][kind]
        assert beam.counts.sum() == beam.underflow == beam.overflow == 0

    head, rows = read_csv(out / "damage_by_element_profile.csv")
    i = head.index("vacancies_1_Si")
    target = by[1]["vacancies"]
    np.testing.assert_array_equal(target.counts, [int(row[i]) for row in rows[:-2]])
    assert (target.underflow, target.overflow) == (int(rows[-2][i]), int(rows[-1][i]))
    assert target.counts.sum() > 0


def test_per_ion_false_has_no_ions():
    run = lh.Run.from_toml_file(EXAMPLES / "ar_1keV_cu.toml")
    t = run.tally
    t.per_ion = False
    run.tally = t
    assert run.run(ions=20).ions is None


def test_same_seed_reproduces_and_seed_matters():
    run = lh.Run.from_toml_file(EXAMPLES / "ar_1keV_cu.toml")
    a, b = run.run(ions=200, seed=1), run.run(ions=200, seed=1)
    c = run.run(ions=200, seed=2)
    assert np.array_equal(a.depth.counts, b.depth.counts)
    assert not np.array_equal(a.ions["energy_ev"], c.ions["energy_ev"])


# Directory reuse and failure behaviour follows the command's output lifecycle.

REUSE_EXAMPLE = EXAMPLES / "ar_1keV_cu.toml"


def small_run(per_ion):
    run = lh.Run.from_toml_file(REUSE_EXAMPLE)
    t = run.tally
    t.per_ion = per_ion
    run.tally = t
    return run.run(ions=20, seed=SEED)


def test_write_removes_stale_ions_csv_and_keeps_unrelated_files(tmp_path):
    small_run(True).write(tmp_path)
    assert (tmp_path / "ions.csv").is_file()
    (tmp_path / "notes.txt").write_text("mine")
    small_run(False).write(tmp_path)
    assert not (tmp_path / "ions.csv").exists()
    assert (tmp_path / "summary.json").is_file()
    assert (tmp_path / "notes.txt").read_text() == "mine"


def test_write_obstructed_csv_on_fresh_dir_names_path_and_leaves_no_summary(tmp_path):
    (tmp_path / "damage_profile.csv").mkdir()
    with pytest.raises(OSError, match="damage_profile.csv"):
        small_run(True).write(tmp_path)
    assert not (tmp_path / "summary.json").exists()


def test_write_failure_on_reused_dir_leaves_no_old_summary(tmp_path):
    res = small_run(True)
    res.write(tmp_path)
    assert (tmp_path / "summary.json").is_file()
    (tmp_path / "escape_spectra.csv").unlink()
    (tmp_path / "escape_spectra.csv").mkdir()
    with pytest.raises(OSError, match="escape_spectra.csv"):
        res.write(tmp_path)
    assert not (tmp_path / "summary.json").exists()


def test_write_failed_summary_invalidation_changes_no_csv(tmp_path):
    names = ["depth_profile.csv", "lateral_profile.csv", "damage_profile.csv",
             "energy_profile.csv", "energy_split_profile.csv",
             "damage_by_element_profile.csv", "escape_spectra.csv"]
    for n in names:
        (tmp_path / n).write_text("old")
    (tmp_path / "summary.json").mkdir()
    (tmp_path / "summary.json" / "inner").write_text("x")
    with pytest.raises(OSError, match="summary.json"):
        small_run(True).write(tmp_path)
    for n in names:
        assert (tmp_path / n).read_text() == "old", n


def test_stopping_table_cli_parity(cli, stopping_input, tmp_path):
    cli_out, py_out = tmp_path / "cli", tmp_path / "py"
    proc = subprocess.run(
        [cli, "stopping-table", stopping_input, "--out", cli_out],
        check=True, capture_output=True, text=True,
    )
    config = lh.StoppingTable.from_toml_file(stopping_input)
    # Feed the serialized config back to the engine, including relative data paths.
    config = lh.StoppingTable.from_toml(config.to_toml(), base_dir=config.base_dir)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = config.run()
    expected_warnings = [line[len("warning: "):] for line in proc.stderr.splitlines()
                         if line.startswith("warning: ")]
    assert [str(w.message) for w in caught] == expected_warnings
    assert all(w.category is UserWarning for w in caught)

    result.write(py_out)
    assert sorted(p.name for p in py_out.iterdir()) == ["stopping_table.csv", "stopping_table.json"]
    for name in ("stopping_table.csv", "stopping_table.json"):
        assert (py_out / name).read_bytes() == (cli_out / name).read_bytes()

    summary = json.loads((cli_out / "stopping_table.json").read_bytes())
    assert result.summary() == summary
    assert result.stopping_unit == summary["units"]["stopping"]
    assert result.range_unit == summary["units"]["range"]
    headers, csv_rows = read_csv(cli_out / "stopping_table.csv")
    csv_iter = iter(csv_rows)
    assert len(result.tables) == len(summary["tables"])
    for pair, table in zip(result.tables, summary["tables"]):
        assert (pair.ion, pair.target) == (table["ion"]["symbol"], table["target"]["name"])
        rows = table["rows"]
        batch = [next(csv_iter) for _ in rows]
        assert all(row[:2] == [pair.ion, pair.target] for row in batch)
        for i, header in enumerate(headers[2:], start=2):
            name = header.split(" [")[0]
            arr = getattr(pair, name)
            if name == "csda_range" and not summary["range"]["enabled"]:
                assert arr is pair.csda_range_m is None
                assert all(r[name] is None for r in rows) and all(r[i] == "" for r in batch)
                continue
            assert arr.dtype == np.float64 and arr.ndim == 1 and arr.flags.c_contiguous
            assert not arr.flags.writeable and arr is getattr(pair, name)
            np.testing.assert_array_equal(arr, [r[name] for r in rows])
            np.testing.assert_array_equal(arr, [float(r[i]) for r in batch])
        if pair.csda_range_m is not None:
            factor = {"nm": 1e9, "um": 1e6, "mg/cm^2": 1e2 * table["target"]["mass_density_kg_m3"]}
            np.testing.assert_array_equal(pair.csda_range_m * factor[result.range_unit], pair.csda_range)
    assert next(csv_iter, None) is None
