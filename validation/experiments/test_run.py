#!/usr/bin/env python3
"""Negative tests of the level-3 provenance enforcement in run.py
(validation/data/README.md, "Enforced"), and tests of the sputter
sensitivity scenarios in validation/update_docs.py (README, "Sensitivity
scenarios"). Standard library only; run by
validation/run.sh, or directly:

    python3 validation/experiments/test_run.py
"""

from __future__ import annotations

import copy
import importlib.util
import json
import math
import re
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run  # noqa: E402


class IonSummarySnapshot(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.binary = self.root / "lindhard"
        self.lc = run.lindhard_cli
        self.summary = {
            "software": {"git_describe": "build-a"},
            "results": {
                "histories": 10, "recoils": {"sputtered": 4},
                "primaries": {"stopped_depth_mean_nm": 1.0, "stopped_depth_std_nm": 0.1},
                "yields": {"backscattered_per_ion": 0.1, "sputtered_per_ion": 0.4},
                "range": {"depth": None},
            },
            "physics": {
                "target": [{
                    "material": {"name": "Si", "density_g_cm3": 2.33,
                                 "elements": [{"symbol": "Si", "atom_fraction": 1.0, "e_s_ev": 4.7}]},
                    "atom_density_per_cm3": 2.33 * run.AVOGADRO / 28.085,
                }],
                "engine": {**run.SPUTTER_PHYSICS, "primary_surface_binding_ev": 0.0,
                           "electronic_loss": "nonlocal"},
            },
            "run": {"ions_per_s": 1.0, "threads": 1},
        }
        real_run = self.lc.run

        def fake_cli(argv, **kwargs):
            out = Path(argv[argv.index("--out") + 1])
            out.mkdir(parents=True, exist_ok=True)
            (out / "summary.json").write_text(json.dumps(self.summary))
            return mock.Mock(returncode=0)

        def run_then_unlink(problem, workdir, binary, **kwargs):
            result = real_run(problem, workdir, binary, **kwargs)
            # A competing driver starts a rerun immediately after the lock is released.
            (workdir / "out" / "summary.json").unlink()
            return result

        for patch in (mock.patch.object(self.lc, "RUNS", self.root),
                      mock.patch.object(self.lc.subprocess, "run", fake_cli),
                      mock.patch.object(self.lc, "run", run_then_unlink)):
            patch.start()
            self.addCleanup(patch.stop)

    def test_probe_target_uses_its_completed_summary(self):
        self.assertEqual(run.probe_target("Ar", "Si", self.binary), (4.7, 28.085))

    def test_oracle_runner_uses_its_completed_summary(self):
        spec = importlib.util.spec_from_file_location("oracles_run", HERE.parent / "oracles" / "run.py")
        orc = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(orc)
        argv = ["run.py", "--lindhard-only", "--problem", "b_5keV_si", "--timing-factor", "1"]
        with (
            mock.patch.object(orc, "SUMMARIES", self.root / "summaries"),
            mock.patch.object(self.lc, "lindhard_binary", return_value=self.binary),
            mock.patch.object(self.lc, "version", return_value="build-a"),
            mock.patch.object(sys, "argv", argv),
        ):
            self.assertEqual(orc.main(), 0)


class SputterDatasetChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        files = sorted(run.SPUTTER_DATA.glob("*.json"))
        if not files:
            raise unittest.SkipTest("no sputter-yield datasets")
        cls.path = files[0]
        cls.good = json.loads(cls.path.read_text())
        cls.provenance = run.PROVENANCE.read_text()

    def errs(self, d, path=None, provenance=None):
        return run.check_sputter_dataset(path or self.path, d, self.provenance if provenance is None else provenance)

    def mutated(self):
        return copy.deepcopy(self.good)

    def test_valid_dataset_passes(self):
        self.assertEqual(self.errs(self.good), [])

    def test_missing_original_reference(self):
        d = self.mutated()
        del d["original_reference"]
        self.assertIn("`original_reference` missing or empty", self.errs(d))

    def test_zero_yield(self):
        d = self.mutated()
        d["points"][0]["yield"] = 0.0
        self.assertIn("`points[0].yield` must be a positive number", self.errs(d))

    def test_zero_uncertainty(self):
        d = self.mutated()
        d["points"][0]["yield_unc_rel"] = 0.0
        self.assertIn("`points[0].yield_unc_rel` must be a positive number", self.errs(d))

    def test_id_differs_from_file_name(self):
        d = self.mutated()
        d["id"] = d["id"] + "_x"
        self.assertTrue(any("differs from the file name" in e for e in self.errs(d)))

    def test_missing_incidence(self):
        d = self.mutated()
        del d["incidence_deg"]
        self.assertIn("`incidence_deg` missing or not a number", self.errs(d))

    def test_empty_points(self):
        d = self.mutated()
        d["points"] = []
        self.assertIn("`points` missing or empty", self.errs(d))

    def test_no_provenance_row(self):
        provenance = self.provenance.replace(self.good["id"], "")
        self.assertIn(f"no row in docs/data-provenance.md names `{self.good['id']}`", self.errs(self.good, provenance=provenance))

    def test_wrong_kind(self):
        d = self.mutated()
        d["kind"] = "range"
        self.assertTrue(any("`kind`" in e for e in self.errs(d)))


class RangeDatasetRegression(unittest.TestCase):
    def test_ranges_still_pass(self):
        provenance = run.PROVENANCE.read_text()
        for f in sorted(run.DATA.glob("*.json")):
            self.assertEqual(run.check_dataset(f, json.loads(f.read_text()), provenance), [], f.name)


class EnergyGroups(unittest.TestCase):
    def test_groups_merge_within_two_percent(self):
        ds = [(Path("a.json"), {"ion": "Ar", "target": "Cu", "incidence_deg": 0.0, "id": "a",
                                "points": [{"energy_ev": 1000.0, "yield": 2.0}, {"energy_ev": 1015.0, "yield": 3.0},
                                           {"energy_ev": 1100.0, "yield": 2.5}]})]
        g = run.energy_groups(ds)
        self.assertEqual([x["n_points"] for x in g], [2, 1])
        self.assertEqual((g[0]["yield_min"], g[0]["yield_median"], g[0]["yield_max"]), (2.0, 2.5, 3.0))

    def test_targets_are_grouped_separately(self):
        pts = [{"energy_ev": 1000.0, "yield": 2.0}]
        ds = [(Path("a.json"), {"ion": "Ar", "target": "Cu", "incidence_deg": 0.0, "id": "a", "points": pts}),
              (Path("b.json"), {"ion": "Ar", "target": "Au", "incidence_deg": 0.0, "id": "b", "points": pts})]
        g = run.energy_groups(ds)
        self.assertEqual([(x["target"], x["n_points"]) for x in g], [("Au", 1), ("Cu", 1)])

    def test_flagged_point_is_left_out(self):
        ds = [(Path("a.json"), {"ion": "Ar", "target": "Cu", "incidence_deg": 0.0, "id": "a",
                                "points": [{"energy_ev": 1000.0, "yield": 2.0},
                                           {"energy_ev": 1005.0, "yield": 9.0,
                                            "flag": "disagrees_between_compilations"}]})]
        g = run.energy_groups(ds)
        self.assertEqual((len(g), g[0]["n_points"], g[0]["yield_max"]), (1, 1, 2.0))


class SputterProblem(unittest.TestCase):
    def test_matched_problem_sets_e_d_equal_to_e_s(self):
        p = run.sputter_problem("Ar", "Si", 500.0, 0, 20000, 4.63)
        self.assertEqual(p["physics"]["energies"], {"Si": {"e_d_ev": 4.63, "e_b_ev": 0.0, "e_s_ev": 4.63}})
        self.assertNotIn("weak_collisions", p["physics"])
        self.assertEqual(run.sputter_problem("Ar", "Si", 500.0, 3, 20000, 4.63)["physics"]["weak_collisions"], 3)

    def test_probe_leaves_e_s_to_lindhard(self):
        # Si has no default E_d, so the probe sets one; it must not set E_s, which is what it reads back.
        p = run.sputter_problem("Ar", "Si", 1000.0, 0, 10, None)
        self.assertEqual(p["physics"]["energies"], {"Si": {"e_d_ev": run.PROBE_E_D_EV}})
        self.assertTrue(p["id"].endswith("_probe"))


class IonBudget(unittest.TestCase):
    """run.check_ion_budget: invalid budgets fail clearly, before any transport (#403)."""

    def test_valid_budgets_pass(self):
        self.assertIsNone(run.check_ion_budget(1, 1))
        self.assertIsNone(run.check_ion_budget(20000, 2_000_000))

    def test_nonpositive_ions(self):
        self.assertIn("positive", run.check_ion_budget(0, 1000))
        self.assertIn("positive", run.check_ion_budget(-5, 1000))

    def test_max_below_ions(self):
        self.assertIn("at least --ions", run.check_ion_budget(20000, 19999))


class AdaptiveSputterRun(unittest.TestCase):
    """run.adaptive_sputter_run: the rerun rule of #70, bounded and status-reporting (#403).
    Fake results only; no compiled CLI."""

    @staticmethod
    def fake(seq):
        """A run_once returning (yield, se) keyed by the requested ion count, plus the counts it saw."""
        calls = []

        def run_once(n):
            calls.append(n)
            y, se = seq[n]
            return {"sputter_yield": y, "sputter_yield_se": se}

        return run_once, calls

    def test_all_zero_stops_at_the_budget_without_raising(self):
        run_once, calls = self.fake({1000: (0.0, 0.0), 4000: (0.0, 0.0), 8000: (0.0, 0.0)})
        r, n, status = run.adaptive_sputter_run(run_once, 1000, 8000)
        # Finite: ZERO_YIELD_GROWTH per step, clamped to the budget; the loop cannot run away (#403).
        self.assertEqual(calls, [1000, 4000, 8000])
        self.assertEqual((r["sputter_yield"], n, status), (0.0, 8000, "zero_yield"))

    def test_zero_then_positive_converges_normally(self):
        seq = {1000: (0.0, 0.0), 4000: (1.0, 0.01)}  # 1 % <= 3 %: the larger run reaches the target
        run_once, calls = self.fake(seq)
        r, n, status = run.adaptive_sputter_run(run_once, 1000, 100_000)
        self.assertEqual(calls, [1000, 4000])
        self.assertEqual((r["sputter_yield"], n, status), (1.0, 4000, "reached"))

    def test_tiny_positive_yield_never_exceeds_the_budget(self):
        # 5 % relative error at every count: the resize formula always wants more, and the
        # budget caps it (#403). 4 × the ions per resize (5 % / 2.5 %, squared), clamped.
        run_once, calls = self.fake({n: (1e-3, 5e-5) for n in (20_000, 80_000, 100_000)})
        r, n, status = run.adaptive_sputter_run(run_once, 20_000, 100_000)
        self.assertEqual(calls, [20_000, 80_000, 100_000])
        self.assertTrue(all(a < b for a, b in zip(calls, calls[1:])))  # every retry strictly increases n
        self.assertTrue(all(c <= 100_000 for c in calls))  # never above the budget
        self.assertEqual((r["sputter_yield"], n, status), (1e-3, 100_000, "budget_exhausted"))

    def test_ordinary_yield_keeps_todays_sizing_and_reaches(self):
        # 5 % at --ions: the existing formula asks for 4 × 20 000 (to 2.5 %), which reaches it (#70, unchanged).
        seq = {20_000: (1.0, 0.05), 80_000: (1.0, 0.02)}
        run_once, calls = self.fake(seq)
        r, n, status = run.adaptive_sputter_run(run_once, 20_000, 2_000_000)
        self.assertEqual(calls, [20_000, 80_000])
        self.assertEqual((r["sputter_yield"], n, status), (1.0, 80_000, "reached"))

    def test_target_error_on_the_first_run_ends_immediately(self):
        run_once, calls = self.fake({20_000: (1.0, 0.03)})
        r, n, status = run.adaptive_sputter_run(run_once, 20_000, 100_000)
        self.assertEqual(calls, [20_000])  # 3 % is the rerun threshold, <= is reached (as before)
        self.assertEqual((r["sputter_yield"], n, status), (1.0, 20_000, "reached"))


class AllSputterDatasets(unittest.TestCase):
    def test_every_dataset_passes_and_names_its_target(self):
        provenance = run.PROVENANCE.read_text()
        for f in sorted(run.SPUTTER_DATA.glob("*.json")):
            d = json.loads(f.read_text())
            self.assertEqual(run.check_sputter_dataset(f, d, provenance), [], f.name)
            self.assertTrue(f.stem.startswith(f"{d['ion'].lower()}_{d['target'].lower()}_sputter_"), f.name)
            self.assertEqual(d["incidence_deg"], 0.0, f.name)


sys.path.insert(0, str(HERE.parent))
import update_docs  # noqa: E402


def ds(id_, target, points, ion="Ar"):
    """A minimal sputter dataset for the scenario tests."""
    return (Path(f"{id_}.json"), {"id": id_, "ion": ion, "target": target, "incidence_deg": 0.0,
                                  "points": [{"energy_ev": e, "yield": y} for e, y in points]})


class CodeYield(unittest.TestCase):
    """update_docs.code_yield: committed code yields at exact or bracketed energies (#78)."""

    curve = {100.0: 1.0, 1000.0: 100.0}

    def test_exact_energy(self):
        self.assertEqual(update_docs.code_yield(self.curve, 1000.0), (100.0, "exact"))

    def test_interior_log_log(self):
        # log Y = 2 log E - 4 between the two points: Y(200) = 200**2 / 1e4 = 4.
        y, how = update_docs.code_yield(self.curve, 200.0)
        self.assertEqual(how, "interpolated")
        self.assertAlmostEqual(y, 4.0, places=12)

    def test_no_extrapolation_below_or_above(self):
        self.assertEqual(update_docs.code_yield(self.curve, 99.0), (None, "outside the committed run energies"))
        self.assertEqual(update_docs.code_yield(self.curve, 1001.0), (None, "outside the committed run energies"))

    def test_nonpositive_yields(self):
        self.assertEqual(update_docs.code_yield({100.0: 0.0, 1000.0: 1.0}, 100.0), (None, "nonpositive yield"))
        self.assertEqual(update_docs.code_yield({100.0: 0.0, 1000.0: 1.0}, 500.0), (None, "nonpositive yield"))
        self.assertEqual(update_docs.code_yield({100.0: 1.0, 1000.0: -1.0}, 500.0), (None, "nonpositive yield"))


class Scenarios(unittest.TestCase):
    """update_docs.scenario_comparison: filter, then the unchanged energy_groups rule (#78)."""

    def setUp(self):
        # a: 1000 eV (2.0), 1015 eV (4.0); b: 1010 eV (3.0), 2000 eV (5.0).
        # Together: one group {1000, 1010, 1015} (median 3.0) and {2000} (5.0).
        self.data = [ds("a", "Cu", [(1000.0, 2.0), (1015.0, 4.0)]), ds("b", "Cu", [(1010.0, 3.0), (2000.0, 5.0)]),
                     ds("c", "Au", [(1000.0, 9.0)])]
        e3 = float(f"{(1000.0 * 1010.0 * 1015.0) ** (1 / 3):.4g}")
        # Code yields at the baseline group energies (and one further run energy above).
        self.curves = {"lindhard": {e3: 1.5, 2000.0: 2.5, 4000.0: 4.0}, "rustbca": None}
        self.e3 = e3

    def test_baseline_groups(self):
        r = update_docs.scenario_comparison(self.data, "Ar", "Cu", (), self.curves)
        self.assertEqual([(g["energy_ev"], g["n_points"], g["yield_median"]) for g in r["groups"]],
                         [(self.e3, 3, 3.0), (2000.0, 1, 5.0)])
        c = r["codes"]["lindhard"]
        self.assertEqual((c["ratios"], c["missing"], c["interpolated"]), ([0.5, 0.5], [], 0))

    def test_excluding_sole_contributor_removes_group(self):
        r = update_docs.scenario_comparison(self.data, "Ar", "Cu", ("b",), self.curves)
        # Left: {1000, 1015} -> median 3.0, energy sqrt(1000 * 1015); the 2000 eV group is gone.
        e2 = float(f"{(1000.0 * 1015.0) ** 0.5:.4g}")
        self.assertEqual([(g["energy_ev"], g["n_points"], g["yield_median"]) for g in r["groups"]], [(e2, 2, 3.0)])
        self.assertEqual((r["n_groups"], r["n_sets"], r["n_points"]), (1, 1, 2))

    def test_shifted_energy_is_interpolated(self):
        r = update_docs.scenario_comparison(self.data, "Ar", "Cu", ("a",), self.curves)
        # Left: {1010} (3.0) and {2000} (5.0); 1010 eV lies between the runs at e3 and 2000 eV.
        self.assertEqual([(g["energy_ev"], g["yield_median"]) for g in r["groups"]], [(1010.0, 3.0), (2000.0, 5.0)])
        f = math.log(1010.0 / self.e3) / math.log(2000.0 / self.e3)
        y = math.exp(math.log(1.5) + f * math.log(2.5 / 1.5))
        c = r["codes"]["lindhard"]
        self.assertEqual((c["interpolated"], c["missing"]), (1, []))
        self.assertAlmostEqual(c["ratios"][0], y / 3.0, places=12)
        self.assertAlmostEqual(c["ratios"][1], 0.5, places=12)

    def test_shift_below_runs_is_unsupported_not_dropped(self):
        curves = {"lindhard": {1010.0: 1.0, 2000.0: 2.5}, "rustbca": None}
        r = update_docs.scenario_comparison(self.data, "Ar", "Cu", ("b",), curves)
        c = r["codes"]["lindhard"]
        self.assertEqual((len(c["ratios"]), len(c["missing"])), (0, 1))
        self.assertEqual(update_docs.ratio_summary(c, r["n_groups"]), "unavailable (no supported energy)")

    def test_partial_is_marked(self):
        curves = {"lindhard": {2000.0: 2.5, 4000.0: 4.0}, "rustbca": None}
        r = update_docs.scenario_comparison(self.data, "Ar", "Cu", (), curves)
        self.assertEqual(update_docs.ratio_summary(r["codes"]["lindhard"], r["n_groups"]),
                         "0.50 (0.50-0.50), partial: 1 of 2 energies")

    def test_absent_rustbca_and_empty_scenario_are_unavailable(self):
        r = update_docs.scenario_comparison(self.data, "Ar", "Au", ("c",), {"lindhard": {1000.0: 1.0}, "rustbca": None})
        self.assertEqual(r["n_groups"], 0)
        self.assertEqual(update_docs.ratio_summary(r["codes"]["lindhard"], 0), "unavailable (no energies)")
        self.assertEqual(update_docs.ratio_summary(r["codes"]["rustbca"], 0), "unavailable (not run)")

    def test_inputs_not_mutated(self):
        before = copy.deepcopy(self.data)
        update_docs.scenario_comparison(self.data, "Ar", "Cu", ("a",), self.curves)
        self.assertEqual(self.data, before)

    def test_flag_rule_kept(self):
        data = [ds("a", "Cu", [(1000.0, 2.0)]), ds("b", "Cu", [(1005.0, 9.0)])]
        data[1][1]["points"][0]["flag"] = "disagrees_between_compilations"
        r = update_docs.scenario_comparison(data, "Ar", "Cu", (), {"lindhard": {1000.0: 1.0}})
        self.assertEqual([(g["n_points"], g["yield_median"]) for g in r["groups"]], [(1, 2.0)])


class ScenarioTable(unittest.TestCase):
    """update_docs.check_scenarios: unknown, duplicate and wrong-target ids are named (#78)."""

    data = [ds("ar_cu_sputter_x1", "Cu", [(1000.0, 2.0)]), ds("ar_au_sputter_y1", "Au", [(1000.0, 2.0)])]

    def errs(self, **kw):
        s = {"target": "Cu", "exclude": ("ar_cu_sputter_x1",), "caveat": update_docs.CAVEAT_DOC, "reason": "r"}
        s.update(kw)
        return update_docs.check_scenarios([s], self.data)

    def test_valid(self):
        self.assertEqual(self.errs(), [])

    def test_unknown_id(self):
        self.assertTrue(any("unknown dataset id 'ar_cu_sputter_nope'" in e for e in self.errs(exclude=("ar_cu_sputter_nope",))))

    def test_duplicate_id(self):
        self.assertTrue(any("more than once" in e for e in self.errs(exclude=("ar_cu_sputter_x1", "ar_cu_sputter_x1"))))

    def test_wrong_target(self):
        e = self.errs(exclude=("ar_au_sputter_y1",))
        self.assertTrue(any("is an Ar -> Au set, not Cu" in x for x in e), e)

    def test_empty_exclude_and_bad_caveat(self):
        self.assertTrue(any("`exclude` is empty" in e for e in self.errs(exclude=())))
        self.assertTrue(any("`caveat` 'somewhere'" in e for e in self.errs(caveat="somewhere")))
        self.assertTrue(any("which is empty in" in e for e in self.errs(caveat="target_state")))

    def test_duplicate_scenario(self):
        s = {"target": "Cu", "exclude": ("ar_cu_sputter_x1",), "caveat": update_docs.CAVEAT_DOC, "reason": "r"}
        self.assertTrue(any("same target and exclusions" in e for e in update_docs.check_scenarios([s, s], self.data)))

    def test_committed_scenarios_are_valid(self):
        self.assertEqual(update_docs.check_scenarios(update_docs.SENSITIVITY_SCENARIOS, update_docs.load_sputter_sets()), [])


class CommittedBaseline(unittest.TestCase):
    """The no-exclusion scenario reproduces the committed results.json rows and printed means."""

    def test_no_exclusion_reproduces_results(self):
        sp, targets, rb = update_docs.sputter_data()
        if not sp:
            raise unittest.SkipTest("no committed sputter results")
        data = update_docs.load_sputter_sets()
        before = copy.deepcopy(data)
        for t in targets:
            rows = [r for r in sp["rows"] if r["target"] == t]
            curves = {"lindhard": {r["energy_ev"]: r["lindhard_k0"] for r in rows}}
            r = update_docs.scenario_comparison(data, "Ar", t, (), curves)
            self.assertEqual([(g["energy_ev"], g["yield_median"], g["n_points"], g["sets"]) for g in r["groups"]],
                             [(x["energy_ev"], x["yield_median"], x["n_points"], x["sets"]) for x in rows], t)
            got = update_docs.ratio_summary(r["codes"]["lindhard"], r["n_groups"])
            k0 = [x["lindhard_k0_over_median"] for x in rows]
            want = f"{update_docs.gmean(k0):.2f} ({min(k0):.2f}-{max(k0):.2f})"
            self.assertEqual(got, want, t)
        self.assertEqual(data, before)


class Level3SputterRendering(unittest.TestCase):
    """update_docs.level3_sputter with injected records (#403): budget status is visible,
    the error claim is qualified, and legacy records (no status fields) render unchanged."""

    @staticmethod
    def row(**kw):
        r = {"energy_ev": 1000.0, "ion": "Ar", "target": "Cu", "n_points": 1, "sets": ["s"],
             "yield_min": 1.0, "yield_median": 2.0, "yield_max": 3.0,
             "lindhard_k0": 1.0, "lindhard_k0_ions": 20000, "lindhard_k0_se": 0.02,
             "lindhard_k0_in_band": True, "lindhard_k0_over_median": 0.5,
             "lindhard_k3": 0.8, "lindhard_k3_ions": 20000, "lindhard_k3_se": 0.02,
             "lindhard_k3_in_band": True, "lindhard_k3_over_median": 0.4}
        r.update(kw)
        return r

    def render(self, rows, **kw):
        sp = {"ions_per_run": 20000, "max_ions": 2_000_000, "seed": 1, "energy_merge_rel": 0.02,
              "physics": {"primary_cutoff_ev": 2.0, "recoil_cutoff_ev": 1.0},
              "e_s_ev": {"Ar->Cu": 3.49}, "rows": rows}
        sp.update(kw)
        return update_docs.level3_sputter((sp, ["Cu"], {"Cu": None}))

    def test_legacy_row_without_status_claims_the_target_and_no_marker(self):
        text = self.render([self.row()])
        self.assertIn("Statistical errors (Poisson) are at most 2.50 % of the yield.", text)
        self.assertNotIn("[budget_exhausted]", text)
        self.assertNotIn("[zero_yield]", text)
        self.assertNotIn("stopped at the per-run ion budget", text)

    def test_zero_yield_row_is_marked_and_the_claim_is_withdrawn(self):
        zero = self.row(lindhard_k0=0.0, lindhard_k0_se=0.0, lindhard_k0_over_median=0.0,
                        lindhard_k0_in_band=False, lindhard_k0_status="zero_yield",
                        lindhard_k3=0.0, lindhard_k3_se=0.0, lindhard_k3_over_median=0.0,
                        lindhard_k3_in_band=False, lindhard_k3_status="zero_yield")
        text = self.render([zero])
        self.assertEqual(text.count("0.00 (0.00) [zero_yield]"), 2)  # visible in both table cells
        self.assertNotIn("are at most", text)  # the 0/0 must not raise nor produce a false claim
        self.assertIn("No run reached the 2.5 % Poisson target", text)
        self.assertIn("not a precise zero", text)

    def test_budget_exhausted_row_keeps_the_reached_share_and_qualifies_it(self):
        text = self.render([self.row(lindhard_k3_status="budget_exhausted")])
        self.assertIn("[budget_exhausted]", text)
        # The share covers every positive run, reached or not (0.02/0.8 here); the marker and the
        # qualification below say which runs fell short of the target.
        self.assertIn("are at most 2.50 %", text)
        self.assertIn("stopped at the per-run ion budget", text)
        self.assertIn("not a precise zero", text)

    def test_zero_rows_are_excluded_from_the_error_share(self):
        zero0 = self.row(lindhard_k0=0.0, lindhard_k0_se=0.0, lindhard_k0_over_median=0.0,
                         lindhard_k0_in_band=False, lindhard_k0_status="zero_yield")
        good = self.row(lindhard_k3_status="reached")
        text = self.render([zero0, good])
        self.assertIn("are at most 2.50 %", text)  # 0.02/0.8 of the reached run, not 0/0 of the zero one

    def test_unmet_rows_qualify_the_up_to_clause(self):
        text = self.render([self.row(lindhard_k0_ions=2_000_000, lindhard_k3_ions=2_000_000,
                                     lindhard_k3_status="budget_exhausted")])
        self.assertIn("(up to 2000000 where the Poisson error would exceed 3 %); rows marked "
                      "[budget_exhausted] or [zero_yield] stopped at the per-run ion budget without "
                      "reaching the 2.5 % target", text)


class TuningPilot(unittest.TestCase):
    """The opt-in E_s tuning fit (#80): split, objective, selection, isolation of the holdout.
    Synthetic observations only; nothing here is a fitted coefficient."""

    def sets(self, n=6, target="Cu"):
        return [ds(f"s{i}", target, [(1000.0 * (i + 1), 1.0 + i), (1010.0 * (i + 1), 1.1 + i)]) for i in range(n)]

    def test_split_is_by_set_deterministic_and_value_blind(self):
        a = self.sets()
        s = run.tuning_split(a)["Cu"]
        self.assertEqual(len(s["holdout"]), 2)  # round(6 / 3)
        self.assertEqual(sorted(s["train"] + s["holdout"]), [f"s{i}" for i in range(6)])
        self.assertFalse(set(s["train"]) & set(s["holdout"]))
        b = copy.deepcopy(a)
        for _, d in b:
            for p in d["points"]:
                p["yield"] *= 7.0
        self.assertEqual(run.tuning_split(b)["Cu"], s)
        self.assertEqual(run.tuning_split(list(reversed(a)))["Cu"], s)

    def test_split_holds_out_at_least_one_and_skips_single_set_targets(self):
        self.assertEqual(len(run.tuning_split(self.sets(2))["Cu"]["holdout"]), 1)
        self.assertNotIn("Cu", run.tuning_split(self.sets(1)))
        other_ion = [ds(f"k{i}", "Cu", [(1000.0, 1.0)], ion="Kr") for i in range(4)]
        self.assertEqual(run.tuning_split(other_ion), {})

    def test_observations_group_by_two_percent_and_do_not_mutate(self):
        a = self.sets(1)
        before = copy.deepcopy(a)
        obs = run.tuning_observations(a, ["s0"])
        self.assertEqual(a, before)
        self.assertEqual([o["run_energy_ev"] for o in obs], [1005.0, 1005.0])  # geometric mean, 4 digits
        self.assertEqual(run.tuning_observations(a, []), [])

    def test_objective(self):
        obs = [{"run_energy_ev": 1.0, "yield": 2.0, "set": "a"}, {"run_energy_ev": 2.0, "yield": 1.0, "set": "a"}]
        self.assertAlmostEqual(run.tuning_loss(obs, {1.0: 2.0 * math.e, 2.0: 1.0}), 0.5, places=12)

    def sims(self, grid, scale):
        # A yield inversely proportional to the factor, `scale` times the measurement at factor 1.
        return {f: {1000.0: scale / f, 2000.0: 2.0 * scale / f} for f in grid}

    def test_selection_minimises_and_breaks_ties_toward_one(self):
        grid = (0.5, 1.0, 2.0)
        obs = [{"run_energy_ev": 1000.0, "yield": 1.0, "set": "a"}, {"run_energy_ev": 2000.0, "yield": 2.0, "set": "b"}]
        self.assertEqual(run.select_factor(grid, obs, self.sims(grid, 0.5))[0], 0.5)
        f, losses = run.select_factor(grid, obs, self.sims(grid, 1.0))
        self.assertEqual((f, losses[1]), (1.0, 0.0))
        flat = {g: {1000.0: 1.0, 2000.0: 2.0} for g in grid}
        self.assertEqual(run.select_factor(grid, obs, flat)[0], 1.0)

    def test_holdout_cannot_affect_selection(self):
        a = self.sets()
        s = run.tuning_split(a)["Cu"]
        train = run.tuning_observations(a, s["train"])
        grid = run.TUNING_GRID
        sims = {f: {o["run_energy_ev"]: 0.6 * o["yield"] / f for o in train} for f in grid}
        chosen = run.select_factor(grid, train, sims)
        b = copy.deepcopy(a)
        for _, d in b:
            if d["id"] in s["holdout"]:
                for p in d["points"]:
                    p["yield"] *= 100.0
        self.assertEqual(run.tuning_split(b)["Cu"], s)
        self.assertEqual(run.select_factor(grid, run.tuning_observations(b, s["train"]), sims), chosen)
        self.assertEqual(chosen[0], 0.6)

    def test_bootstrap_is_seeded(self):
        grid = run.TUNING_GRID
        obs = [{"run_energy_ev": 1000.0, "yield": y, "set": f"s{i}"} for i, y in enumerate((1.0, 1.5, 2.0, 0.8))]
        sims = {f: {1000.0: 1.0 / f} for f in grid}
        a = run.bootstrap_factor(grid, obs, sims, 200, 1)
        self.assertEqual(a, run.bootstrap_factor(grid, obs, sims, 200, 1))
        self.assertTrue(a["p16"] <= a["p50"] <= a["p84"])

    def test_tuned_problem_scales_only_e_s(self):
        p = run.tuned_problem("Cu", 1000.0, 5000, 3.49, 0.5)
        self.assertEqual(p["physics"]["energies"], {"Cu": {"e_d_ev": 3.49, "e_b_ev": 0.0, "e_s_ev": 3.49 * 0.5}})
        self.assertEqual(p["physics"], {**run.sputter_problem("Ar", "Cu", 1000.0, 0, 5000, 3.49)["physics"],
                                        "energies": p["physics"]["energies"]})
        self.assertNotEqual(p["id"], run.tuned_problem("Cu", 1000.0, 5000, 3.49, 0.55)["id"])

    def test_shipped_factors_match_the_committed_fit_record(self):
        import re
        rec = json.loads(run.TUNING_RESULTS.read_text())
        src = (run.lindhard_cli.REPO / "lindhard/src/input/schema.rs").read_text()
        block = src[src.index("pub const ES_SPUTTER_AR_V1"):]
        shipped = {m[0]: float(m[1]) for m in re.findall(r'\("([A-Z][a-z]?)", ([0-9.]+)\)', block[: block.index("provenance")])}
        self.assertEqual(shipped, {t: v["factor"] for t, v in rec["targets"].items()})

    def test_grid_is_bounded_and_contains_one(self):
        self.assertIn(1.0, run.TUNING_GRID)
        self.assertEqual((min(run.TUNING_GRID), max(run.TUNING_GRID)), (0.3, 1.2))


class BackscatterDatasetChecks(unittest.TestCase):
    """The provenance enforcement of validation/experiments/backscatter.py (#148)."""

    @classmethod
    def setUpClass(cls):
        import backscatter

        cls.b = backscatter
        files = sorted(backscatter.DATA.glob("eta_*.json"))
        if not files:
            raise unittest.SkipTest("no backscatter datasets")
        cls.path = files[0]
        cls.good = json.loads(cls.path.read_text())
        cls.provenance = backscatter.PROVENANCE.read_text()

    def errs(self, d, provenance=None):
        return self.b.check_dataset(self.path, d, self.provenance if provenance is None else provenance)

    def test_every_dataset_passes(self):
        for f in sorted(self.b.DATA.glob("eta_*.json")):
            self.assertEqual(self.b.check_dataset(f, json.loads(f.read_text()), self.provenance), [], f.name)

    def test_failures_are_caught(self):
        cases = [
            (lambda d: d.update(kind="sputter_yield"), '`kind` must be "backscatter_coefficient"'),
            (lambda d: d.pop("original_reference"), "`original_reference` missing or empty"),
            (lambda d: d.pop("compilation_set"), "`compilation_set` missing or empty"),
            (lambda d: d.update(id="other"), f"`id` 'other' differs from the file name {self.path.stem!r}"),
            (lambda d: d.update(original_doi=None, url=""), "needs an `original_doi` or a `url` for the source that was read"),
            (lambda d: d.pop("incidence_deg"), "`incidence_deg` must be a number (normal incidence = 0)"),
            (lambda d: d.update(points=[]), "`points` missing or empty"),
            (lambda d: d["points"][0].update(eta=1.2), "points[0].eta must be a number in (0, 1)"),
            (lambda d: d["points"][0].update(eta_unc_abs=0.0), "points[0].eta_unc_abs must be a positive number"),
            (lambda d: d["points"][0].update(energy_ev=-1.0), "points[0].energy_ev must be a positive number"),
        ]
        for mutate, msg in cases:
            d = copy.deepcopy(self.good)
            mutate(d)
            self.assertIn(msg, self.errs(d), msg)
        self.assertIn(f"no row in docs/data-provenance.md names `{self.good['id']}`", self.errs(self.good, provenance=""))


class BackscatterGroups(unittest.TestCase):
    def setUp(self):
        import backscatter

        self.b = backscatter

    def ds(self, id_, target, energies_etas, incidence=0.0):
        return {"id": id_, "target": target, "incidence_deg": incidence,
                "points": [{"energy_ev": e, "eta": v} for e, v in energies_etas]}

    def test_nearest_point_within_two_percent_one_per_set(self):
        data = [
            self.ds("a", "Al", [(9900.0, 0.15), (10100.0, 0.16)]),
            self.ds("b", "Al", [(10150.0, 0.17)]),
            self.ds("c", "Al", [(10300.0, 0.30)]),  # 3 %: outside
            self.ds("d", "Cu", [(10000.0, 0.30)]),  # other target
            self.ds("e", "Al", [(10000.0, 0.40)], incidence=45.0),  # not normal incidence
        ]
        g = self.b.measured_group(data, "Al", 10.0)
        self.assertEqual(g["sets"], 2)
        self.assertEqual([m["eta"] for m in g["members"]], [0.15, 0.17])
        self.assertAlmostEqual(g["median"], 0.16)
        self.assertEqual((g["min"], g["max"]), (0.15, 0.17))

    def test_reuse_needs_the_same_executable_input_and_data(self):
        # A run is reused through the contract of validation/lib/lindhard_cli.py
        # (validation/README.md, "Resuming a sweep"): the executable is
        # identified by the SHA-256 of its bytes, never by the git description
        # its summary names (#1046).
        import tempfile
        import lindhard_cli

        with tempfile.TemporaryDirectory() as tmp:
            elf = Path(tmp) / "elf.dat"
            elf.write_text("1 2\n")
            text = f"optical_elf = {json.dumps(str(elf))}\nx = 1\n"
            other = f"optical_elf = {json.dumps(str(elf))}\nx = 2\n"
            w = Path(tmp) / "Al_10keV_both"
            binary = Path(tmp) / "lindhard"
            binary.write_bytes(b"build-a")
            summary = w / "out" / self.b.SUMMARY
            summary_text = json.dumps({
                "software": {"git_describe": "abc1234"},
                "results": {"histories": 100, "yields": {"backscatter_eta": 0.2, "secondary_delta": 0.0},
                            "front": {"fast": {"count": 1}}, "budget": {"relative_imbalance": 0.0}},
                "physics": {"transport": {"layers": [{"elastic_model": "m"}]}},
                "run": {"table_build_s": 0.0},
            })
            launches = []

            def launch(inp, out):
                launches.append(1)
                out.mkdir(parents=True, exist_ok=True)
                (out / self.b.SUMMARY).write_text(summary_text)

            def reused(t=text):
                binary_id = lindhard_cli.binary_sha256(binary)
                return lindhard_cli.run_dir(w, t, launch, self.b.SUMMARY, self.b.read_summary, w.name,
                                            binary_id=binary_id, data_files=[elf])[1]

            self.assertFalse(reused())  # nothing there
            self.assertTrue(reused())
            (w / lindhard_cli.MANIFEST_NAME).unlink()
            self.assertFalse(reused())  # no manifest, as in runs from before manifests
            summary.unlink()
            self.assertFalse(reused())  # no summary (interrupted run)
            self.assertTrue(reused())
            self.assertFalse(reused(other))  # input differs
            self.assertTrue(reused(other))
            binary.write_bytes(b"build-b")
            self.assertFalse(reused(other))  # other executable bytes; its results name the same git describe
            self.assertTrue(reused(other))
            elf.write_text("3 4\n")
            self.assertFalse(reused(other))  # data differs
            self.assertTrue(reused(other))
            self.assertEqual(len(launches), 6)

    def test_empty_group(self):
        g = self.b.measured_group([self.ds("a", "Al", [(5000.0, 0.15)])], "Al", 10.0)
        self.assertEqual((g["sets"], g["median"], g["min"], g["max"]), (0, None, None, None))

    def test_variant_input_changes_only_the_named_keys(self):
        base_path = self.b.INPUTS / "eta_al.toml"
        base = base_path.read_text()
        t = self.b.variant_input(base, base_path.parent, 2.0, 123, False, False)
        self.assertIn("energy_ev = 2000.0\n", t)
        self.assertIn("histories = 123\n", t)
        self.assertIn("exchange = false\n", t)
        self.assertNotIn("correlation_polarization", t.split("[electron.beam]")[1])
        self.assertIn("[electron.inelastic]", t)
        both = self.b.variant_input(base, base_path.parent, 10.0, 100000, True, True)
        # The baseline variant at the committed energy is the committed input
        # apart from the data path, made absolute.
        self.assertEqual(both.replace(str((base_path.parent / "../../data/optical").resolve()), "../../data/optical"), base)

    def test_every_committed_input_has_its_variants(self):
        # Every element run has a committed input, and dropping the
        # polarization table removes only that table (eta_c.toml also has a
        # [materials] table for glassy carbon).
        names = sorted(p.name for p in self.b.INPUTS.glob("eta_*.toml"))
        self.assertEqual(names, sorted(f"eta_{t.lower()}.toml" for t in self.b.TARGETS))
        for name in names:
            base_path = self.b.INPUTS / name
            base = base_path.read_text()
            t = self.b.variant_input(base, base_path.parent, 1.0, 10, True, False)
            self.assertNotIn("polarizability", t, name)
            for header in re.findall(r"^\[.*\]$", base, flags=re.M):
                if header != "[electron.elastic.correlation_polarization]":
                    self.assertIn(header + "\n", t, f"{name}: {header}")


if __name__ == "__main__":
    unittest.main()
