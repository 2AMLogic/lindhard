// The pure parts of the electron and dynamic views (web/file_view.js).
//
//   node --test lindhard-wasm/tests/node/file_view.test.mjs

import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import test from "node:test";
import {
  depthDosePlot, detectEngine, dynamicPlots, energyBudgetRows, fatePlot, isSynthetic, matchDataFiles,
} from "../../web/file_view.js";

const example = (path) => readFileSync(new URL(`../../../examples/${path}`, import.meta.url), "utf8");

test("the engine follows the section headers of the input", () => {
  assert.equal(detectEngine(example("electron/e_10keV_si.toml")), "electron");
  assert.equal(detectEngine(example("electron/e_10keV_resist_on_si.toml")), "electron");
  assert.equal(detectEngine(example("dynamic/as_1keV_si_film.toml")), "dynamic");
  assert.equal(detectEngine(example("as_50keV_si_sio2.toml")), null);
  assert.equal(detectEngine("# [dynamic] is off\n[beam]\n"), null);
});

test("a data file is registered under its name and under the paths that end in it", () => {
  const bytes = new Uint8Array([1]);
  const toml = 'optical_elf = "data/elf.toml"\nother = \'..\\x\\elf.toml\'\nmore = "myelf.toml"';
  assert.deepEqual(Object.keys(matchDataFiles(toml, { "elf.toml": bytes })).sort(), ["..\\x\\elf.toml", "data/elf.toml", "elf.toml"]);
});

test("synthetic data is recognised in the input or a data file", () => {
  const elf = { "e.toml": readFileSync(new URL("../../../examples/electron/synthetic_plasmon_elf.toml", import.meta.url)) };
  assert.equal(isSynthetic("x = 1", elf), true);
  assert.equal(isSynthetic(example("electron/e_10keV_si.toml")), true);
  assert.equal(isSynthetic("x = 1", { "m.toml": new TextEncoder().encode("measured") }), false);
});

const electronReport = {
  histories: 2,
  fates: { stopped: 1, escaped_front: 1, escaped_back: 0, escaped_side: 0, absorbed: 0, trapped: 0, event_capped: 0, polaron_trapped: 0 },
  budget: { incident_ev: 200, fermi_sea_ev: 20, deposited_ev: 180, escaped_ev: 40, trapped_ev: 0, barrier_ev: 0 },
  deposition: { cylindrical: { grid: { r: { lo: 0, hi: 2e-9, bins: 2 }, depth: { lo: 0, hi: 4e-9, bins: 2 } }, energy_ev: [10, 20, 30, 40], outside_ev: 8 } },
};

test("fates and the budget are per primary and balance", () => {
  assert.deepEqual(fatePlot(electronReport).series[0].y, [1, 1, 0]);
  const rows = energyBudgetRows(electronReport);
  const sum = (side) => rows.filter((r) => r[2] === side).reduce((s, r) => s + r[1], 0);
  assert.equal(sum("source"), sum("sink"));
});

test("without a depth tally the radius-depth grid is summed over radius", () => {
  const s = depthDosePlot(electronReport).series[0];
  assert.deepEqual(s.bins.lo, [0, 2]);
  // (10 + 30) eV and (20 + 40) eV over 2 primaries and 2 nm.
  assert.deepEqual(s.y, [10, 15]);
});

test("the depth-dose tally is used where the input has one", () => {
  const dose = { depth: { edges_m: [0, 1e-9, 3e-9], ev_per_nm: [{ mean: 5 }, { mean: 2 }], outside_ev: { mean: 0 } } };
  const s = depthDosePlot({ ...electronReport, dose }).series[0];
  assert.deepEqual([s.bins.lo, s.bins.hi, s.y], [[0, 1], [1, 3], [5, 2]]);
});

test("dynamic plots show the composition now and at the start, and quantities against fluence", () => {
  const columns = (names, rows) => ({ columns: names, rows });
  const snapshot = {
    steps: columns(["step", "fluence_cm2", "surface_nm", "thickness_nm", "cum_sputtered_Si", "cum_sputtered_As"],
      [[0, 0, 0, 10, 0, 0], [1, 5, 0.1, 10, 3, 0]]),
    composition: columns(["step", "slab", "front_nm", "back_nm", "atoms_per_cm2_Si", "atoms_per_cm2_As", "fraction_Si", "fraction_As"],
      [[0, 0, 0, 2, 10, 0, 1, 0], [1, 0, 0, 2, 8, 2, 0.8, 0.2]]),
  };
  const [composition, retained, sputtered] = dynamicPlots(snapshot);
  assert.deepEqual(composition.series.map((s) => [s.label, s.y]),
    [["Si, now", [0.8]], ["As, now", [0.2]], ["Si, start", [1]], ["As, start", [0]]]);
  assert.deepEqual(retained.series.map((s) => [s.label, s.bins.lo, s.y]), [["As retained", [0, 5], [0, 2]]]);
  assert.deepEqual(sputtered.series[0].y, [0, 3]);
});
