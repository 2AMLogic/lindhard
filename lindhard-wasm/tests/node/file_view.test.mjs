// The pure parts of the electron and dynamic views (web/file_view.js).
//
//   node --test lindhard-wasm/tests/node/file_view.test.mjs

import assert from "node:assert/strict";
import test from "node:test";
import {
  chargePlot, dataPaths, depthDosePlot, dynamicPlots, energyBudgetRows, fatePlot, matchDataFiles,
} from "../../web/file_view.js";
import { plotExtent } from "../../web/plots.js";

test("file binding uses only paths read by target materials and lists every unresolved path", () => {
  const paths = dataPaths({
    target: { layers: [{ material: "Resist" }], substrate: "Si" },
    electron: { materials: {
      Resist: { optical_elf: "resist/elf.toml", inner_shells: { binding: "binding.toml" } },
      Si: { optical_elf: "si/elf.toml", band: { provenance: "other/file.toml" } },
      Unused: { optical_elf: "unused.toml" },
    } },
  });
  const loose = { name: "elf.toml" };
  assert.deepEqual(new Set(paths), new Set(["resist/elf.toml", "si/elf.toml", "binding.toml"]));
  for (const files of [[loose], [loose, { name: "elf.toml" }]]) {
    assert.throws(() => matchDataFiles(paths, files), (err) => paths.every((p) => err.message.includes(p)));
  }
  assert.throws(() => matchDataFiles(["elf.toml"], [loose, { name: "elf.toml" }]), /elf\.toml/);
  assert.equal(matchDataFiles(["spectra\\elf.toml"], [loose]).get("spectra\\elf.toml"), loose);
  const directory = paths.map((path) => ({ name: path.split("/").at(-1), webkitRelativePath: `inputs/${path}` }));
  const bound = matchDataFiles(paths, directory);
  paths.forEach((path, i) => assert.equal(bound.get(path), directory[i]));
  const alias = "./resist/../si/elf.toml";
  assert.equal(matchDataFiles([alias], directory).get(alias).webkitRelativePath, "inputs/si/elf.toml");
  assert.throws(() => matchDataFiles(["/si/elf.toml"], directory), /\/si\/elf\.toml/);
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

test("Cartesian depth profiles sum y and z at fixed x and normalize per primary per nm", () => {
  const grid = { x: { lo: -2e-9, hi: 2e-9, bins: 2 }, y: { bins: 2 }, z: { bins: 3 } };
  const energy_ev = [0, 2, 0, 4, 0, 6, 8, 0, 10, 0, 12, 6];
  const counts = energy_ev.map((v) => ({
    stopped_primary: 1, stopped_secondary: v, created_by_primary: 3, created_by_secondary: 1,
  }));
  const report = {
    histories: 2, deposition: { cartesian: { grid, energy_ev, outside_ev: 16 } },
    charge: { cartesian: { grid, cells: { counts } } },
  };
  const dose = depthDosePlot(report);
  assert.deepEqual(dose.table.rows, [["deposited energy", -2, 0, 3], ["deposited energy", 0, 2, 9]]);
  assert.match(dose.note, /8\.00 eV per primary.*outside/);
  const charge = chargePlot(report);
  assert.deepEqual(charge.series.map((s) => s.y), [[4.5, 10.5], [-1.5, 4.5]]);
  assert.deepEqual(charge.table.rows.at(-1), ["net (stopped − liberated)", 0, 2, 4.5]);
});

test("the depth-dose tally is used where the input has one", () => {
  const dose = { depth: { edges_m: [0, 1e-9, 3e-9], ev_per_nm: [{ mean: 5 }, { mean: 2 }], outside_ev: { mean: 0 } } };
  const s = depthDosePlot({ ...electronReport, dose }).series[0];
  assert.deepEqual([s.bins.lo, s.bins.hi, s.y], [[0, 1], [1, 3], [5, 2]]);
});

test("voxel dose sums every energy channel by x, including empty depths and a separate outside total", () => {
  const cell = (electronic_ev, lattice_ev, rest_ev) => ({ electronic_ev, lattice_ev, rest_ev });
  const voxel = {
    grid: { origin_m: [-2e-9, 0, 0], spacing_m: [2e-9, 3e-9, 1e-9], dims: [3, 2, 2] },
    voxels: [
      { index: [2, 0, 0], cell: cell(4, 2, 2) }, { index: [0, 1, 0], cell: cell(2, 4, 6) },
      { index: [2, 1, 1], cell: cell(0, 4, 0) },
    ],
    outside: cell(8, 4, 2),
  };
  const report = { histories: 2, voxel };
  const dose = depthDosePlot(report);
  assert.deepEqual(dose.table.rows, [
    ["deposited energy", -2, 0, 3], ["deposited energy", 0, 2, 0], ["deposited energy", 2, 4, 3],
  ]);
  assert.match(dose.note, /7\.00 eV per primary.*outside/);
  assert.deepEqual(depthDosePlot({ ...electronReport, voxel }), depthDosePlot(electronReport));
  assert.deepEqual(chargePlot(report).series, []);

  // Valid sparse grids need space proportional to occupied depths, even when
  // the x dimension alone is too large for a dense histogram.
  const large = { ...voxel, grid: { ...voxel.grid, dims: [1_000_000_000, 2, 2] } };
  assert.deepEqual(depthDosePlot({ ...report, voxel: large }).table.rows, [
    ...dose.table.rows, ["deposited energy", 4, 1_999_999_998, 0],
  ]);
});

test("a negative net charge beyond the last positive bin stays inside both axes", () => {
  const bins = 256;
  const counts = Array.from({ length: bins }, (_, i) => ({
    stopped_primary: Number(i === 12), stopped_secondary: 0,
    created_by_primary: Number(i === 51), created_by_secondary: 0,
  }));
  const spec = chargePlot({ histories: 1, charge: { cylindrical: {
    grid: { depth: { lo: 0, hi: 64e-9, bins } }, cells: { counts },
  } } });
  assert.equal(spec.series[1].y[51], -4);
  assert.equal(spec.y0, -4);
  assert.ok(plotExtent(spec).x1 >= spec.series[1].bins.hi[51]);
});

test("a dose tally with 131072 bins produces a complete plot and export table", () => {
  const n = 131072;
  const depth = {
    edges_m: Array.from({ length: n + 1 }, (_, i) => i * 1e-9),
    ev_per_nm: Array(n).fill({ mean: 1 }), outside_ev: { mean: 0 },
  };
  const spec = depthDosePlot({ dose: { depth } });
  assert.equal(spec.series[0].y.length, n);
  assert.deepEqual(spec.table.rows.at(-1), ["deposited energy", n - 1, n, 1]);
  assert.equal(plotExtent(spec).x1, n);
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
  assert.deepEqual(retained.series.map((s) => [s.label, s.bins.lo, s.y]),
    [["Si slab inventory", [0, 5], [10, 8]], ["As slab inventory", [0, 5], [0, 2]]]);
  assert.deepEqual(sputtered.series[0].y, [0, 3]);
});
