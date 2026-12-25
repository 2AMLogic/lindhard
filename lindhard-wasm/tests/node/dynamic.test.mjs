// The WASM half of the dynamic native-versus-WASM golden pair. The native half,
// which also states the reason for the tolerance, is
// lindhard-wasm/tests/dynamic.rs. Run as parity.test.mjs is:
//   LINDHARD_WASM_PKG=<dir> node --test lindhard-wasm/tests/node/dynamic.test.mjs

import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { createRequire } from "node:module";
import { resolve } from "node:path";
import test from "node:test";

const pkg = process.env.LINDHARD_WASM_PKG;
assert.ok(pkg, "set LINDHARD_WASM_PKG to the directory build.sh wrote");
const wasm = createRequire(import.meta.url)(resolve(pkg, "lindhard_wasm.js"));
const read = (rel) => readFileSync(new URL(rel, import.meta.url), "utf8");
const inputToml = read("../as_dynamic.toml");
const golden = JSON.parse(read("../as_dynamic.golden.json"));

// The rows of a snapshot table as objects keyed by column name.
const records = ({ columns, rows }) =>
  rows.map((r) => Object.fromEntries(columns.map((c, i) => [c, r[i]])));

test("a dynamic run matches the native golden record", () => {
  const sim = new wasm.DynamicSimulation(inputToml);
  try {
    while (!sim.done()) sim.step();
    const steps = sim.step(); // after done(): runs nothing
    assert.equal(steps, golden.steps);
    const snapshot = JSON.parse(sim.snapshot_json());
    const rows = records(snapshot.steps);
    assert.equal(rows.length, golden.steps + 1);
    const last = rows.at(-1);
    assert.equal(last.ions_done, golden.ions);
    for (const [column, key] of [
      ["cum_sputtered", "sputtered"],
      ["cum_backscattered", "backscattered"],
    ]) {
      assert.ok(
        Math.abs(last[column] - golden[key]) <= Math.sqrt(golden[key]),
        `${column} ${last[column]} vs ${golden[key]}`,
      );
    }
    const relative = 1 / Math.sqrt(golden.sputtered);
    const retained = records(snapshot.composition)
      .filter((r) => r.step === last.step)
      .reduce((sum, r) => sum + r.atoms_per_cm2_As, 0);
    for (const [got, key] of [
      [last.surface_nm, "recession_nm"],
      [retained, "retained_as_cm2"],
    ]) {
      assert.ok(Math.abs(got - golden[key]) <= relative * golden[key], `${key} ${got} vs ${golden[key]}`);
    }
  } finally {
    sim.free();
  }
});

test("a static input is rejected, and Simulation rejects a dynamic one", () => {
  assert.throws(
    () => new wasm.DynamicSimulation(inputToml.split("[dynamic]")[0]),
    /no \[dynamic\] section/,
  );
  assert.throws(() => new wasm.Simulation(inputToml, 0, 10), /use DynamicSimulation/);
});
