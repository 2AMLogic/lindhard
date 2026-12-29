// Run against the package built by build.sh nodejs. tests/electron.rs records
// the native golden and explains the identical cross-platform tolerances.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { createRequire } from "node:module";
import { resolve } from "node:path";
import test from "node:test";

const wasm = createRequire(import.meta.url)(
  resolve(process.env.LINDHARD_WASM_PKG, "lindhard_wasm.js"),
);
const { ElectronSimulation } = wasm;
const read = (path) => readFileSync(new URL(path, import.meta.url), "utf8");
const input = read("../electron.toml");
const path = "synthetic_plasmon_elf.toml";
const elf = readFileSync(new URL(`../../../examples/electron/${path}`, import.meta.url));
const golden = JSON.parse(read("../electron.golden.json"));
const empty = '{"histories":[]}';

function run(steps, { drain = false, record = 40, points = 160 } = {}) {
  const sim = new ElectronSimulation(input, record, points);
  try {
    assert.equal(sim.step(0), 0);
    assert.equal(JSON.parse(sim.report_json()).histories, 0);
    assert.ok(sim.warnings().some((w) => w.includes("min_energy_ev")));
    const drained = [];
    let done = 0;
    for (let i = 0; !sim.done(); i++) {
      const count = steps[i % steps.length];
      done = Math.min(257, done + Math.ceil(count / 16) * 16);
      assert.equal(sim.step(count), done);
      assert.equal(sim.done(), done === 257);
      if (i === 0) assert.equal(JSON.parse(sim.report_json()).histories, done);
      if (drain) {
        drained.push(...JSON.parse(sim.take_trajectories_json()).histories);
        assert.equal(sim.take_trajectories_json(), empty);
      }
    }
    assert.equal(sim.step(500), 257);
    const tracks = sim.take_trajectories_json();
    assert.equal(sim.take_trajectories_json(), empty);
    return { report: sim.report_json(), tracks, drained };
  } finally {
    sim.free();
  }
}

test("electron steps and drains preserve global histories and tallies", () => {
  ElectronSimulation.setDataFile(path, elf);
  const full = run([257]);
  const histories = JSON.parse(full.tracks).histories;
  assert.deepEqual(histories.map((h) => h.index), Array.from({ length: 40 }, (_, i) => i));
  assert.ok(histories.some((h) => h.tracks.some((t) => t.generation > 0)));
  for (const h of histories) {
    assert.equal(h.tracks[0].generation, 0);
    assert.ok(h.tracks.reduce((n, t) => n + t.points.length, 0) <= 160);
  }
  for (const steps of [[17], [250], [0, 1, 17, 70, 250]]) {
    assert.deepEqual(run(steps), full);
    const split = run(steps, { drain: true });
    assert.equal(split.report, full.report);
    assert.deepEqual(split.drained, histories);
    assert.equal(split.tracks, empty);
  }
  const off = run([257], { record: 0 });
  assert.equal(off.report, full.report);
  assert.equal(off.tracks, empty);
  const capped = run([257], { record: 2, points: 1 });
  assert.equal(capped.report, full.report);
  const limited = JSON.parse(capped.tracks).histories;
  assert.equal(limited.length, 2);
  for (const h of limited) {
    assert.equal(h.truncated, true);
    assert.equal(h.tracks.length, 1);
    assert.equal(h.tracks[0].points.length, 1);
  }

  const r = JSON.parse(full.report);
  assert.equal(r.histories, golden.histories);
  assert.equal(r.budget.incident_ev, golden.incident_ev);
  assert.ok(Math.abs(r.budget.deposited_ev - golden.deposited_ev)
    <= golden.histories * golden.deposit_mean_std_err_bound_ev);
  const escaped = golden.escaped_front;
  const sigma = Math.sqrt(escaped * (1 - escaped / golden.histories));
  assert.ok(Math.abs(r.fates.escaped_front - escaped) <= sigma);
  assert.ok(Math.abs(r.deposition.per_layer_ev[0] - golden.first_layer_ev)
    <= golden.histories * golden.first_layer_mean_std_err_ev);
  assert.equal(r.dose.layers.length, 2);
  assert.ok(r.dose.depth.energy_ev.length > 0);
  assert.equal(r.psf.report.fits[0].model, "DoubleGaussian");
  assert.deepEqual(r.psf.errors, []);
});

test("replacing the ELF under the same path changes the next run", () => {
  ElectronSimulation.setDataFile(path, elf);
  const original = run([257], { record: 0 }).report;
  const changed = elf.toString().replace("3.316879114642337", "0.15");
  ElectronSimulation.setDataFile(path, new TextEncoder().encode(changed));
  const updated = run([257], { record: 0 }).report;
  assert.notEqual(JSON.parse(original).budget.deposited_ev, JSON.parse(updated).budget.deposited_ev);
  ElectronSimulation.setDataFile(path, elf);
  assert.equal(run([257], { record: 0 }).report, original);
});

test("the gallery example resolves its supplied optical bytes in WASM", () => {
  const example = read("../../../examples/electron/e_10keV_resist_on_si.toml");
  ElectronSimulation.setDataFile(path, elf);
  const sim = new ElectronSimulation(example, 0, 0);
  try {
    ElectronSimulation.clearDataFiles();
    assert.equal(sim.step(1), 16);
    assert.equal(JSON.parse(sim.report_json()).histories, 16);
    assert.ok(Array.isArray(sim.warnings()));
  } finally {
    sim.free();
  }
});

test("bad electron input and data throw errors from the resolver", () => {
  ElectronSimulation.clearDataFiles();
  const make = (t) => new ElectronSimulation(t, 0, 0);
  assert.throws(() => make(input), /synthetic_plasmon_elf/);
  assert.throws(() => make("[electron"), /TOML/i);
  assert.throws(() => make(read("../b_5keV_si.toml")), /electron/i);
  assert.throws(() => new wasm.Simulation(input, 0, 0), /ElectronSimulation/);
  for (const count of [0, 1_000_001]) {
    assert.throws(() => make(input.replace("histories = 257", `histories = ${count}`)), /run.histories/);
  }
  ElectronSimulation.setDataFile(path, new Uint8Array([255]));
  assert.throws(() => make(input), /UTF-8/);
  const invalid = elf.toString().replace(/^provenance = .*$/m, "");
  ElectronSimulation.setDataFile(path, new TextEncoder().encode(invalid));
  assert.throws(() => make(input), /provenance/);
});
