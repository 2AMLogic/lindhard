// The worker controller (web/worker.js) over the real built Simulation, not a
// stand-in: a small run to the end, then a stop part-way. Guards the seam the
// stand-in tests in worker.test.mjs cannot see, such as a method the
// controller calls that the WASM class does not export.
//
//   LINDHARD_WASM_PKG=<dir> node --test lindhard-wasm/tests/node/worker_real.test.mjs

import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { createRequire } from "node:module";
import { resolve } from "node:path";
import test from "node:test";
import { appendDynamicStep, dataPaths, detectEngine, matchDataFiles } from "../../web/file_view.js";
import { createController } from "../../web/worker.js";

const pkg = process.env.LINDHARD_WASM_PKG;
assert.ok(pkg, "set LINDHARD_WASM_PKG to the directory build.sh wrote");
const wasm = createRequire(import.meta.url)(resolve(pkg, "lindhard_wasm.js"));

const IONS = 200;
const toml = readFileSync(
  new URL("../../../examples/as_50keV_si_sio2.toml", import.meta.url),
  "utf8",
).replace("ions = 2000", `ions = ${IONS}`);
assert.ok(toml.includes(`ions = ${IONS}`), "example changed");

const rig = () => {
  const out = [];
  return { c: createController(wasm, (m) => out.push(m)), out };
};

test("a real session runs to the end through the controller", async () => {
  const { c, out } = rig();
  c.handle({ type: "init", toml, ions: IONS });
  assert.equal(out[0].type, "ready", JSON.stringify(out[0]));
  c.handle({ type: "run" });
  await c.idle;
  const last = out[out.length - 1];
  assert.equal(last.type, "finished", JSON.stringify(last));
  assert.equal(last.done, IONS);
  assert.equal(last.total, IONS);
  assert.ok(out.some((m) => m.type === "progress"));
});

test("stop on a real session reports stopped, not an error", async () => {
  const { c, out } = rig();
  c.handle({ type: "init", toml, ions: IONS });
  c.handle({ type: "run" });
  c.handle({ type: "pause" });
  await c.idle;
  c.handle({ type: "stop" });
  const last = out[out.length - 1];
  assert.equal(last.type, "stopped", JSON.stringify(last));
  assert.equal(last.total, IONS);
});

const read = (rel) => readFileSync(new URL(rel, import.meta.url), "utf8");
const elfName = "synthetic_plasmon_elf.toml";
const elf = readFileSync(new URL(`../../../examples/electron/${elfName}`, import.meta.url));
const electron = { type: "init", engine: "electron", toml: read("../electron.toml"), recordHistories: 4, maxPoints: 200 };
const dynamic = { type: "init", engine: "dynamic", toml: read("../as_dynamic.toml") };

test("page metadata uses decoded TOML keys and paths, including literal and multiline strings", () => {
  const parse = (text) => JSON.parse(wasm.parse_input_json(text));
  const quoted = dynamic.toml.replaceAll("[dynamic", "['dynamic'");
  assert.equal(detectEngine(parse(quoted)), "dynamic");
  assert.equal(detectEngine(parse("# [electron]\nseed = 18446744073709551615")), null);
  const toml = electron.toml.replace("[electron.beam]", '["electron".beam]')
    .replace(`"${elfName}"`, String.raw`"spectra\\elf.toml"`)
    .replace(/provenance = ".*"/, 'provenance = """a citation\n[electron.fake]\n"another/file" """');
  const input = parse(toml);
  assert.equal(detectEngine(input), "electron");
  const paths = dataPaths(input);
  assert.deepEqual(paths, [String.raw`spectra\elf.toml`]);
  const file = { name: "elf.toml" };
  const [[path, selected]] = matchDataFiles(paths, [file]);
  assert.equal(selected, file);
  const { c, out } = rig();
  c.handle({ ...electron, toml, files: { [path]: elf } });
  assert.equal(out[0].type, "ready", JSON.stringify(out[0]));
});

// With nothing registered, a constructor cannot find the data file.
const assertNoRegisteredBytes = () =>
  assert.throws(() => new wasm.ElectronSimulation(electron.toml, 0, 0), /synthetic_plasmon_elf/);

test("electron input with its optical data file runs, and leaves no bytes registered", async () => {
  const { c, out } = rig();
  c.handle({ ...electron, files: { [elfName]: elf } });
  assert.equal(out[0].type, "ready", JSON.stringify(out[0]));
  assert.equal(out[0].total, 257);
  assertNoRegisteredBytes();
  c.handle({ type: "run" });
  c.handle({ type: "pause" });
  await c.idle;
  assert.equal(out.filter((m) => m.type === "progress").length, 1);
  c.handle({ type: "resume" });
  await c.idle;
  const last = out.at(-1);
  assert.equal(last.type, "finished", JSON.stringify(last));
  assert.equal(last.done, 257);
  assert.equal(last.report.histories, 257);
  assert.equal(out.flatMap((m) => m.trajectories ?? []).length, 4);
});

test("a failed electron init posts the error and leaves no bytes registered", () => {
  const { c, out } = rig();
  c.handle({ ...electron, toml: electron.toml.replace("histories = 257", "histories = 0"), files: { [elfName]: elf } });
  assert.match(out.at(-1).message, /run\.histories/);
  assertNoRegisteredBytes();
  c.handle({ ...electron, files: {} });
  assert.equal(out.at(-1).type, "error");
  assert.match(out.at(-1).message, /synthetic_plasmon_elf\.toml/);
});

test("a dynamic session runs to the end, and stops part-way", async () => {
  const { c, out } = rig();
  c.handle(dynamic);
  assert.equal(out[0].type, "ready", JSON.stringify(out[0]));
  const total = out[0].total;
  c.handle({ type: "run" });
  c.handle({ type: "pause" });
  await c.idle;
  assert.equal(out.filter((m) => m.type === "progress").length, 1);
  c.handle({ type: "resume" });
  await c.idle;
  const last = out.at(-1);
  assert.equal(last.type, "finished", JSON.stringify(last));
  assert.equal(last.done, total);
  assert.ok(last.snapshot.composition.rows.length > 0);

  out.length = 0;
  c.handle(dynamic);
  c.handle({ type: "run" });
  c.handle({ type: "pause" });
  await c.idle;
  c.handle({ type: "stop" });
  assert.equal(out.at(-1).type, "stopped");
  assert.ok(out.at(-1).done > 0 && out.at(-1).done < total);
});

test("every accepted fluence step carries exactly its own profile and reconstructs the full snapshot", async () => {
  const toml = dynamic.toml.replace("ions = 2000", "ions = 120")
    .replace("ions_per_step = 250", "ions_per_step = 1").replace("1.0e16", "6.0e14");
  const { c, out } = rig();
  c.handle({ ...dynamic, toml });
  c.handle({ type: "run" });
  await c.idle;
  const last = out.pop();
  assert.equal(last.type, "finished", JSON.stringify(last));
  assert.equal(out.length, 121); // initial composition plus 120 steps
  let accumulated = null;
  for (const [i, m] of out.entries()) {
    assert.equal(m.type, i ? "progress" : "ready");
    const { steps, composition } = m.stepUpdate;
    assert.equal(steps.rows.length, 1);
    assert.equal(steps.rows[0][steps.columns.indexOf("step")], i);
    assert.equal(steps.rows[0][steps.columns.indexOf("ions_done")], m.done ?? 0);
    assert.equal(composition.rows.length, steps.rows[0][steps.columns.indexOf("n_slabs")]);
    assert.ok(composition.rows.every((row) => row[composition.columns.indexOf("step")] === i));
    accumulated = appendDynamicStep(accumulated, m.stepUpdate);
  }
  assert.deepEqual(accumulated, last.snapshot);
});

test("a dynamic input error posts error", () => {
  const { c, out } = rig();
  c.handle({ ...dynamic, toml: "[dynamic]" });
  assert.equal(out.at(-1).type, "error");
});
