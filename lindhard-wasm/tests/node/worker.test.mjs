// The worker message protocol (web/worker.js) against a stand-in session:
// progress after every step, Pause within one step, Resume, Stop, errors.
//
//   node --test lindhard-wasm/tests/node/worker.test.mjs

import assert from "node:assert/strict";
import test from "node:test";
import { createController } from "../../web/worker.js";

class FakeSimulation {
  static throwOnNew = false;
  constructor(toml) {
    if (FakeSimulation.throwOnNew) throw new Error("bad input");
    this.toml = toml;
    this.n = 0;
    this.total = 1000;
  }
  step(count) {
    this.n = Math.min(this.total, this.n + Math.max(count, 64));
    return this.n;
  }
  done() { return this.n >= this.total; }
  warnings() { return ["w"]; }
  report_json() { return JSON.stringify({ histories: this.n }); }
  take_trajectories_json() { return '{"histories":[]}'; }
  free() { this.freed = true; }
}

const rig = () => {
  const out = [];
  const c = createController({ Simulation: FakeSimulation }, (m) => out.push(m));
  return { c, out };
};
const tick = () => new Promise((r) => setTimeout(r, 5));

test("init, run to the end: ready, progress per step, finished", async () => {
  const { c, out } = rig();
  c.handle({ type: "init", toml: "x", ions: 1000 });
  assert.deepEqual(out[0], { type: "ready", warnings: ["w"], total: 1000 });
  c.handle({ type: "run" });
  await c.idle;
  const kinds = out.map((m) => m.type);
  assert.equal(kinds[kinds.length - 1], "finished");
  assert.ok(kinds.filter((k) => k === "progress").length >= 1);
  const last = out[out.length - 1];
  assert.equal(last.done, 1000);
  assert.equal(last.total, 1000);
  assert.equal(last.report.histories, 1000);
  assert.equal(c.state, "idle");
});

test("pause stops further steps; resume continues to the end", async () => {
  const { c, out } = rig();
  c.handle({ type: "init", toml: "x", ions: 1000 });
  c.handle({ type: "run" });
  c.handle({ type: "pause" }); // handled before the loop's first yield ends
  await c.idle;
  const paused = out.filter((m) => m.type === "progress").length;
  assert.equal(c.state, "paused");
  await tick();
  assert.equal(out.filter((m) => m.type === "progress").length, paused);
  assert.ok(!out.some((m) => m.type === "finished"));
  c.handle({ type: "resume" });
  await c.idle;
  assert.equal(out[out.length - 1].type, "finished");
});

test("stop reports the histories done and releases the session", async () => {
  const { c, out } = rig();
  c.handle({ type: "init", toml: "x", ions: 1000 });
  c.handle({ type: "run" });
  c.handle({ type: "pause" });
  await c.idle;
  c.handle({ type: "stop" });
  const stopped = out[out.length - 1];
  assert.equal(stopped.type, "stopped");
  assert.equal(stopped.total, 1000);
  assert.ok(stopped.done > 0 && stopped.done < 1000);
  c.handle({ type: "run" }); // no session: ignored
  assert.equal(c.state, "idle");
});

test("an input error comes back as an error message", () => {
  const { c, out } = rig();
  FakeSimulation.throwOnNew = true;
  c.handle({ type: "init", toml: "x", ions: 1 });
  FakeSimulation.throwOnNew = false;
  assert.deepEqual(out, [{ type: "error", message: "bad input" }]);
});

// Ten fluence steps of 100 primaries.
class FakeDynamic {
  static failAt = null;
  steps = 0;
  step() {
    if (this.steps + 1 === FakeDynamic.failAt) throw new Error("step failed");
    return ++this.steps;
  }
  ions_done() { return 100 * this.steps; }
  total() { return 1000; }
  done() { return this.steps >= 10; }
  warnings() { return []; }
  latest_step_json() { return JSON.stringify({ step: this.steps }); }
  snapshot_json() { return JSON.stringify({ steps: this.steps }); }
  free() {}
}

test("an electron session gets its data files, which are cleared after success or failure", async () => {
  class E {
    static registry = new Map();
    static fail = false;
    static seen;
    static setDataFile(path, bytes) { E.registry.set(path, bytes); }
    static clearDataFiles() { E.registry.clear(); }
    n = 0;
    constructor() {
      E.seen = [...E.registry.keys()];
      if (E.fail) throw new Error("electron.materials.Si.optical_elf: elf.toml: not supplied");
    }
    total() { return 32; }
    step() { return (this.n += 16); }
    done() { return this.n >= 32; }
    warnings() { return []; }
    report_json() { return JSON.stringify({ histories: this.n }); }
    take_trajectories_json() { return '{"histories":[]}'; }
  }
  const out = [];
  const c = createController({ ElectronSimulation: E }, (m) => out.push(m));
  const init = { type: "init", engine: "electron", toml: "x", files: { "elf.toml": new Uint8Array([1]) } };
  c.handle(init);
  assert.deepEqual(E.seen, ["elf.toml"]);
  assert.equal(E.registry.size, 0);
  assert.deepEqual(out[0], { type: "ready", warnings: [], total: 32 });
  c.handle({ type: "run" });
  await c.idle;
  assert.deepEqual(out.map((m) => m.type), ["ready", "progress", "progress", "finished"]);
  assert.equal(out.at(-1).done, 32);
  assert.equal(out.at(-1).report.histories, 32);

  E.fail = true;
  c.handle(init);
  assert.equal(E.registry.size, 0);
  assert.equal(out.at(-1).type, "error");
  assert.match(out.at(-1).message, /elf\.toml/);
});

test("a dynamic run reports primaries, not steps, and pauses, resumes and stops within one step", async () => {
  const out = [];
  const c = createController({ DynamicSimulation: FakeDynamic }, (m) => out.push(m));
  const start = () => {
    out.length = 0;
    c.handle({ type: "init", engine: "dynamic", toml: "x" });
    c.handle({ type: "run" });
    c.handle({ type: "pause" });
  };
  start();
  await c.idle;
  assert.deepEqual(out.map((m) => m.type), ["ready", "progress"]);
  assert.equal(out[1].done, 100);
  assert.equal(out[1].total, 1000);
  assert.equal(out[1].stepUpdate.step, 1);
  c.handle({ type: "resume" });
  await c.idle;
  assert.equal(out.at(-1).type, "finished");
  assert.equal(out.at(-1).done, 1000);
  assert.equal(out.at(-1).snapshot.steps, 10);

  start();
  await c.idle;
  c.handle({ type: "stop" });
  assert.deepEqual(out.at(-1), { type: "stopped", done: 100, total: 1000 });
});

test("a failed dynamic step posts an error after the steps before it", async () => {
  const out = [];
  const c = createController({ DynamicSimulation: FakeDynamic }, (m) => out.push(m));
  FakeDynamic.failAt = 4;
  c.handle({ type: "init", engine: "dynamic", toml: "x" });
  c.handle({ type: "run" });
  await c.idle;
  FakeDynamic.failAt = null;
  assert.deepEqual(out.at(-1), { type: "error", message: "step failed" });
  const last = out.filter((m) => m.stepUpdate).at(-1);
  assert.equal(last.stepUpdate.step, 3);
});
