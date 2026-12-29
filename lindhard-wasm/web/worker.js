// The Worker that owns the WASM session: the main thread only draws.
//
// Messages to the worker
//   { type: "init", engine, toml, recordHistories, maxPoints, ions, files }
//       build a session. `engine` is "ion" (the default), "electron" or
//       "dynamic". "ion" takes `ions` (run.ions); "electron" takes `files`,
//       {path: Uint8Array} of the data files the input names, under the paths
//       it names them by.
//   { type: "run" } | { type: "pause" } | { type: "resume" } | { type: "stop" }
// Messages from the worker
//   { type: "ready", warnings, total }
//   { type: "progress", done, total, report, trajectories }   ion, electron: after every step
//   { type: "progress", done, total, steps, snapshot }        dynamic: after every step
//   { type: "finished", done, total, report | snapshot }
//   { type: "stopped", done, total }
//   { type: "error", message }
//
// `done` and `total` count histories (ion, electron) or primaries (dynamic,
// whose step count is not known in advance under adaptive stepping). A dynamic
// `snapshot` covers the whole run so far, so it grows with it; it is left out
// (undefined) of a progress message when serializing it would take more than a
// fifth of the run time, and is always sent before a pause or stop is answered.
//
// `createController` holds the protocol and takes the WASM module and a
// `post` function, so the Node tests drive it without a browser.

const TARGET_STEP_MS = 50;
const SNAPSHOT_COST_FACTOR = 4;

export function createController(wasm, post) {
  let sim = null;
  let engine = "ion";
  let state = "idle"; // idle | running | paused
  let loop = null;
  let chunk = 64; // histories per step, adapted to the measured rate
  let doneSoFar = 0; // as of the last step
  let totalRun = 0;
  let steps = 0; // dynamic: accepted fluence steps
  let unsent = false; // dynamic: steps run since the last snapshot posted
  let snapshotDue = 0; // dynamic: earliest time for the next one

  const free = () => {
    sim?.free?.();
    sim = null;
    unsent = false;
  };
  const fail = (e) => {
    state = "idle";
    try {
      flush(); // the steps before a failed one stay available
    } catch {
      // the session is unusable; report the original error
    }
    free();
    post({ type: "error", message: String(e?.message ?? e) });
  };

  const takeSnapshot = () => {
    const t0 = performance.now();
    const snapshot = JSON.parse(sim.snapshot_json());
    const t1 = performance.now();
    snapshotDue = t1 + SNAPSHOT_COST_FACTOR * (t1 - t0);
    unsent = false;
    return snapshot;
  };
  const progress = (extra) => post({ type: "progress", done: doneSoFar, total: totalRun, ...extra });
  const flush = () => {
    if (sim && unsent) progress({ steps, snapshot: takeSnapshot() });
  };

  // One step of the session, and its progress message.
  function advance() {
    if (engine === "dynamic") {
      steps = sim.step();
      doneSoFar = sim.ions_done();
      unsent = true;
      const due = sim.done() || performance.now() >= snapshotDue;
      progress({ steps, snapshot: due ? takeSnapshot() : undefined });
      return;
    }
    const t0 = performance.now();
    const before = doneSoFar;
    doneSoFar = Number(sim.step(chunk));
    progress({ report: JSON.parse(sim.report_json()), trajectories: JSON.parse(sim.take_trajectories_json()).histories });
    const ms = Math.max(performance.now() - t0, 0.5);
    chunk = Math.max(1, Math.min(100000, Math.round(((doneSoFar - before) * TARGET_STEP_MS) / ms)));
  }

  // A resume before the previous loop has noticed its pause starts a new
  // loop; the generation retires the old one.
  let generation = 0;
  async function drive() {
    const mine = ++generation;
    while (state === "running" && mine === generation) {
      try {
        advance();
        if (sim.done()) {
          state = "idle";
          const result = engine === "dynamic"
            ? { snapshot: JSON.parse(sim.snapshot_json()) }
            : { report: JSON.parse(sim.report_json()) };
          post({ type: "finished", done: doneSoFar, total: totalRun, ...result });
          return;
        }
      } catch (e) {
        return fail(e);
      }
      // Yield to the event loop so a pause or stop message is handled
      // between steps: Pause takes effect within one step.
      await new Promise((r) => setTimeout(r, 0));
    }
  }

  function build(msg) {
    const record = msg.recordHistories ?? 0, points = msg.maxPoints ?? 1000;
    if (engine === "dynamic") return new wasm.DynamicSimulation(msg.toml);
    if (engine === "ion") return new wasm.Simulation(msg.toml, record, points);
    const E = wasm.ElectronSimulation;
    // The constructor copies what it needs, so the registered bytes are
    // released whether or not it throws.
    try {
      for (const [path, bytes] of Object.entries(msg.files ?? {})) E.setDataFile(path, bytes);
      return new E(msg.toml, record, points);
    } finally {
      E.clearDataFiles();
    }
  }

  return {
    handle(msg) {
      try {
        switch (msg.type) {
          case "init":
            state = "idle";
            free();
            engine = msg.engine ?? "ion";
            if (!["ion", "electron", "dynamic"].includes(engine)) throw new Error(`unknown engine "${engine}"`);
            sim = build(msg);
            totalRun = engine === "ion" ? msg.ions : sim.total();
            chunk = engine === "electron" ? 16 : 64;
            doneSoFar = 0;
            steps = 0;
            snapshotDue = 0;
            post({ type: "ready", warnings: Array.from(sim.warnings()), total: totalRun });
            break;
          case "run":
          case "resume":
            if (sim && state !== "running") {
              state = "running";
              loop = drive();
            }
            break;
          case "pause":
            if (state === "running") {
              state = "paused";
              flush();
            }
            break;
          case "stop": {
            const done = sim ? doneSoFar : 0;
            state = "idle";
            flush();
            free();
            post({ type: "stopped", done, total: totalRun });
            break;
          }
        }
      } catch (e) {
        fail(e);
      }
    },
    get state() {
      return state;
    },
    get idle() {
      return loop;
    },
  };
}

if (typeof WorkerGlobalScope !== "undefined" && self instanceof WorkerGlobalScope) {
  // Listen before the first await. The page posts "init" as soon as it has
  // created the worker, and a message delivered while the engine is still
  // loading is dropped if no handler is set yet: the run then never starts.
  const early = [];
  self.onmessage = (e) => early.push(e.data);
  const wasm = await import("./pkg/lindhard_wasm.js");
  await wasm.default();
  const c = createController(wasm, (m) => self.postMessage(m));
  self.onmessage = (e) => c.handle(e.data);
  for (const m of early) c.handle(m);
}
