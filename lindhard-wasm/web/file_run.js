// Electron and dynamic runs of an input file: the input panel of the simulator
// page and their results. The form in `simulator.js` only represents static ion
// setups, so these runs take the TOML as text. `simulator.js` owns the Worker;
// this module says what to run (`run(job)`) and draws what comes back.

import { dynamicPlots, detectEngine, electronPlots, energyBudgetRows, isSynthetic, layerRows, matchDataFiles, records, reportSpans } from "./file_view.js";
import { niceTicks, reportJson } from "./plots.js";
import { anyTruncated, segmentBounds, trajectorySegments } from "./run_view.js";

const $ = (id) => document.getElementById(id);

const RECORDED_ELECTRONS = 20;
const MAX_ELECTRON_POINTS = 3000; // per history, over the primary and all its secondaries

// The shipped electron examples have no depth-dose tally; the presets add one.
const DOSE = (substrateNm) => `
# Added by the simulator page for its depth plot.
[electron.tally.dose]
depth_bins_per_layer = 40
substrate_depth_nm = ${substrateNm}
`;

const PRESETS = {
  "e-si": { file: "e_10keV_si.toml", data: ["synthetic_plasmon_elf.toml"], append: DOSE(2000.0) },
  "e-resist": { file: "e_10keV_resist_on_si.toml", data: ["synthetic_plasmon_elf.toml"], append: DOSE(1500.0) },
  "d-as-si": { file: "as_1keV_si_film.toml", data: [], append: "" },
};

const SYNTHETIC_NOTE = "SYNTHETIC data: this input uses made-up optical and band data. " +
  "It shows what a run reports, not how any real resist or silicon behaves.";

async function fetchBytes(url) {
  const res = await fetch(url);
  if (!res.ok) throw new Error(`${url}: HTTP ${res.status}`);
  return new Uint8Array(await res.arrayBuffer());
}

/**
 * `page`: {h, status, run(job), drawSpecs(specs), fitCanvas, observe(canvas),
 * colours() -> series colours}.
 */
export function fileRuns(page) {
  const { h } = page;
  let presetFiles = {}; // data files that came with a preset
  let userFiles = {}; // data files the reader chose
  let job = null; // the run on screen
  let histories = [];
  let report = null, snapshot = null;

  const files = () => ({ ...presetFiles, ...userFiles });

  function describe() {
    const names = Object.keys(files());
    $("file-data-list").textContent = names.length ? `Data files: ${names.join(", ")}.` : "No data files.";
    const text = $("file-text").value;
    $("file-synthetic").hidden = !(detectEngine(text) === "electron" && isSynthetic(text, files()));
    $("file-synthetic").textContent = SYNTHETIC_NOTE;
    $("file-run").disabled = text.trim() === "";
  }

  function setText(text) {
    presetFiles = {};
    $("file-text").value = text;
    describe();
  }

  async function loadPreset(key) {
    const p = PRESETS[key];
    try {
      const [toml, ...data] = await Promise.all([p.file, ...p.data].map(fetchBytes));
      userFiles = {};
      $("file-data").value = "";
      $("file-toml").value = "";
      setText(new TextDecoder().decode(toml) + p.append);
      presetFiles = Object.fromEntries(p.data.map((name, i) => [name, data[i]]));
      describe();
      page.status(`${p.file} loaded; press Run input file.`);
    } catch (e) {
      page.status(`The preset could not be loaded: ${e.message}`, true);
    }
  }

  for (const b of document.querySelectorAll("[data-file-preset]")) b.addEventListener("click", () => loadPreset(b.dataset.filePreset));
  $("file-toml").addEventListener("change", async (e) => {
    const f = e.target.files[0];
    if (f) setText(await f.text());
  });
  $("file-data").addEventListener("change", async (e) => {
    const chosen = [...e.target.files];
    userFiles = Object.fromEntries(await Promise.all(chosen.map(async (f) => [f.name, new Uint8Array(await f.arrayBuffer())])));
    describe();
  });
  $("file-text").addEventListener("input", describe);
  $("file-run").addEventListener("click", () => {
    const toml = $("file-text").value;
    const engine = detectEngine(toml);
    if (!engine) {
      page.status("This input has no [electron] or [dynamic] section. Load a static ion file into the form under Input file.", true);
      return;
    }
    const data = engine === "electron" ? matchDataFiles(toml, files()) : {};
    page.run({
      engine, synthetic: engine === "electron" && isSynthetic(toml, files()),
      init: { type: "init", engine, toml, files: data, recordHistories: RECORDED_ELECTRONS, maxPoints: MAX_ELECTRON_POINTS },
    });
  });
  describe();

  // ---- results ---------------------------------------------------------------

  const fmt = (x) => {
    if (x == null || !Number.isFinite(x)) return "–";
    return Math.abs(x) >= 1e7 ? x.toExponential(3) : String(Number(x.toPrecision(4)));
  };
  const tile = (label, value) => h("div", { className: "tile" }, h("span", { className: "lbl" }, label), h("span", { className: "val" }, value));
  const table = (id, caption, head, rows) => $(id).replaceChildren(
    h("caption", {}, caption),
    h("thead", {}, h("tr", {}, ...head.map((t) => h("th", { scope: "col" }, t)))),
    h("tbody", {}, ...rows.map((r) => h("tr", {}, ...r.map((v) => h("td", {}, v))))),
  );

  function drawElectronTrajectories() {
    const cv = $("e-traj");
    const size = page.fitCanvas(cv);
    if (!size || job?.engine !== "electron") return;
    const { w: W, h: H } = size;
    const ctx = cv.getContext("2d");
    const css = getComputedStyle(document.documentElement);
    const bg = css.getPropertyValue("--bg").trim() || "#000", muted = css.getPropertyValue("--muted").trim() || "#888";
    const [primary, secondary] = page.colours();
    const segs = trajectorySegments(histories, { view: "side", cascades: $("e-secondaries").checked });
    const L = 50, R = 12, T = 20, B = 30;
    const pw = Math.max(W - L - R, 1), ph = Math.max(H - T - B, 1);
    const bd = segmentBounds(segs, "side", pw / ph);
    const sx = (u) => L + ((u - bd.u0) / (bd.u1 - bd.u0)) * pw;
    const sy = (v) => T + ((v - bd.v0) / (bd.v1 - bd.v0)) * ph;
    ctx.setLineDash([]);
    ctx.globalAlpha = 1;
    ctx.fillStyle = bg;
    ctx.fillRect(0, 0, W, H);
    ctx.font = "12px system-ui, sans-serif";
    ctx.lineWidth = 1;
    ctx.strokeStyle = muted;
    ctx.fillStyle = muted;
    ctx.textAlign = "left";
    for (const l of reportSpans(report)) {
      const x = sx(l.top);
      if (x > W - R) continue;
      ctx.beginPath(); ctx.moveTo(x, T); ctx.lineTo(x, T + ph); ctx.stroke();
      ctx.fillText(l.name, x + 4, T + 12);
    }
    ctx.beginPath(); ctx.moveTo(L, T); ctx.lineTo(L, T + ph); ctx.lineTo(L + pw, T + ph); ctx.stroke();
    ctx.textAlign = "center";
    for (const t of niceTicks(bd.u0 * 1e9, bd.u1 * 1e9, Math.max(Math.floor(pw / 80), 2))) ctx.fillText(String(t), sx(t * 1e-9), T + ph + 16);
    ctx.fillText("depth (nm)", L + pw / 2, H - 4);
    ctx.textAlign = "right";
    for (const t of niceTicks(bd.v0 * 1e9, bd.v1 * 1e9, Math.max(Math.floor(ph / 40), 2))) ctx.fillText(String(t), L - 7, sy(t * 1e-9) + 4);
    if (job.synthetic) ctx.fillText("SYNTHETIC data", W - R, 14);
    ctx.textAlign = "left";
    ctx.save();
    ctx.beginPath(); ctx.rect(L, T, pw, ph); ctx.clip();
    // Secondaries first, so that the primaries are on top.
    for (const isPrimary of [false, true]) {
      ctx.strokeStyle = isPrimary ? primary : secondary;
      ctx.lineWidth = isPrimary ? 2 : 0.8;
      ctx.globalAlpha = isPrimary ? 1 : 0.55;
      ctx.setLineDash(isPrimary ? [] : [6, 3]);
      ctx.beginPath();
      for (const s of segs) {
        if ((s.generation === 0) !== isPrimary) continue;
        ctx.moveTo(sx(s.a[0]), sy(s.a[1]));
        ctx.lineTo(sx(s.b[0]), sy(s.b[1]));
      }
      ctx.stroke();
    }
    ctx.restore();
    const n = histories.length;
    $("e-traj-note").textContent = n === 0 ? `The first ${RECORDED_ELECTRONS} histories are recorded.`
      : `${n} recorded histor${n === 1 ? "y" : "ies"}, ${segs.length} segments; y down.` +
        (anyTruncated(histories) ? " Some histories were cut at their point limit, so some paths are missing." : "");
  }
  $("e-secondaries").addEventListener("change", drawElectronTrajectories);
  page.observe($("e-traj"));

  const specs = (list) => list.map((s) => ({ ...s, container: "file-plots", title: job.synthetic ? `${s.title} (synthetic data)` : s.title }));

  function drawElectron() {
    if (!report) return;
    const y = report.yields;
    $("file-tiles").replaceChildren(
      tile("Primaries done", String(report.histories)),
      tile("Backscatter yield η", fmt(y.backscatter_eta)),
      tile("Secondary yield δ", fmt(y.secondary_delta)),
      tile("Total yield σ", fmt(y.total_sigma)),
    );
    table("e-budget", "Energy budget, eV per primary (sources sum to sinks)", ["Term", "Side", "eV"],
      energyBudgetRows(report).map(([label, ev, side]) => [label, side, fmt(ev)]));
    table("e-layers", "By layer, per primary", ["Layer", "Deposited (eV)", "Net stopped electrons"],
      layerRows(report).map(([name, ev, net]) => [name, fmt(ev), fmt(net)]));
    page.drawSpecs(specs(electronPlots(report)));
    drawElectronTrajectories();
  }

  function drawDynamic() {
    if (!snapshot) return;
    const rows = records(snapshot.steps);
    const last = rows[rows.length - 1];
    $("file-tiles").replaceChildren(
      tile("Fluence steps", String(last.step)),
      tile("Fluence (ions/cm²)", fmt(last.fluence_cm2)),
      tile("Sputter yield (atoms/ion)", fmt(last.sputter_yield)),
      tile("Surface recession (nm)", fmt(last.surface_nm)),
    );
    page.drawSpecs(specs(dynamicPlots(snapshot)));
  }

  const draw = () => (job?.engine === "electron" ? drawElectron() : drawDynamic()); // both draw nothing without data
  let queued = false;
  const queueDraw = () => {
    if (queued) return;
    queued = true;
    requestAnimationFrame(() => { queued = false; draw(); });
  };

  return {
    /** Put a `[electron]` or `[dynamic]` file loaded elsewhere into the panel. */
    load(text) {
      $("file-runs").open = true;
      setText(text);
    },
    /** Clear the results for the run `next`. */
    begin(next) {
      job = next;
      histories = [];
      report = snapshot = null;
      const electron = job.engine === "electron";
      $("file-title").textContent = electron
        ? "Electron run of the input file. ± errors and every tally are in the downloadable report."
        : "Dynamic run of the input file: the target composition is updated after each fluence step.";
      $("file-results-synthetic").hidden = !job.synthetic;
      $("file-results-synthetic").textContent = SYNTHETIC_NOTE;
      $("electron-results").hidden = !electron;
      $("file-tiles").replaceChildren();
      $("e-budget").replaceChildren();
      $("e-layers").replaceChildren();
      drawElectronTrajectories();
    },
    /** Take a `progress` or `finished` message of the worker. */
    take(m) {
      if (m.report) report = m.report;
      if (m.snapshot) snapshot = m.snapshot;
      if (m.trajectories) histories.push(...m.trajectories);
      if (m.type === "finished") draw();
      else queueDraw();
    },
    flush: draw,
    /** Forget the run, so a redraw still queued for it draws nothing. */
    end() {
      job = null;
      report = snapshot = null;
    },
    get download() {
      const data = job?.engine === "electron" ? report : snapshot;
      if (!data) return null;
      return { name: job.synthetic ? "lindhard-synthetic-report.json" : "lindhard-report.json", text: reportJson(data) };
    },
    redraw: drawElectronTrajectories,
  };
}
