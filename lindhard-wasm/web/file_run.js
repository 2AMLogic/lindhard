// Electron and dynamic runs of an input file: the input panel of the simulator
// page and their results. The form in `simulator.js` only represents static ion
// setups, so these runs take the TOML as text. `simulator.js` owns the Worker;
// this module says what to run (`run(job)`) and draws what comes back.

import { appendDynamicStep, dataPaths, dynamicPlots, detectEngine, electronPlots, energyBudgetRows, layerRows, matchDataFiles, records, reportSpans, targetMaterials } from "./file_view.js";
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

const PRESET_ELF = "synthetic_plasmon_elf.toml";
const PRESETS = {
  "e-si": { file: "e_10keV_si.toml", data: [PRESET_ELF], append: DOSE(2000.0) },
  "e-resist": { file: "e_10keV_resist_on_si.toml", data: [PRESET_ELF], append: DOSE(1500.0) },
  "d-as-si": { file: "as_1keV_si_film.toml", data: [], append: "" },
};

const SYNTHETIC_NOTE = "This run uses the SYNTHETIC optical data from the electron examples. " +
  "The presets also use illustrative band parameters for resist and silicon.";

async function fetchFile(url) {
  const res = await fetch(url);
  if (!res.ok) throw new Error(`${url}: HTTP ${res.status}`);
  return res;
}

/**
 * `page`: {h, status, parseInput(text), isExampleElf(bytes), run(job), drawSpecs(specs), fitCanvas, observe(canvas),
 * colours() -> series colours}.
 */
export function fileRuns(page) {
  const { h } = page;
  let chosen = []; // selected Files or readable preset assets, preserving duplicate names
  let presetData = false;
  let textRevision = 0, selectionRevision = 0;
  let loadingText = false, prepared = null, inputError = "";
  const byteReads = new WeakMap();
  const opticalFiles = new WeakMap();
  let job = null; // the run on screen
  let histories = [];
  let report = null, snapshot = null;

  function bytesOf(file) {
    if (!byteReads.has(file)) byteReads.set(file, file.arrayBuffer().then((b) => new Uint8Array(b)));
    return byteReads.get(file);
  }

  function opticalInfo(file) {
    if (!opticalFiles.has(file)) {
      opticalFiles.set(file, bytesOf(file).then(async (bytes) => {
        // A malformed ELF gets its material-specific diagnostic from the engine.
        const elf = await page.parseInput(new TextDecoder().decode(bytes)).catch(() => null);
        return { source: elf?.provenance, synthetic: page.isExampleElf(bytes) };
      }));
    }
    return opticalFiles.get(file);
  }

  function showSources(id, sources) {
    const panel = $(id);
    panel.hidden = !sources.length;
    panel.querySelector("ul").replaceChildren(...sources.map((source) => h("li", {}, source)));
  }

  $("file-synthetic").textContent = SYNTHETIC_NOTE;

  // Invalidate the runnable job immediately whenever any input changes.
  // Read only bound files (a selected directory can hold unrelated files).
  async function prepare() {
    const revision = ++selectionRevision;
    prepared = null;
    inputError = "";
    $("file-run").disabled = true;
    const toml = $("file-text").value;
    const directory = chosen[0]?.webkitRelativePath?.split("/")[0];
    $("file-data-list").textContent = directory ? `Data folder: ${directory}.`
      : chosen.length ? `Data files: ${chosen.map((f) => f.name).join(", ")}.` : "No data files.";
    $("file-synthetic").hidden = true;
    showSources("file-sources", []);
    if (loadingText || !toml.trim()) return;

    try {
      const input = await page.parseInput(toml);
      if (revision !== selectionRevision) return;
      const engine = detectEngine(input);
      if (!engine) throw new Error("This input has no [electron] or [dynamic] section. Load a static ion file into the form under Input file.");
      const materials = targetMaterials(input);
      const bindings = matchDataFiles(dataPaths(input), chosen);
      const files = Object.fromEntries(await Promise.all(Array.from(bindings,
        async ([path, file]) => [path, await bytesOf(file)])));
      const sources = [];
      let synthetic = false;
      for (const [name, material] of materials) {
        const file = bindings.get(material.optical_elf);
        const optical = file && await opticalInfo(file);
        if (optical?.synthetic) synthetic = true;
        if (typeof optical?.source === "string") sources.push(`${name} optical ELF — ${optical.source}`);
        if (typeof material.band?.provenance === "string") sources.push(`${name} band — ${material.band.provenance}`);
      }
      if (revision !== selectionRevision) return;
      $("file-synthetic").hidden = !synthetic;
      showSources("file-sources", sources);
      prepared = {
        engine, synthetic, sources,
        init: { type: "init", engine, toml, files, recordHistories: RECORDED_ELECTRONS, maxPoints: MAX_ELECTRON_POINTS },
      };
    } catch (e) {
      if (revision !== selectionRevision) return;
      inputError = e.message;
    }
    $("file-run").disabled = false;
  }

  // A preset and either TOML picker all replace the document. A manual edit
  // also invalidates an outstanding read. Data selections are independent.
  async function readInput(read, apply, label) {
    const revision = ++textRevision;
    loadingText = true;
    prepare();
    try {
      const value = await read();
      if (revision === textRevision) apply(value);
    } catch (e) {
      if (revision === textRevision) page.status(`${label} was not loaded: ${e.message}`, true);
    } finally {
      if (revision === textRevision) {
        loadingText = false;
        prepare();
      }
    }
  }

  function setText(text) {
    if (presetData) chosen = [];
    presetData = false;
    $("file-text").value = text;
  }

  function loadPreset(key) {
    const p = PRESETS[key];
    chosen = p.data.map((name) => ({ name, arrayBuffer: async () => (await fetchFile(name)).arrayBuffer() }));
    presetData = true;
    for (const id of ["file-data", "file-folder", "file-toml", "file-text"]) $(id).value = "";
    return readInput(async () => (await fetchFile(p.file)).text(), (toml) => {
      $("file-text").value = toml + p.append;
      page.status(`${p.file} loaded; press Run input file.`);
    }, p.file);
  }

  for (const b of document.querySelectorAll("[data-file-preset]")) b.addEventListener("click", () => loadPreset(b.dataset.filePreset));
  $("file-toml").addEventListener("change", (e) => {
    const file = e.target.files[0];
    if (file) {
      setText("");
      readInput(() => file.text(), setText, file.name);
    }
  });
  for (const [id, other] of [["file-data", "file-folder"], ["file-folder", "file-data"]]) {
    $(id).addEventListener("change", (e) => {
      chosen = [...e.target.files];
      presetData = false;
      $(other).value = "";
      prepare();
    });
  }
  $("file-text").addEventListener("input", () => {
    ++textRevision;
    loadingText = false;
    prepare();
  });
  $("file-run").addEventListener("click", () => {
    if (prepared) page.run(prepared);
    else if (inputError) page.status(inputError, true);
  });
  prepare();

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
    readInput,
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
      showSources("file-results-sources", job.sources);
      $("electron-results").hidden = !electron;
      $("file-tiles").replaceChildren();
      $("e-budget").replaceChildren();
      $("e-layers").replaceChildren();
      drawElectronTrajectories();
    },
    /** Take a result or step update from the worker. */
    take(m) {
      if (m.report) report = m.report;
      if (m.stepUpdate) snapshot = appendDynamicStep(snapshot, m.stepUpdate);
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
