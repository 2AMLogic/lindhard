// Pure data-shaping for electron and dynamic runs of an input file: no DOM, so
// the Node tests cover it. `file_run.js` draws what these functions return.
//
// Inputs are the `ElectronReport` JSON of `ElectronSimulation.report_json()`
// (lindhard/src/tally/electron/report.rs) and the tables of
// `DynamicSimulation.snapshot_json()` (lindhard/src/ion/dynamic/table.rs).

const NM = 1e9;

// Which engine an input file is for, by its section headers: "electron",
// "dynamic", or null (a static ion run, which the form handles).
export function detectEngine(toml) {
  if (/^[ \t]*\[\[?[ \t]*electron[ \t]*[.\]]/m.test(toml)) return "electron";
  if (/^[ \t]*\[[ \t]*dynamic[ \t]*[.\]]/m.test(toml)) return "dynamic";
  return null;
}

// The files to register with the engine: {path: bytes}. A browser gives a
// chosen file's name only, while the input may name it by a path, so a file is
// registered under its name and under every quoted string of the input that
// ends in "/<name>" (or "\<name>").
export function matchDataFiles(toml, files) {
  const quoted = [...toml.matchAll(/"([^"\r\n]*)"|'([^'\r\n]*)'/g)].map((m) => m[1] ?? m[2]);
  const out = {};
  for (const [name, bytes] of Object.entries(files)) {
    out[name] = bytes;
    for (const q of quoted) if (q.split(/[/\\]/).pop() === name) out[q] = bytes;
  }
  return out;
}

// True if the input or one of its data files says it is synthetic.
export function isSynthetic(toml, files = {}) {
  const text = [toml, ...Object.values(files).map((b) => new TextDecoder().decode(b))];
  return text.some((t) => /synthetic/i.test(t));
}

// ---- plots -----------------------------------------------------------------

const tidy = (x) => Number(x.toPrecision(12));

// A step-function series over bins [edges[i], edges[i + 1]).
function stepSeries(label, lo, hi, y, style, extra = {}) {
  const counts = y.map((v) => Math.abs(v));
  return { label, kind: "hist", style, y, bins: { lo, hi, counts, underflow: 0, overflow: 0, total: lo.length }, ...extra };
}

// A line through the points (x[i], y[i]).
const lineSeries = (label, x, y, style, extra = {}) => stepSeries(label, x, x, y, style, { line: true, ...extra });

function plot(id, title, xLabel, yLabel, series, note, extra = {}) {
  const min = Math.min(0, ...series.flatMap((s) => s.y));
  const rows = series.flatMap((s) => s.y.map((y, i) => [s.label, s.bins.lo[i], s.bins.hi[i], y]));
  return {
    id, title, xLabel, yLabel, kind: "hist", series, note, markers: [], y0: min, integer: false,
    empty: series.every((s) => s.y.every((v) => !v)),
    table: { columns: ["series", "x_lo", "x_hi", "value"], rows },
    ...extra,
  };
}

// Fates of the primaries, always listing the first three.
const FATES = [
  ["stopped", "stopped"], ["escaped_front", "out front"], ["escaped_back", "out back"], ["escaped_side", "out side"],
  ["absorbed", "absorbed"], ["trapped", "trapped"], ["event_capped", "event cap"], ["polaron_trapped", "polaron"],
];

export function fatePlot(report) {
  const shown = FATES.filter(([k], i) => i < 3 || report.fates[k] > 0);
  const y = shown.map(([k]) => report.fates[k]);
  return {
    id: "e-fates", title: "Fates of the primary electrons", xLabel: "fate", yLabel: "primaries", kind: "bars",
    categories: shown.map(([, label]) => label), speciesOf: shown.map(() => 0),
    series: [{ label: "primaries", kind: "bars", style: 0, y }], empty: y.every((v) => !v),
    note: "Primaries only; secondaries are counted in the yields and the energy budget.",
    table: { columns: ["fate", "count"], rows: shown.map(([k], i) => [k, y[i]]) },
  };
}

// The depth columns of a cylindrical grid summed over radius. The flat index is
// `ir * depth.bins + ix`.
function overRadius(grid, cells, value) {
  const n = grid.depth.bins, w = (grid.depth.hi - grid.depth.lo) / n;
  const sum = new Array(n).fill(0);
  cells.forEach((c, i) => { sum[i % n] += value(c); });
  const lo = sum.map((_, i) => tidy((grid.depth.lo + i * w) * NM));
  const hi = sum.map((_, i) => tidy((grid.depth.lo + (i + 1) * w) * NM));
  return { lo, hi, sum, widthNm: w * NM };
}

// Deposited energy against depth: the depth-dose tally where the input asks
// for one, else the radial-depth grid summed over radius.
export function depthDosePlot(report) {
  const dose = report.dose?.depth;
  let series = [], note = "This input has no depth tally: add [electron.tally.dose] or [electron.tally.cylindrical].";
  if (dose) {
    const e = dose.edges_m.map((x) => tidy(x * NM));
    series = [stepSeries("deposited energy", e.slice(0, -1), e.slice(1), dose.ev_per_nm.map((v) => v.mean), 0)];
    note = `Depth-dose tally. ${dose.outside_ev.mean.toPrecision(3)} eV per primary is deposited below the binned depth.`;
  } else if (report.deposition?.cylindrical) {
    const c = report.deposition.cylindrical;
    const g = overRadius(c.grid, c.energy_ev, (v) => v);
    series = [stepSeries("deposited energy", g.lo, g.hi, g.sum.map((v) => v / report.histories / g.widthNm), 0)];
    note = `Radius-depth grid summed over radius; ${(c.outside_ev / report.histories).toPrecision(3)} eV per primary lies outside the grid.`;
  }
  return plot("e-dose", "Deposited energy against depth", "depth (nm)", "eV per primary per nm", series, note);
}

// Where electrons stopped and where the net charge ends up, against depth.
export function chargePlot(report) {
  const c = report.charge?.cylindrical;
  if (!c) {
    return plot("e-charge", "Stopped charge against depth", "depth (nm)", "electrons per primary per nm", [],
      "This input has no depth grid: add [electron.tally.cylindrical]. The per-layer charge is in the table above.");
  }
  const per = (value) => {
    const g = overRadius(c.grid, c.cells.counts, value);
    return [g.lo, g.hi, g.sum.map((v) => v / report.histories / g.widthNm)];
  };
  const stopped = (k) => k.stopped_primary + k.stopped_secondary;
  const net = (k) => stopped(k) - k.created_by_primary - k.created_by_secondary;
  return plot("e-charge", "Stopped charge against depth", "depth (nm)", "electrons per primary per nm",
    [stepSeries("electrons stopped", ...per(stopped), 0), stepSeries("net (stopped − liberated)", ...per(net), 1)],
    "Summed over the radius of the radius-depth grid; charge outside the grid is not drawn.");
}

export const electronPlots = (report) => (report ? [fatePlot(report), depthDosePlot(report), chargePlot(report)] : []);

// Rows of the energy budget: [label, eV per primary, side]. The sources sum to
// the sinks (ElectronEnergyBudget).
export function energyBudgetRows(report) {
  const b = report.budget, n = report.histories || 1;
  return [
    ["Incident", b.incident_ev, "source"],
    ["Fermi sea (liberated electrons)", b.fermi_sea_ev, "source"],
    ["Phonons absorbed", b.phonon_absorbed_ev ?? 0, "source"],
    ["Deposited in the target", b.deposited_ev, "sink"],
    ["Escaped", b.escaped_ev, "sink"],
    ["Trapped above threshold", b.trapped_ev, "sink"],
    ["Surface barriers", b.barrier_ev, "sink"],
  ].map(([label, ev, side]) => [label, ev / n, side]);
}

// Per layer: [name, deposited eV per primary, net stopped electrons per primary].
export function layerRows(report) {
  const n = report.histories || 1;
  return (report.deposition?.per_layer_ev ?? []).map((ev, i) => {
    const c = report.charge?.per_layer?.counts?.[i];
    const net = c ? (c.stopped_primary + c.stopped_secondary - c.created_by_primary - c.created_by_secondary) / n : null;
    return [report.dose?.layers?.[i]?.name ?? `layer ${i + 1}`, ev / n, net];
  });
}

// Layer boundaries for the trajectory view, from the dose tally (none without).
export function reportSpans(report) {
  let top = 0;
  return (report?.dose?.layers ?? []).map((l, i) => {
    const bottom = l.thickness_m == null ? Infinity : top + l.thickness_m;
    const span = { name: l.name ?? `layer ${i + 1}`, top, bottom };
    top = bottom;
    return span;
  });
}

// A snapshot table as objects keyed by column name.
export const records = ({ columns, rows }) => rows.map((r) => Object.fromEntries(columns.map((c, i) => [c, r[i]])));

// Species symbols of a composition table, from its columns.
export const tableSpecies = (composition) =>
  composition.columns.filter((c) => c.startsWith("fraction_")).map((c) => c.slice("fraction_".length));

export function dynamicPlots(snapshot) {
  if (!snapshot) return [];
  const comp = records(snapshot.composition), steps = records(snapshot.steps);
  const species = tableSpecies(snapshot.composition);
  const last = steps[steps.length - 1];
  const slabs = (step) => comp.filter((r) => r.step === step);

  const composition = [];
  for (const [step, label, dashIndex] of [[last.step, "now", 0], [0, "start", 1]]) {
    if (step === 0 && label === "now") continue;
    const rows = slabs(step);
    species.forEach((s, i) => composition.push(stepSeries(`${s}, ${label}`,
      rows.map((r) => r.front_nm), rows.map((r) => r.back_nm), rows.map((r) => r[`fraction_${s}`] ?? 0), i, { dashIndex })));
  }

  const fluence = steps.map((r) => r.fluence_cm2);
  const initial = slabs(0);
  const implanted = species.filter((s) => initial.every((r) => !r[`atoms_per_cm2_${s}`]));
  const totals = new Map(); // step -> species -> atoms/cm^2
  for (const r of comp) {
    const t = totals.get(r.step) ?? totals.set(r.step, {}).get(r.step);
    for (const s of species) t[s] = (t[s] ?? 0) + r[`atoms_per_cm2_${s}`];
  }
  const retained = (implanted.length ? implanted : species).map((s) =>
    lineSeries(`${s} retained`, fluence, steps.map((r) => totals.get(r.step)?.[s] ?? 0), species.indexOf(s)));
  for (const s of species) {
    const key = `cum_re_emitted_atoms_per_cm2_${s}`;
    if (snapshot.steps.columns.includes(key)) {
      retained.push(lineSeries(`${s} re-emitted`, fluence, steps.map((r) => r[key]), species.indexOf(s), { dashIndex: 1 }));
    }
  }
  const sputtered = species.filter((s) => snapshot.steps.columns.includes(`cum_sputtered_${s}`)).map((s) =>
    lineSeries(`${s} sputtered`, fluence, steps.map((r) => r[`cum_sputtered_${s}`]), species.indexOf(s)));

  return [
    plot("d-composition", "Composition against depth", "depth (nm)", "atomic fraction", composition,
      `Solid: after step ${last.step}. Dashed: the starting target.`),
    plot("d-retained", "Retained against fluence", "fluence (ions/cm²)", "atoms/cm²", retained,
      "Atoms held in the target, summed over its slabs.", { noTrim: true }),
    plot("d-sputtered", "Sputtered against fluence", "fluence (ions/cm²)", "simulated atoms, cumulative", sputtered,
      "Counts of sputtered atoms in the simulation.", { noTrim: true }),
    plot("d-surface", "Surface and thickness against fluence", "fluence (ions/cm²)", "nm",
      [lineSeries("surface recession", fluence, steps.map((r) => r.surface_nm), 0),
        lineSeries("target thickness", fluence, steps.map((r) => r.thickness_nm), 1)],
      "The surface recedes only with dynamic.erosion.", { noTrim: true }),
  ];
}
