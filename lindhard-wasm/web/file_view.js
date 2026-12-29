// Pure data-shaping for electron and dynamic runs of an input file: no DOM, so
// the Node tests cover it. `file_run.js` draws what these functions return.
//
// Inputs are the `ElectronReport` JSON of `ElectronSimulation.report_json()`
// (lindhard/src/tally/electron/report.rs) and the tables of
// `DynamicSimulation.snapshot_json()` (lindhard/src/ion/dynamic/table.rs).

const NM = 1e9;

// The page reads metadata from the engine's TOML parser. The worker still
// receives the original text, including the exact run seed.
export function detectEngine(input) {
  if (Object.hasOwn(input, "electron")) return "electron";
  if (Object.hasOwn(input, "dynamic")) return "dynamic";
  return null;
}

// The electron resolver reads data only for materials used by the target.
export function targetMaterials({ electron, target }) {
  const names = new Set([target?.substrate]);
  for (const regions of [target?.layers, target?.solids]) {
    if (!Array.isArray(regions)) continue;
    for (const region of regions) names.add(region?.material);
  }
  return Object.entries(electron?.materials ?? {}).filter(([name]) => names.has(name));
}

export function dataPaths(input) {
  const paths = new Set();
  for (const [, material] of targetMaterials(input)) {
    if (typeof material?.optical_elf === "string") paths.add(material.optical_elf);
    if (typeof material?.inner_shells?.binding === "string") paths.add(material.inner_shells.binding);
  }
  return [...paths];
}

const basename = (path) => path.split(/[/\\]/).at(-1);
function relativePath(path) {
  const parts = [];
  for (const part of path.split(/[/\\]/)) {
    if (part === ".." && parts.length && parts.at(-1) !== "..") parts.pop();
    else if (part && part !== ".") parts.push(part);
  }
  return /^[/\\]/.test(path) ? null : parts.join("/");
}

// A folder selection identifies each file relative to the chosen root.
// Individual files have only a basename: both sides must be unique.
export function matchDataFiles(paths, files) {
  const matches = new Map();
  const unresolved = [];
  for (const path of paths) {
    const name = basename(path);
    const relative = relativePath(path);
    const candidates = files.filter((f) => f.webkitRelativePath
      ? f.webkitRelativePath.split("/").slice(1).join("/") === relative
      : f.name === name);
    if (candidates.length === 1 && (candidates[0].webkitRelativePath ||
        !paths.some((other) => other !== path && basename(other) === name))) {
      matches.set(path, candidates[0]);
    } else {
      unresolved.push(path);
    }
  }
  if (unresolved.length) {
    throw new Error(`Choose a matching data file for ${unresolved.join(", ")}. If filenames repeat, choose the folder containing the input's relative paths.`);
  }
  return matches;
}

// ---- plots -----------------------------------------------------------------

const tidy = (x) => Number(x.toPrecision(12));

// A step-function series over bins [edges[i], edges[i + 1]).
function stepSeries(label, lo, hi, y, style, extra = {}) {
  return { label, kind: "hist", style, y, bins: { lo, hi, underflow: 0, overflow: 0, total: lo.length }, ...extra };
}

// A line through the points (x[i], y[i]).
const lineSeries = (label, x, y, style, extra = {}) => stepSeries(label, x, x, y, style, { line: true, ...extra });

function plot(id, title, xLabel, yLabel, series, note, extra = {}) {
  let min = 0;
  let empty = true;
  const rows = [];
  for (const s of series) {
    for (const [i, y] of s.y.entries()) {
      min = Math.min(min, y);
      if (y !== 0) empty = false;
      rows.push([s.label, s.bins.lo[i], s.bins.hi[i], y]);
    }
  }
  return {
    id, title, xLabel, yLabel, kind: "hist", series, note, markers: [], y0: min, integer: false,
    empty,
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

// Both tallies use the same grid layouts. Depth is the innermost index of
// (r, depth) and the outermost index of (x, y, z).
function depthProjection(grid, histories) {
  const axis = grid.depth ?? grid.x;
  const width = (axis.hi - axis.lo) / axis.bins;
  const edges = Array.from({ length: axis.bins + 1 }, (_, i) => tidy((axis.lo + i * width) * NM));
  const lo = edges.slice(0, -1), hi = edges.slice(1);
  const depthIndex = grid.depth
    ? (i) => i % axis.bins
    : (i) => Math.floor(i / (grid.y.bins * grid.z.bins));
  return {
    description: grid.x ? "Cartesian grid summed over y and z" : "Radius-depth grid summed over radius",
    series(label, cells, value, style) {
      const sum = new Array(axis.bins).fill(0);
      cells.forEach((cell, i) => { sum[depthIndex(i)] += value(cell); });
      return stepSeries(label, lo, hi, sum.map((v) => v / (histories * width * NM)), style);
    },
  };
}

// VoxelReport contains only occupied voxels, each with an explicit [x, y, z] index.
const voxelEnergy = (cell) => cell.electronic_ev + cell.lattice_ev + cell.rest_ev;

function voxelDepthSeries({ grid, voxels }, histories) {
  const bins = grid.dims[0], width = grid.spacing_m[0];
  const sums = new Map();
  for (const { index: [x], cell } of voxels) {
    sums.set(x, (sums.get(x) ?? 0) + voxelEnergy(cell));
  }

  let boundaries;
  if (bins <= 65536) {
    boundaries = Array.from({ length: bins + 1 }, (_, i) => i);
  } else {
    // A sparse grid can have billions of depths. Keep every occupied bin at
    // its original width and represent each empty stretch by one zero interval.
    const ends = new Set([0, bins]);
    for (const x of sums.keys()) {
      ends.add(x);
      ends.add(x + 1);
    }
    boundaries = [...ends].sort((a, b) => a - b);
  }
  const edges = boundaries.map((i) => tidy((grid.origin_m[0] + i * width) * NM));
  const values = boundaries.slice(0, -1).map((i) => (sums.get(i) ?? 0) / (histories * width * NM));
  return stepSeries("deposited energy", edges.slice(0, -1), edges.slice(1), values, 0);
}

// Prefer the dedicated depth-dose tally, then cylindrical, Cartesian and voxel grids.
export function depthDosePlot(report) {
  const dose = report.dose?.depth;
  const tally = report.deposition?.cylindrical ?? report.deposition?.cartesian;
  const outsideNote = (ev) => `${(ev / report.histories).toPrecision(3)} eV per primary lies outside the grid.`;
  let series = [], note = "To record deposition against depth, add [electron.tally.cylindrical], [electron.tally.cartesian] or [electron.tally.voxel].";
  if (dose) {
    const e = dose.edges_m.map((x) => tidy(x * NM));
    series = [stepSeries("deposited energy", e.slice(0, -1), e.slice(1), dose.ev_per_nm.map((v) => v.mean), 0)];
    note = `Depth-dose tally. ${dose.outside_ev.mean.toPrecision(3)} eV per primary is deposited below the binned depth.`;
  } else if (tally) {
    const projection = depthProjection(tally.grid, report.histories);
    series = [projection.series("deposited energy", tally.energy_ev, (v) => v, 0)];
    note = `${projection.description}. ${outsideNote(tally.outside_ev)}`;
  } else if (report.voxel) {
    series = [voxelDepthSeries(report.voxel, report.histories)];
    note = `Voxel grid summed over y and z. ${outsideNote(voxelEnergy(report.voxel.outside))}`;
    if (series[0].y.length < report.voxel.grid.dims[0]) note += " Consecutive empty depth bins share a zero interval.";
  }
  return plot("e-dose", "Deposited energy against depth", "depth (nm)", "eV per primary per nm", series, note);
}

// Where electrons stopped and where the net charge ends up, against depth.
export function chargePlot(report) {
  const c = report.charge?.cylindrical ?? report.charge?.cartesian;
  if (!c) {
    return plot("e-charge", "Stopped charge against depth", "depth (nm)", "electrons per primary per nm", [],
      "To record charge against depth, add [electron.tally.cylindrical] or [electron.tally.cartesian]. The table above gives charge by layer.");
  }
  const projection = depthProjection(c.grid, report.histories);
  const stopped = (k) => k.stopped_primary + k.stopped_secondary;
  const net = (k) => stopped(k) - k.created_by_primary - k.created_by_secondary;
  return plot("e-charge", "Stopped charge against depth", "depth (nm)", "electrons per primary per nm",
    [projection.series("electrons stopped", c.cells.counts, stopped, 0),
      projection.series("net (stopped − liberated)", c.cells.counts, net, 1)],
    `${projection.description}. The profile includes charge inside the grid.`);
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

// Accumulate one accepted step for the plots and for a partial-run download.
export function appendDynamicStep(snapshot, update) {
  if (!snapshot) return update;
  snapshot.rejected_attempts = update.rejected_attempts;
  for (const row of update.steps.rows) snapshot.steps.rows.push(row);
  for (const row of update.composition.rows) snapshot.composition.rows.push(row);
  return snapshot;
}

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
  const totals = new Map(); // step -> species -> atoms/cm^2
  for (const r of comp) {
    const t = totals.get(r.step) ?? totals.set(r.step, {}).get(r.step);
    for (const s of species) t[s] = (t[s] ?? 0) + r[`atoms_per_cm2_${s}`];
  }
  const inventory = species.map((s, i) =>
    lineSeries(`${s} slab inventory`, fluence, steps.map((r) => totals.get(r.step)?.[s] ?? 0), i));
  for (const s of species) {
    const key = `cum_re_emitted_atoms_per_cm2_${s}`;
    if (snapshot.steps.columns.includes(key)) {
      inventory.push(lineSeries(`${s} re-emitted`, fluence, steps.map((r) => r[key]), species.indexOf(s), { dashIndex: 1 }));
    }
  }
  const sputtered = species.filter((s) => snapshot.steps.columns.includes(`cum_sputtered_${s}`)).map((s) =>
    lineSeries(`${s} sputtered`, fluence, steps.map((r) => r[`cum_sputtered_${s}`]), species.indexOf(s)));

  return [
    plot("d-composition", "Composition against depth", "depth (nm)", "atomic fraction", composition,
      `Solid: after step ${last.step}. Dashed: the starting target.`),
    plot("d-retained", "Slab inventory against fluence", "fluence (ions/cm²)", "atoms/cm²", inventory,
      "Total atoms of each species in the slabs, including atoms present before implantation.", { noTrim: true }),
    plot("d-sputtered", "Sputtered against fluence", "fluence (ions/cm²)", "simulated atoms, cumulative", sputtered,
      "Counts of sputtered atoms in the simulation.", { noTrim: true }),
    plot("d-surface", "Surface and thickness against fluence", "fluence (ions/cm²)", "nm",
      [lineSeries("surface recession", fluence, steps.map((r) => r.surface_nm), 0),
        lineSeries("target thickness", fluence, steps.map((r) => r.thickness_nm), 1)],
      "The surface recedes only with dynamic.erosion.", { noTrim: true }),
  ];
}
