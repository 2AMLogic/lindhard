// 2AM LOGIC // lindhard — Ion Implantation Curling / Pétanque & Range Lab
// Powered by client-side Rust -> WebAssembly Monte Carlo BCA (lindhard-wasm).

import init, { Simulation } from "../calculator/pkg/lindhard_wasm.js";
import { LindhardAudioEngine } from "./audio.js";
import { preloadScorecardOwl, renderScorecardPng } from "./scorecard.js";

const MONO = '"JetBrains Mono", "SF Mono", "Menlo", "Consolas", monospace';

// Wafer cross-section viewport bounds in nanometres:
// x = depth into wafer (vertical on screen: x < 0 is vacuum chamber, x = 0 is wafer surface)
// y = lateral coordinate across wafer (horizontal on screen: -155 .. +155 nm)
const X_MIN = -112;
const X_MAX = 188;
const Y_MIN = -155;
const Y_MAX = 155;
const PERCH_X_NM = -48;
const MAX_PULL_PX = 104;
const MIN_PULL_PX = 16;
const VOLLEY_IONS = 32;
const RECORDED_HISTORIES = 32;
const FOUL_THROW_THRESHOLD = 18;

// 5-Ion "Stone / Boule" Roster (Z = 1 -> Z = 68, 167x mass span)
const ION_BIRDS = {
  H: {
    sym: "H",
    label: "¹H⁺",
    name: "Proton",
    role: "1 u · Deep Light Bragg Stop",
    z: 1,
    mass: 1.008,
    minKev: 2.0,
    maxKev: 13.5,
    defaultKev: 6.5,
    color: "#eef8ff",
    glow: "rgba(220, 244, 255, 0.85)",
    radiusPx: 11,
  },
  B: {
    sym: "B",
    label: "¹¹B⁺",
    name: "Boron",
    role: "11 u · Wide Lateral Curl",
    z: 5,
    mass: 10.81,
    minKev: 4.0,
    maxKev: 34.0,
    defaultKev: 12.0,
    color: "#3ee0e8",
    glow: "rgba(62, 224, 232, 0.85)",
    radiusPx: 13,
  },
  P: {
    sym: "P",
    label: "³¹P⁺",
    name: "Phosphorus",
    role: "31 u · Balanced Mid-Weight",
    z: 15,
    mass: 30.97,
    minKev: 12.0,
    maxKev: 92.0,
    defaultKev: 38.0,
    color: "#ffa028",
    glow: "rgba(255, 160, 40, 0.85)",
    radiusPx: 14,
  },
  As: {
    sym: "As",
    label: "⁷⁵As⁺",
    name: "Arsenic",
    role: "75 u · Heavy Low-Straggle Stone",
    z: 33,
    mass: 74.92,
    minKev: 18.0,
    maxKev: 125.0,
    defaultKev: 58.0,
    color: "#ff7844",
    glow: "rgba(255, 120, 68, 0.85)",
    radiusPx: 16,
  },
  Er: {
    sym: "Er",
    label: "¹⁶⁷Er⁺",
    name: "Erbium",
    role: "167 u · 1.54 µm Precision Plumb",
    z: 68,
    mass: 167.26,
    minKev: 60.0,
    maxKev: 280.0,
    defaultKev: 165.0,
    color: "#e879f9",
    glow: "rgba(232, 121, 249, 0.9)",
    radiusPx: 18,
  },
};

// Shared TOML material headers for compound CMOS / photonics dielectrics
const MATERIALS_TOML = `
[materials.SiO2]
density_g_cm3 = 2.20
elements = [
  { symbol = "Si", atom_fraction = 1.0 },
  { symbol = "O", atom_fraction = 2.0, e_d_ev = 20.0, e_s_ev = 2.0 },
]

[materials.Si3N4]
density_g_cm3 = 3.17
elements = [
  { symbol = "Si", atom_fraction = 3.0 },
  { symbol = "N", atom_fraction = 4.0, e_d_ev = 20.0, e_s_ev = 2.0 },
]
`;

// 3 Handcrafted Curling / Pétanque Ends
// CSG solids listed in strict priority order (masks/spacers/layers before substrate).
const STAGES = [
  {
    id: 0,
    code: "01 // SPACER GUARD",
    shortTitle: "01 // SPACER GUARD",
    sub: "PIN (44, +12) nm · CURL UNDER SPACER",
    defaultSpotNm: -46,
    hint: "Angle ~+32° past the Si₃N₄ spacer foot to park on (44, +12) nm without clipping the 2 nm gate oxide.",
    queue: ["B", "P", "As"],
    pin: {
      x: 44,
      y: 12,
      label: "HALO PIN",
      buttonR: 8,
      innerR: 18,
      outerR: 32,
      accent: "#3ee0e8",
    },
    solids: [
      {
        id: "gate_cap",
        label: "W GATE",
        material: "W",
        lo: [-36, 8],
        hi: [-18, 66],
        fill: "#262f3f",
        stroke: "#6e7d94",
      },
      {
        id: "poly_gate",
        label: "POLY GATE",
        material: "Si",
        lo: [-18, 8],
        hi: [-4, 66],
        fill: "#1b2330",
        stroke: "#48566b",
      },
      {
        id: "gate_ox",
        label: "2 nm GATE OXIDE (FOUL)",
        material: "SiO2",
        lo: [-4, 6],
        hi: [3, 68],
        fill: "rgba(255, 77, 77, 0.26)",
        stroke: "#ff4d4d",
        keepOut: true,
        damageWeight: 3.4,
      },
      {
        id: "spacer_l",
        label: "Si₃N₄ SPACER",
        material: "Si3N4",
        lo: [-32, -14],
        hi: [0, 6],
        fill: "#192936",
        stroke: "#2aa8b0",
      },
      {
        id: "spacer_r",
        label: "Si₃N₄",
        material: "Si3N4",
        lo: [-32, 66],
        hi: [0, 84],
        fill: "#192936",
        stroke: "#2aa8b0",
      },
      {
        id: "sti_right",
        label: "STI SiO₂",
        material: "SiO2",
        lo: [0, 96],
        hi: [120, 165],
        fill: "#141c27",
        stroke: "#2d3a4b",
      },
      {
        id: "substrate",
        label: "AMORPHOUS Si",
        material: "Si",
        lo: [0, -165],
        hi: [210, 165],
        fill: "#0e131b",
        stroke: "#232a36",
      },
    ],
  },
  {
    id: 1,
    code: "02 // <100> FAST ICE",
    shortTitle: "02 // <100> FAST ICE",
    sub: "PIN (56, 0) nm · TILT ~9° TO STOP",
    defaultSpotNm: -14,
    hint: "0° glides straight down open <100> crystal rows past 300 nm! Tilt ~9° so lattice friction parks you on (56, 0) nm.",
    queue: ["P", "B", "P"],
    pin: {
      x: 56,
      y: 0,
      label: "<100> WELL PIN",
      buttonR: 8,
      innerR: 18,
      outerR: 32,
      accent: "#ffa028",
    },
    solids: [
      {
        id: "w_mask_l",
        label: "W MASK",
        material: "W",
        lo: [-28, -165],
        hi: [0, -48],
        fill: "#252e3d",
        stroke: "#6e7d94",
      },
      {
        id: "w_mask_r",
        label: "W MASK",
        material: "W",
        lo: [-28, 44],
        hi: [0, 165],
        fill: "#252e3d",
        stroke: "#6e7d94",
      },
      {
        id: "guard_ox",
        label: "GUARD OXIDE (FOUL)",
        material: "SiO2",
        lo: [0, 48],
        hi: [16, 132],
        fill: "rgba(255, 77, 77, 0.24)",
        stroke: "#ff4d4d",
        keepOut: true,
        damageWeight: 3.2,
      },
      {
        id: "crystal_si",
        label: "<100> CRYSTAL Si",
        material: "Si",
        lo: [0, -165],
        hi: [210, 165],
        fill: "#0d131c",
        stroke: "#2aa8b0",
        isCrystal: true,
      },
    ],
  },
  {
    id: 2,
    code: "03 // Er BUTTON",
    shortTitle: "03 // 1.54 µm ERBIUM BUTTON",
    sub: "PIN (60, 0) nm · Si₃N₄ MODE CORE",
    defaultSpotNm: 0,
    hint: "Drop heavy ¹⁶⁷Er⁺ through the W aperture & 26 nm SiO₂ cap onto the 1.54 µm mode center (60, 0) nm.",
    queue: ["B", "Er", "Er"],
    pin: {
      x: 60,
      y: 0,
      label: "1.54 µm MODE PIN",
      buttonR: 8,
      innerR: 18,
      outerR: 32,
      accent: "#e879f9",
      isErbium: true,
    },
    solids: [
      {
        id: "w_aperture_l",
        label: "W APERTURE",
        material: "W",
        lo: [-24, -165],
        hi: [0, -34],
        fill: "#262f3f",
        stroke: "#6e7d94",
      },
      {
        id: "w_aperture_r",
        label: "W APERTURE",
        material: "W",
        lo: [-24, 34],
        hi: [0, 165],
        fill: "#262f3f",
        stroke: "#6e7d94",
      },
      {
        id: "cladding_l",
        label: "SIDEWALL CLAD (FOUL)",
        material: "SiO2",
        lo: [26, -72],
        hi: [88, -34],
        fill: "rgba(255, 77, 77, 0.22)",
        stroke: "#ff4d4d",
        keepOut: true,
        damageWeight: 2.6,
      },
      {
        id: "cladding_r",
        label: "SIDEWALL CLAD (FOUL)",
        material: "SiO2",
        lo: [26, 34],
        hi: [88, 72],
        fill: "rgba(255, 77, 77, 0.22)",
        stroke: "#ff4d4d",
        keepOut: true,
        damageWeight: 2.6,
      },
      {
        id: "top_clad",
        label: "SiO₂ CAP (26 nm)",
        material: "SiO2",
        lo: [0, -165],
        hi: [26, 165],
        fill: "#131b26",
        stroke: "#2d3a4b",
      },
      {
        id: "wg_core",
        label: "Si₃N₄ CORE",
        material: "Si3N4",
        lo: [26, -34],
        hi: [88, 34],
        fill: "#1a1730",
        stroke: "#e879f9",
      },
      {
        id: "box_oxide",
        label: "SiO₂ BOX",
        material: "SiO2",
        lo: [26, -165],
        hi: [96, 165],
        fill: "#111822",
        stroke: "#232a36",
      },
      {
        id: "si_slab",
        label: "Si SLAB",
        material: "Si",
        lo: [96, -165],
        hi: [210, 165],
        fill: "#0d121a",
        stroke: "#232a36",
      },
    ],
  },
];

const audio = new LindhardAudioEngine();

const state = {
  wasmReady: false,
  mode: "game",
  started: false,
  stageIdx: 0,
  seed: 0x1963,
  shotCounter: 0,
  sandbox: false,
  beamSpotNm: STAGES[0].defaultSpotNm,
  // Stone queue entries: [{ sym, spent }]
  birds: [],
  loadedIdx: 0,
  // Current slingshot aim state
  aim: {
    dragging: false,
    draggingRail: false,
    pullDxPx: 0,
    pullDyPx: 0,
    angleDeg: 0,
    energyKev: ION_BIRDS.B.defaultKev,
    power01: 0.32,
  },
  // Parked throw records on the current End:
  // [{ num, bird, energyKev, angleDeg, stoppedCount, cx, cy, centroidDist, closestIon, closestIonDist, inOuter, inInner, inButton, fouled }]
  throws: [],
  damagePct: 0,
  score: 0,
  stars: 0,
  stageDone: false,
  stageCleared: false,
  // Animated bursts & stopped ions on canvas
  bursts: [],
  activeBurst: null,
  stoppedDots: [],
  lastShotStats: {
    summary: "—",
    rpNm: 0,
    backscatterPct: 0,
  },
  labResult: null,
  owlImage: null,
};

const el = {};

function bindDom() {
  const ids = [
    "topbar-owl",
    "bench-owl",
    "res-owl",
    "tab-game",
    "tab-lab",
    "tab-about",
    "panel-game",
    "panel-lab",
    "panel-about",
    "btn-audio-toggle",
    "hud-score",
    "hud-stars",
    "hud-stage",
    "hud-stage-sub",
    "hud-ion",
    "hud-ion-mass",
    "hud-beam",
    "hud-angle",
    "hud-pockets",
    "hud-shots-left",
    "hud-pocket-bar",
    "hud-fault-lamp",
    "game-canvas",
    "stage-toast",
    "start-overlay",
    "btn-start-game",
    "result-overlay",
    "res-banner",
    "res-score",
    "res-stars",
    "res-stage-name",
    "res-seed-tag",
    "btn-next-or-retry",
    "btn-next-label",
    "btn-retry-stage",
    "res-pockets",
    "res-rp",
    "res-backscatter",
    "res-damage",
    "btn-share-link-overlay",
    "btn-share-png-overlay",
    "stage-buttons",
    "bird-queue",
    "chk-sandbox",
    "beam-spot-slider",
    "btn-reset-stage",
    "btn-copy-link",
    "btn-download-png",
    "lab-ion",
    "lab-target",
    "lab-energy",
    "val-lab-energy",
    "lab-tilt",
    "val-lab-tilt",
    "lab-ions",
    "val-lab-ions",
    "btn-run-lab",
    "lab-kpi-rp",
    "lab-kpi-drp",
    "lab-kpi-lat",
    "lab-kpi-stopped",
    "lab-kpi-eta",
    "lab-kpi-sputter",
    "lab-status",
    "lab-traj-canvas",
    "lab-hist-canvas",
    "btn-about-play",
    "btn-about-lab",
    "btn-footer-about",
    "toast",
  ];
  for (const id of ids) {
    el[id] = document.getElementById(id);
  }
}

let toastTimer = null;
function showToast(msg) {
  if (!el.toast) return;
  el.toast.textContent = msg;
  el.toast.classList.remove("hidden");
  if (toastTimer) clearTimeout(toastTimer);
  toastTimer = setTimeout(() => el.toast.classList.add("hidden"), 2300);
}

let stageToastTimer = null;
function showStageToast(msg) {
  if (!el["stage-toast"]) return;
  el["stage-toast"].textContent = msg;
  el["stage-toast"].classList.remove("hidden");
  if (stageToastTimer) clearTimeout(stageToastTimer);
  stageToastTimer = setTimeout(() => el["stage-toast"].classList.add("hidden"), 3400);
}

function setOwlState(s) {
  for (const k of ["topbar-owl", "bench-owl", "res-owl"]) {
    if (el[k]) el[k].dataset.owlState = s;
  }
}

function currentStage() {
  return STAGES[state.stageIdx] || STAGES[0];
}

function currentBirdSpec() {
  const item = state.birds[state.loadedIdx];
  const sym = item ? item.sym : "B";
  return ION_BIRDS[sym] || ION_BIRDS.B;
}

function seedHex() {
  return `0x${(state.seed >>> 0).toString(16).toUpperCase().padStart(4, "0")}`;
}

// Coordinate transforms between wafer (x_nm = depth, y_nm = lateral) and canvas pixels
function getViewport(canvas) {
  const W = canvas.width;
  const H = canvas.height;
  const padL = 44;
  const padR = 24;
  const padT = 28;
  const padB = 26;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;
  const scaleHoriz = plotW / (Y_MAX - Y_MIN);
  const scaleVert = plotH / (X_MAX - X_MIN);
  return {
    W,
    H,
    padL,
    padR,
    padT,
    padB,
    plotW,
    plotH,
    scaleHoriz,
    scaleVert,
    toPx(xNm, yNm) {
      return [
        padL + ((yNm - Y_MIN) / (Y_MAX - Y_MIN)) * plotW,
        padT + ((xNm - X_MIN) / (X_MAX - X_MIN)) * plotH,
      ];
    },
    toNm(px, py) {
      return [
        X_MIN + ((py - padT) / plotH) * (X_MAX - X_MIN),
        Y_MIN + ((px - padL) / plotW) * (Y_MAX - Y_MIN),
      ];
    },
  };
}

// Raycast straight vacuum flight from (x0, y0) along unit (dx, dy) into the CSG solid list
function raycastFirstSolid(stage, x0, y0, dx, dy) {
  const candidates = [];
  for (const s of stage.solids) {
    const [lx, ly] = s.lo;
    const [hx, hy] = s.hi;
    let tmin = 0;
    let tmax = 1e6;

    if (Math.abs(dx) < 1e-9) {
      if (x0 < lx || x0 > hx) continue;
    } else {
      const tx1 = (lx - x0) / dx;
      const tx2 = (hx - x0) / dx;
      tmin = Math.max(tmin, Math.min(tx1, tx2));
      tmax = Math.min(tmax, Math.max(tx1, tx2));
    }

    if (Math.abs(dy) < 1e-9) {
      if (y0 < ly || y0 > hy) continue;
    } else {
      const ty1 = (ly - y0) / dy;
      const ty2 = (hy - y0) / dy;
      tmin = Math.max(tmin, Math.min(ty1, ty2));
      tmax = Math.min(tmax, Math.max(ty1, ty2));
    }

    if (tmax > tmin + 1e-5 && tmin >= 0) {
      candidates.push(tmin);
    }
  }

  if (candidates.length === 0) return null;
  candidates.sort((a, b) => a - b);

  for (const t of candidates) {
    const xTest = x0 + (t + 0.03) * dx;
    const yTest = y0 + (t + 0.03) * dy;
    const owner = stage.solids.find(
      (s) =>
        xTest >= s.lo[0] &&
        xTest <= s.hi[0] &&
        yTest >= s.lo[1] &&
        yTest <= s.hi[1]
    );
    if (owner) {
      return {
        xHit: x0 + t * dx,
        yHit: y0 + t * dy,
        xEntry: xTest,
        yEntry: yTest,
        solid: owner,
      };
    }
  }
  return null;
}

// Build exact lindhard TOML for a 32-ion curling throw on the current End
function buildStageToml(stage, hitSolid, ionSym, energyKev, angleDeg, runSeed) {
  const energyEv = Math.max(250.0, energyKev * 1000.0);
  const tiltDeg = Math.min(84.0, Math.abs(angleDeg));
  const isCrystalHit = Boolean(hitSolid && hitSolid.isCrystal);
  // Real CMOS fabs twist <100> wafers by 22.5° azimuth so a ~7-9° tilt avoids {001} planar channeling too.
  const azimuthDeg = isCrystalHit
    ? angleDeg >= 0
      ? 22.5
      : 202.5
    : angleDeg >= 0
      ? 0.0
      : 180.0;
  const recoilCutoffEv = Math.max(25.0, Math.round(energyEv * 0.035));

  let targetSection = "";
  let energiesSection = `[physics.energies.Si]\ne_d_ev = 15.0\n`;

  if (isCrystalHit) {
    targetSection = `
[target]
substrate = "Si"

[[crystal]]
layers = [0]
preset = "Si"
normal = [0, 0, 1]
reference = [0, 1, 0]
`;
  } else {
    let minX = Infinity;
    let minY = Infinity;
    let maxY = -Infinity;
    let hasW = false;
    let solidsToml = "";
    for (const s of stage.solids) {
      minX = Math.min(minX, s.lo[0]);
      minY = Math.min(minY, s.lo[1]);
      maxY = Math.max(maxY, s.hi[1]);
      if (s.material === "W") hasW = true;
      solidsToml += `
[[target.solids]]
shape = "cuboid"
material = "${s.material}"
lo_nm = [${s.lo[0].toFixed(2)}, ${s.lo[1].toFixed(2)}, -500.0]
hi_nm = [${s.hi[0].toFixed(2)}, ${s.hi[1].toFixed(2)}, 1500.0]
`;
    }
    // Out-of-plane front-face anchor at z = 500 nm (500 nm away from the z = 0 beam plane)
    // so CsgGeometry's default scene-front-center check passes when raised masks span x < 0.
    const centerY = 0.5 * (minY + maxY);
    solidsToml += `
[[target.solids]]
shape = "cuboid"
material = "Si"
lo_nm = [${minX.toFixed(2)}, ${(centerY - 2.0).toFixed(2)}, 498.0]
hi_nm = [${(minX + 2.0).toFixed(2)}, ${(centerY + 2.0).toFixed(2)}, 502.0]
`;
    targetSection = `${MATERIALS_TOML}\n${solidsToml}`;
    if (hasW) {
      energiesSection += `[physics.energies.W]\ne_d_ev = 40.0\n`;
    }
  }

  return `
[beam]
ion = "${ionSym}"
energy_ev = ${energyEv.toFixed(1)}
tilt_deg = ${tiltDeg.toFixed(3)}
azimuth_deg = ${azimuthDeg.toFixed(1)}
[beam.divergence]
model = "gaussian"
sigma_deg = 0.55

${targetSection}

[physics]
potential = "zbl"
stopping = "lindhard-scharff"
free_path = "constant"
primary_cutoff_ev = 8.0
recoil_cutoff_ev = ${recoilCutoffEv.toFixed(1)}
follow_recoils = true

${energiesSection}

[run]
ions = ${VOLLEY_IONS}
seed = ${runSeed >>> 0}

[tally]
depth_bin_nm = 2.0
depth_bins = 120
`;
}

function resetStage(stageIndex = state.stageIdx, showBanner = false) {
  audio.stopVoice();
  audio.endPull();
  setOwlState("idle");

  state.stageIdx = Math.max(0, Math.min(STAGES.length - 1, stageIndex));
  const st = currentStage();
  state.beamSpotNm = st.defaultSpotNm;
  if (el["beam-spot-slider"]) {
    el["beam-spot-slider"].value = String(st.defaultSpotNm);
  }

  const roster = state.sandbox ? ["H", "B", "P", "As", "Er"] : st.queue;
  state.birds = roster.map((sym) => ({ sym, spent: false }));
  state.loadedIdx = 0;
  state.shotCounter = 0;

  const firstSpec = currentBirdSpec();
  state.aim.dragging = false;
  state.aim.draggingRail = false;
  state.aim.angleDeg = 0;
  state.aim.energyKev = firstSpec.defaultKev;
  state.aim.power01 =
    (firstSpec.defaultKev - firstSpec.minKev) /
    Math.max(1, firstSpec.maxKev - firstSpec.minKev);

  state.throws = [];
  state.damagePct = 0;
  state.score = 0;
  state.stars = 0;
  state.stageDone = false;
  state.stageCleared = false;
  state.bursts = [];
  state.activeBurst = null;
  state.stoppedDots = [];
  state.lastShotStats = { summary: "—", rpNm: 0, backscatterPct: 0 };

  if (el["result-overlay"]) el["result-overlay"].classList.add("hidden");

  document.querySelectorAll("#stage-buttons .stage-btn").forEach((btn) => {
    btn.classList.toggle("active", Number(btn.dataset.stage) === state.stageIdx);
  });

  renderBirdQueue();
  updateHud();
  writeHashState();

  if (showBanner) {
    showStageToast(`${st.shortTitle} — ${st.hint}`);
  }
}

function renderBirdQueue() {
  const wrap = el["bird-queue"];
  if (!wrap) return;
  wrap.innerHTML = "";
  state.birds.forEach((b, idx) => {
    const spec = ION_BIRDS[b.sym];
    const btn = document.createElement("button");
    btn.type = "button";
    btn.className = `bird-chip${idx === state.loadedIdx && !b.spent ? " loaded" : ""}${b.spent ? " spent" : ""}`;
    btn.disabled = b.spent;
    btn.title = `${spec.label} ${spec.name} (${spec.role})`;
    btn.innerHTML = `<span class="bird-dot" style="background:${spec.color};box-shadow:0 0 6px ${spec.color}"></span>${spec.label}`;
    btn.addEventListener("click", () => {
      if (b.spent || state.activeBurst) return;
      if (state.stageDone) {
        resetStage(state.stageIdx, false);
      }
      state.loadedIdx = idx;
      const sp = currentBirdSpec();
      state.aim.energyKev =
        sp.minKev + state.aim.power01 * (sp.maxKev - sp.minKev);
      renderBirdQueue();
      updateHud();
    });
    wrap.appendChild(btn);
  });
}

// Compute curling house metrics across all valid throws on the current End
function computeHouseMetrics() {
  const st = currentStage();
  const pin = st.pin;
  let bestThrow = null;
  let bestIon = null;
  let bestIonDist = Infinity;
  let totalInOuter = 0;
  let totalInInner = 0;
  let totalInButton = 0;

  for (const t of state.throws) {
    if (t.fouled || t.stoppedCount < 3) continue;
    totalInOuter += t.inOuter;
    totalInInner += t.inInner;
    totalInButton += t.inButton;
    if (!bestThrow || t.centroidDist < bestThrow.centroidDist) {
      bestThrow = t;
    }
    if (t.closestIon && t.closestIonDist < bestIonDist) {
      bestIonDist = t.closestIonDist;
      bestIon = t.closestIon;
    }
  }

  const bestCentroidDist = bestThrow ? bestThrow.centroidDist : Infinity;

  if (!bestThrow || state.damagePct >= 100) {
    state.score = 0;
    state.stars = 0;
    return {
      bestThrow,
      bestCentroidDist,
      bestIon,
      bestIonDist,
      totalInOuter,
      totalInInner,
      totalInButton,
      onHouse: false,
    };
  }

  // House ion points + centroid precision bonus + closest single boule bonus - oxide foul penalty
  const ringPoints =
    totalInButton * 40 +
    (totalInInner - totalInButton) * 18 +
    (totalInOuter - totalInInner) * 6;
  const centroidBonus = Math.max(0, Math.round(1500 - bestCentroidDist * 38));
  const singleIonBonus = Number.isFinite(bestIonDist)
    ? Math.max(0, Math.round(450 - bestIonDist * 26))
    : 0;
  const oxidePenalty = Math.round(state.damagePct * 12);

  state.score = Math.max(
    0,
    ringPoints + centroidBonus + singleIonBonus - oxidePenalty
  );

  const onHouse = bestCentroidDist <= pin.outerR || totalInOuter >= 6;
  if (!onHouse) {
    state.stars = 0;
  } else if (bestCentroidDist <= pin.buttonR + 0.5 && state.damagePct <= 25) {
    state.stars = 3;
  } else if (bestCentroidDist <= pin.innerR && state.damagePct <= 55) {
    state.stars = 2;
  } else {
    state.stars = 1;
  }

  return {
    bestThrow,
    bestCentroidDist,
    bestIon,
    bestIonDist,
    totalInOuter,
    totalInInner,
    totalInButton,
    onHouse,
  };
}

function updateHud() {
  const st = currentStage();
  const bird = currentBirdSpec();
  const m = computeHouseMetrics();

  el["hud-score"].textContent = state.score.toLocaleString("en-US");
  el["hud-stars"].textContent =
    "★".repeat(state.stars) + "☆".repeat(3 - state.stars);
  el["hud-stage"].textContent = st.code;
  el["hud-stage-sub"].textContent = st.sub;

  el["hud-ion"].textContent = bird.label;
  el["hud-ion"].style.color = bird.color;
  el["hud-ion-mass"].textContent = `${Math.round(bird.mass)} u · Z=${bird.z}`;

  el["hud-beam"].textContent = `${state.aim.energyKev.toFixed(0)} keV`;
  const sign = state.aim.angleDeg > 0.05 ? "+" : "";
  el["hud-angle"].textContent = `${sign}${state.aim.angleDeg.toFixed(1)}°`;

  el["hud-pockets"].textContent = Number.isFinite(m.bestCentroidDist)
    ? `Δ ${m.bestCentroidDist.toFixed(1)} nm`
    : "— nm";

  const rem = state.birds.filter((b) => !b.spent).length;
  el["hud-shots-left"].textContent = state.sandbox
    ? "FREE PLAY"
    : `${rem} ${rem === 1 ? "THROW" : "THROWS"} LEFT`;

  const prox01 = Number.isFinite(m.bestCentroidDist)
    ? Math.max(0, Math.min(1, 1 - m.bestCentroidDist / 48))
    : 0;
  el["hud-pocket-bar"].style.width = `${Math.round(prox01 * 100)}%`;

  const lamp = el["hud-fault-lamp"];
  lamp.className = "fault-lamp";
  if (state.stageDone) {
    if (state.stageCleared) {
      lamp.classList.add("clear");
      lamp.textContent =
        state.stageIdx < STAGES.length - 1 ? "▶ NEXT END" : "↻ PLAY AGAIN";
    } else {
      lamp.classList.add("fault");
      lamp.textContent = "↻ RETRY";
    }
  } else if (state.damagePct >= 50) {
    lamp.classList.add("warn");
    lamp.textContent = `FOULS ${state.damagePct.toFixed(0)}%`;
  } else if (Number.isFinite(m.bestCentroidDist) && m.bestCentroidDist <= st.pin.buttonR + 0.5) {
    lamp.classList.add("clear");
    lamp.textContent = "ON THE BUTTON";
  } else {
    lamp.classList.add("armed");
    lamp.textContent = "READY // THROW";
  }
}

// Execute a real Monte Carlo BCA curling throw in lindhard-wasm
function fireSlingshot() {
  if (!state.wasmReady || state.activeBurst || state.stageDone) return;
  const loaded = state.birds[state.loadedIdx];
  if (!loaded || loaded.spent) return;

  const st = currentStage();
  const bird = ION_BIRDS[loaded.sym];
  const angleRad = (state.aim.angleDeg * Math.PI) / 180;
  const dx = Math.cos(angleRad);
  const dy = Math.sin(angleRad);

  const hit = raycastFirstSolid(st, PERCH_X_NM, state.beamSpotNm, dx, dy);
  if (!hit) {
    showToast("Aim downward into the wafer");
    return;
  }

  state.shotCounter += 1;
  const runSeed =
    ((state.seed >>> 0) * 131 + state.shotCounter * 17 + state.stageIdx * 97) >>>
    0;
  const shotEnergyKev = state.aim.energyKev;
  const shotAngleDeg = state.aim.angleDeg;

  const toml = buildStageToml(
    st,
    hit.solid,
    bird.sym,
    shotEnergyKev,
    shotAngleDeg,
    runSeed
  );

  let trajObj;
  let reportObj;
  try {
    const sim = Simulation.withEntryNm(
      toml,
      hit.xEntry,
      hit.yEntry,
      0.0,
      RECORDED_HISTORIES,
      5500
    );
    sim.step(VOLLEY_IONS);
    trajObj = JSON.parse(sim.take_trajectories_json());
    reportObj = JSON.parse(sim.report_json());
  } catch (err) {
    showToast(`BCA error: ${err.message || err}`);
    return;
  }

  audio.playLaunch(bird.mass, shotEnergyKev);

  const primaryTracks = [];
  const recoilTracks = [];
  const newStopped = [];
  let keepOutPenalty = 0;

  const keepOutBoxes = st.solids.filter((s) => s.keepOut);

  for (const h of trajObj.histories || []) {
    for (const tr of h.tracks || []) {
      const ptsNm = (tr.points || []).map((p) => [p[0] * 1e9, p[1] * 1e9]);
      if (ptsNm.length === 0) continue;

      if (tr.generation === 0) {
        const endPt = ptsNm[ptsNm.length - 1];
        let renderPts = ptsNm;
        if (ptsNm.length > 90) {
          const step = Math.ceil(ptsNm.length / 80);
          renderPts = ptsNm.filter(
            (_, idx) => idx % step === 0 || idx === ptsNm.length - 1
          );
        }
        const fullPts = [
          [PERCH_X_NM, state.beamSpotNm],
          [hit.xHit, hit.yHit],
          ...renderPts,
        ];
        primaryTracks.push({
          pts: fullPts,
          end: tr.end,
          endPt,
        });

        if (tr.end === "stopped") {
          newStopped.push({
            x: endPt[0],
            y: endPt[1],
            color: bird.color,
            sym: bird.sym,
            throwNum: state.throws.length + 1,
          });
        }

        for (const ko of keepOutBoxes) {
          const hitKo = ptsNm.some(
            (pt) =>
              pt[0] >= ko.lo[0] &&
              pt[0] <= ko.hi[0] &&
              pt[1] >= ko.lo[1] &&
              pt[1] <= ko.hi[1]
          );
          if (hitKo) {
            keepOutPenalty +=
              ko.damageWeight * (0.65 + Math.log10(bird.mass + 1) * 0.75);
          }
        }
      } else if (recoilTracks.length < 120 && ptsNm.length >= 2) {
        recoilTracks.push(ptsNm);
        for (const ko of keepOutBoxes) {
          const hitKo = ptsNm.some(
            (pt) =>
              pt[0] >= ko.lo[0] &&
              pt[0] <= ko.hi[0] &&
              pt[1] >= ko.lo[1] &&
              pt[1] <= ko.hi[1]
          );
          if (hitKo) keepOutPenalty += ko.damageWeight * 0.3;
        }
      }
    }
  }

  const rpNm = (reportObj?.range?.depth?.mean || 0) * 1e9;
  const backscatterPct =
    (reportObj?.escapes?.backscatter_coefficient || 0) * 100;

  if (!state.sandbox) {
    loaded.spent = true;
  }

  state.activeBurst = {
    bird,
    shotEnergyKev,
    shotAngleDeg,
    hitIsCrystal: Boolean(hit.solid && hit.solid.isCrystal),
    rpNm,
    backscatterPct,
    primaryTracks,
    recoilTracks,
    newStopped,
    keepOutPenalty,
    startTime: performance.now(),
    durationMs: 640,
    tickPlayed: false,
  };

  renderBirdQueue();
}

function finalizeBurst(burst) {
  const st = currentStage();
  const pin = st.pin;
  const fouled = burst.keepOutPenalty >= FOUL_THROW_THRESHOLD;

  let sumX = 0;
  let sumY = 0;
  let inOuter = 0;
  let inInner = 0;
  let inButton = 0;
  let closestIon = null;
  let closestIonDist = Infinity;

  for (const dot of burst.newStopped) {
    dot.fouled = fouled;
    state.stoppedDots.push(dot);
    sumX += dot.x;
    sumY += dot.y;
    const d = Math.hypot(dot.x - pin.x, dot.y - pin.y);
    if (d <= pin.outerR) inOuter += 1;
    if (d <= pin.innerR) inInner += 1;
    if (d <= pin.buttonR) inButton += 1;
    if (d < closestIonDist) {
      closestIonDist = d;
      closestIon = dot;
    }
  }

  const stoppedCount = burst.newStopped.length;
  const cx = stoppedCount > 0 ? sumX / stoppedCount : 0;
  const cy = stoppedCount > 0 ? sumY / stoppedCount : 0;
  const centroidDist =
    stoppedCount > 0 ? Math.hypot(cx - pin.x, cy - pin.y) : Infinity;

  const throwRecord = {
    num: state.throws.length + 1,
    bird: burst.bird,
    energyKev: burst.shotEnergyKev,
    angleDeg: burst.shotAngleDeg,
    stoppedCount,
    cx,
    cy,
    centroidDist,
    closestIon,
    closestIonDist,
    inOuter,
    inInner,
    inButton,
    fouled,
  };
  state.throws.push(throwRecord);

  state.damagePct = Math.min(100, state.damagePct + burst.keepOutPenalty);

  const sign = burst.shotAngleDeg > 0.05 ? "+" : "";
  state.lastShotStats = {
    summary: `${burst.bird.label} ${burst.shotEnergyKev.toFixed(0)} keV @ ${sign}${burst.shotAngleDeg.toFixed(1)}° → ${
      fouled
        ? "FOUL"
        : Number.isFinite(centroidDist)
          ? `Δ ${centroidDist.toFixed(1)} nm`
          : "ESCAPED"
    }`,
    rpNm: burst.rpNm,
    backscatterPct: burst.backscatterPct,
  };

  state.bursts.push({
    color: fouled ? "#ff4d4d" : burst.bird.color,
    primaryTracks: burst.primaryTracks,
    recoilTracks: burst.recoilTracks,
  });
  if (state.bursts.length > 6) state.bursts.shift();

  // Advance to next stone in queue
  if (!state.sandbox) {
    const nextIdx = state.birds.findIndex((b) => !b.spent);
    if (nextIdx !== -1) {
      state.loadedIdx = nextIdx;
      const nextSpec = currentBirdSpec();
      state.aim.energyKev =
        nextSpec.minKev +
        state.aim.power01 * (nextSpec.maxKev - nextSpec.minKev);
    }
  }

  const m = computeHouseMetrics();
  const outOfStones = !state.sandbox && state.birds.every((b) => b.spent);
  const oxideDestroyed = state.damagePct >= 100;

  // Immediate curling callout for this throw
  let callout = "";
  if (fouled) {
    callout = "FOUL — CLIPPED KEEP-OUT OXIDE";
  } else if (stoppedCount < 3) {
    callout = "RICOCHET / ESCAPED — AIM INTO SILICON";
  } else if (
    burst.hitIsCrystal &&
    Math.abs(burst.shotAngleDeg) < 3.5 &&
    cx > pin.x + 65
  ) {
    callout = `CHANNELED +${Math.round(cx - pin.x)} nm DEEP — TILT ~9° TO STOP`;
  } else if (centroidDist <= pin.buttonR + 0.5) {
    callout = `ON THE BUTTON · Δ ${centroidDist.toFixed(1)} nm`;
  } else if (centroidDist <= pin.innerR) {
    callout = `IN THE HOUSE · Δ ${centroidDist.toFixed(1)} nm`;
  } else if (centroidDist <= pin.outerR) {
    callout = `BITER · Δ ${centroidDist.toFixed(1)} nm`;
  } else {
    const dxErr = cx - pin.x;
    const dyErr = cy - pin.y;
    if (Math.abs(dxErr) >= Math.abs(dyErr)) {
      callout =
        dxErr < 0
          ? `SHORT ${Math.round(Math.abs(dxErr))} nm — PULL MORE keV`
          : `HEAVY +${Math.round(dxErr)} nm — EASE OFF keV`;
    } else {
      callout =
        dyErr < 0
          ? `LEFT ${Math.round(Math.abs(dyErr))} nm — ANGLE RIGHT`
          : `RIGHT +${Math.round(dyErr)} nm — ANGLE LEFT`;
    }
  }

  if (oxideDestroyed) {
    setOwlState("damaged");
    audio.playOxideDamaged();
    openResultModal(false, "GATE OXIDE DAMAGED");
  } else if (outOfStones) {
    if (state.stars >= 3) {
      audio.playFlawless();
      openResultModal(true, "ON THE BUTTON");
    } else if (m.onHouse) {
      audio.playPocketDoped(Boolean(pin.isErbium || burst.bird.sym === "Er"));
      openResultModal(
        true,
        state.stars === 2 ? "IN THE HOUSE" : "ON THE RINGS"
      );
    } else {
      openResultModal(false, "MISSED THE HOUSE");
    }
  } else {
    if (!fouled && centroidDist <= pin.innerR) {
      audio.playPocketDoped(Boolean(pin.isErbium || burst.bird.sym === "Er"));
    }
    showStageToast(`THROW ${throwRecord.num}: ${callout}`);
  }

  renderBirdQueue();
  updateHud();
}

function openResultModal(cleared, titleText) {
  state.stageDone = true;
  state.stageCleared = cleared;
  const st = currentStage();
  const m = computeHouseMetrics();

  el["res-banner"].textContent = titleText;
  el["res-banner"].classList.toggle("failed", !cleared);
  el["res-score"].textContent = state.score.toLocaleString("en-US");
  const starGlyphs = "★".repeat(state.stars) + "☆".repeat(3 - state.stars);
  el["res-stars"].textContent =
    state.stars === 3
      ? `${starGlyphs} ON THE BUTTON`
      : state.stars === 2
        ? `${starGlyphs} IN THE HOUSE`
        : state.stars === 1
          ? `${starGlyphs} BITER`
          : `${starGlyphs} NO SCORE`;
  el["res-stage-name"].textContent = st.code;
  el["res-seed-tag"].textContent = `SEED ${seedHex()}`;

  el["res-pockets"].textContent = Number.isFinite(m.bestCentroidDist)
    ? `${m.bestCentroidDist.toFixed(1)} nm`
    : "—";
  el["res-rp"].textContent = Number.isFinite(m.bestIonDist)
    ? `${m.bestIonDist.toFixed(1)} nm`
    : "—";
  el["res-backscatter"].textContent = String(m.totalInOuter);
  el["res-damage"].textContent = `${state.damagePct.toFixed(0)}%`;
  el["res-damage"].className =
    state.damagePct >= 50 ? "spec-v red-text" : "spec-v";

  const hasNext = cleared && state.stageIdx < STAGES.length - 1;
  el["btn-next-label"].textContent = hasNext
    ? `▶ NEXT: ${STAGES[state.stageIdx + 1].code}`
    : cleared
      ? "▶ PLAY END 01"
      : "▶ RETRY END";

  el["result-overlay"].classList.remove("hidden");
  setTimeout(() => el["btn-next-or-retry"]?.focus(), 20);
}

function advanceOrRetryFromModal() {
  if (!state.stageDone) return;
  if (state.stageCleared) {
    const next = (state.stageIdx + 1) % STAGES.length;
    resetStage(next, true);
  } else {
    resetStage(state.stageIdx, false);
  }
}

// ============================================================================
// 60 FPS OSCILLOSCOPE WAFER, CURLING HOUSE & SLINGSHOT RENDERER
// ============================================================================
function drawHouseRings(ctx, vp, pin, metrics) {
  const [pinPx, pinPy] = vp.toPx(pin.x, pin.y);
  const rxOuter = pin.outerR * vp.scaleHoriz;
  const ryOuter = pin.outerR * vp.scaleVert;
  const rxInner = pin.innerR * vp.scaleHoriz;
  const ryInner = pin.innerR * vp.scaleVert;
  const rxBtn = pin.buttonR * vp.scaleHoriz;
  const ryBtn = pin.buttonR * vp.scaleVert;

  const onButton =
    Number.isFinite(metrics.bestCentroidDist) &&
    metrics.bestCentroidDist <= pin.buttonR + 0.5;

  ctx.save();

  // Outer 32 nm House Ring ("12-foot")
  ctx.fillStyle = pin.isErbium
    ? "rgba(232, 121, 249, 0.06)"
    : "rgba(62, 224, 232, 0.06)";
  ctx.strokeStyle = pin.isErbium
    ? "rgba(232, 121, 249, 0.42)"
    : "rgba(62, 224, 232, 0.42)";
  ctx.lineWidth = 1.3;
  ctx.setLineDash([5, 4]);
  ctx.beginPath();
  ctx.ellipse(pinPx, pinPy, rxOuter, ryOuter, 0, 0, Math.PI * 2);
  ctx.fill();
  ctx.stroke();
  ctx.setLineDash([]);

  // Inner 18 nm Ring ("4-foot")
  ctx.fillStyle = "rgba(255, 160, 40, 0.11)";
  ctx.strokeStyle = "rgba(255, 160, 40, 0.72)";
  ctx.lineWidth = 1.4;
  ctx.beginPath();
  ctx.ellipse(pinPx, pinPy, rxInner, ryInner, 0, 0, Math.PI * 2);
  ctx.fill();
  ctx.stroke();

  // Center 8 nm Button ("Cochonnet")
  ctx.fillStyle = pin.isErbium
    ? "rgba(232, 121, 249, 0.28)"
    : "rgba(62, 224, 232, 0.25)";
  ctx.strokeStyle = onButton ? "#ffffff" : pin.accent;
  ctx.lineWidth = onButton ? 2.4 : 1.9;
  if (onButton) {
    ctx.shadowColor = pin.accent;
    ctx.shadowBlur = 16;
  }
  ctx.beginPath();
  ctx.ellipse(pinPx, pinPy, rxBtn, ryBtn, 0, 0, Math.PI * 2);
  ctx.fill();
  ctx.stroke();
  ctx.shadowBlur = 0;

  // Crisp center Cochonnet crosshair '+'
  ctx.strokeStyle = "#ffffff";
  ctx.lineWidth = 1.5;
  ctx.beginPath();
  ctx.moveTo(pinPx - 6, pinPy);
  ctx.lineTo(pinPx + 6, pinPy);
  ctx.moveTo(pinPx, pinPy - 6);
  ctx.lineTo(pinPx, pinPy + 6);
  ctx.stroke();

  // Pin coordinate caption
  const ySign = pin.y > 0 ? "+" : "";
  ctx.font = `700 10px ${MONO}`;
  ctx.fillStyle = pin.accent;
  ctx.textAlign = "center";
  ctx.fillText(
    `${pin.label} (${pin.x}, ${ySign}${pin.y}) nm`,
    pinPx,
    pinPy + ryOuter + 13
  );
  ctx.textAlign = "left";

  ctx.restore();
}

function drawParkedMarkersAndCaliper(ctx, vp, pin, metrics) {
  const [pinPx, pinPy] = vp.toPx(pin.x, pin.y);

  // Highlight single closest stopped ion ("point boule / shot stone")
  if (metrics.bestIon) {
    const [ix, iy] = vp.toPx(metrics.bestIon.x, metrics.bestIon.y);
    ctx.save();
    ctx.strokeStyle = "#ffffff";
    ctx.lineWidth = 1.4;
    ctx.beginPath();
    ctx.arc(ix, iy, 5.2, 0, Math.PI * 2);
    ctx.stroke();
    ctx.restore();
  }

  // Laser caliper line from Cochonnet (+) to the best valid throw centroid
  if (metrics.bestThrow) {
    const bt = metrics.bestThrow;
    const [bx, by] = vp.toPx(bt.cx, bt.cy);
    ctx.save();
    ctx.strokeStyle = "#ffffff";
    ctx.lineWidth = 1.4;
    ctx.setLineDash([3, 3]);
    ctx.beginPath();
    ctx.moveTo(pinPx, pinPy);
    ctx.lineTo(bx, by);
    ctx.stroke();
    ctx.setLineDash([]);

    const mx = (pinPx + bx) * 0.5;
    const my = (pinPy + by) * 0.5 - 10;
    const tag = `Δ ${bt.centroidDist.toFixed(1)} nm`;
    ctx.font = `700 10px ${MONO}`;
    const tw = ctx.measureText(tag).width + 12;
    ctx.fillStyle = "rgba(11, 14, 19, 0.9)";
    ctx.strokeStyle = bt.bird.color;
    ctx.lineWidth = 1.2;
    ctx.beginPath();
    ctx.roundRect(mx - tw * 0.5, my - 9, tw, 17, 4);
    ctx.fill();
    ctx.stroke();

    ctx.fillStyle = "#ffffff";
    ctx.textAlign = "center";
    ctx.fillText(tag, mx, my + 3);
    ctx.textAlign = "left";
    ctx.restore();
  }

  // Draw numbered centroid stone badges (①, ②, ③) for each completed throw
  for (const t of state.throws) {
    if (t.stoppedCount === 0) continue;
    // Clamp displayed badge inside plot bounds if a 0° channeled throw stopped at >188 nm depth!
    const clampedX = Math.max(X_MIN + 8, Math.min(X_MAX - 8, t.cx));
    const clampedY = Math.max(Y_MIN + 8, Math.min(Y_MAX - 8, t.cy));
    const [cxPx, cyPx] = vp.toPx(clampedX, clampedY);
    const isBest = metrics.bestThrow === t;
    const offBottom = t.cx > X_MAX - 6;

    ctx.save();
    ctx.fillStyle = "#0b0e13";
    ctx.strokeStyle = t.fouled ? "#ff4d4d" : t.bird.color;
    ctx.lineWidth = isBest ? 2.2 : 1.5;
    if (isBest) {
      ctx.shadowColor = t.bird.glow;
      ctx.shadowBlur = 10;
    }
    ctx.beginPath();
    ctx.arc(cxPx, cyPx, 8.5, 0, Math.PI * 2);
    ctx.fill();
    ctx.stroke();
    ctx.shadowBlur = 0;

    ctx.font = `800 10px ${MONO}`;
    ctx.fillStyle = t.fouled ? "#ff4d4d" : "#ffffff";
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillText(t.fouled ? "✕" : String(t.num), cxPx, cyPx + 0.5);

    ctx.font = `600 9px ${MONO}`;
    ctx.fillStyle = t.fouled ? "#ff6b6b" : t.bird.color;
    ctx.textAlign = "left";
    ctx.textBaseline = "alphabetic";
    const cap = offBottom
      ? `${t.bird.sym} (${Math.round(t.cx)} nm ↓)`
      : `${t.bird.sym} ${Math.round(t.energyKev)}k`;
    ctx.fillText(cap, cxPx + 11, cyPx + 3);
    ctx.restore();
  }
}

function drawGameCanvas(now) {
  const canvas = el["game-canvas"];
  if (!canvas) return;
  const ctx = canvas.getContext("2d");
  const vp = getViewport(canvas);
  const { W, H } = vp;
  const st = currentStage();
  const metrics = computeHouseMetrics();

  ctx.fillStyle = "#0b0e13";
  ctx.fillRect(0, 0, W, H);

  // Graticule grid every 25 nm
  ctx.strokeStyle = "rgba(35, 42, 54, 0.5)";
  ctx.lineWidth = 1;
  for (let yNm = -150; yNm <= 150; yNm += 25) {
    const [sx] = vp.toPx(0, yNm);
    ctx.beginPath();
    ctx.moveTo(sx, vp.padT);
    ctx.lineTo(sx, H - vp.padB);
    ctx.stroke();
  }
  for (let xNm = -100; xNm <= 175; xNm += 25) {
    const [, sy] = vp.toPx(xNm, 0);
    ctx.beginPath();
    ctx.moveTo(vp.padL, sy);
    ctx.lineTo(W - vp.padR, sy);
    ctx.stroke();
  }

  // Depth ruler labels along left margin
  ctx.font = `600 10px ${MONO}`;
  ctx.fillStyle = "#8d97a5";
  ctx.textAlign = "right";
  for (const dNm of [0, 50, 100, 150]) {
    const [, sy] = vp.toPx(dNm, 0);
    ctx.fillText(`${dNm}`, vp.padL - 7, sy + 3);
  }
  ctx.textAlign = "left";
  ctx.fillText("DEPTH (nm)", 6, vp.padT - 10);
  ctx.fillText(
    `VACUUM BEAMLINE // ${st.shortTitle}`,
    vp.padL + 8,
    vp.padT - 10
  );

  // Wafer surface x = 0 reference line
  const [, surfY] = vp.toPx(0, 0);
  ctx.save();
  ctx.strokeStyle = "rgba(62, 224, 232, 0.28)";
  ctx.setLineDash([4, 4]);
  ctx.beginPath();
  ctx.moveTo(vp.padL, surfY);
  ctx.lineTo(W - vp.padR, surfY);
  ctx.stroke();
  ctx.restore();

  // Draw CSG Solids (reverse order so high-priority masks draw ON TOP of substrate)
  for (let i = st.solids.length - 1; i >= 0; i -= 1) {
    const s = st.solids[i];
    const [x0, y0] = vp.toPx(s.lo[0], s.lo[1]);
    const [x1, y1] = vp.toPx(s.hi[0], s.hi[1]);
    const rx = Math.min(x0, x1);
    const ry = Math.min(y0, y1);
    const rw = Math.abs(x1 - x0);
    const rh = Math.abs(y1 - y0);

    ctx.fillStyle = s.fill;
    ctx.fillRect(rx, ry, rw, rh);

    // Subtle vertical <100> crystal lattice channel lines when crystalline Si is active
    if (s.isCrystal) {
      ctx.save();
      ctx.strokeStyle = "rgba(62, 224, 232, 0.085)";
      ctx.lineWidth = 1;
      for (let cy = -150; cy <= 150; cy += 6) {
        const [cxPx] = vp.toPx(0, cy);
        ctx.beginPath();
        ctx.moveTo(cxPx, ry);
        ctx.lineTo(cxPx, ry + rh);
        ctx.stroke();
      }
      ctx.restore();
    }

    ctx.strokeStyle = s.stroke;
    ctx.lineWidth = s.keepOut ? 1.8 : 1.2;
    ctx.strokeRect(rx, ry, rw, rh);

    if (rw > 46 && rh > 13) {
      ctx.font = `700 10px ${MONO}`;
      ctx.fillStyle = s.keepOut ? "#ff6b6b" : "rgba(198, 205, 214, 0.72)";
      ctx.fillText(s.label, rx + 6, ry + Math.min(rh - 4, 14));
    } else if (s.keepOut) {
      ctx.font = `700 9px ${MONO}`;
      ctx.fillStyle = "#ff4d4d";
      ctx.fillText(s.label, rx + 4, ry - 4);
    }
  }

  // Draw Curling House Rings & Cochonnet Pin
  drawHouseRings(ctx, vp, st.pin, metrics);

  // Faded historical ion trajectories from earlier throws in this End
  for (const b of state.bursts) {
    ctx.save();
    ctx.strokeStyle = b.color;
    ctx.globalAlpha = 0.15;
    ctx.lineWidth = 1.1;
    for (const tr of b.primaryTracks) {
      ctx.beginPath();
      tr.pts.forEach(([xNm, yNm], idx) => {
        const [px, py] = vp.toPx(xNm, yNm);
        if (idx === 0) ctx.moveTo(px, py);
        else ctx.lineTo(px, py);
      });
      ctx.stroke();
    }
    ctx.restore();
  }

  // Implanted stopped-ion boules inside wafer
  for (const dot of state.stoppedDots) {
    const [px, py] = vp.toPx(dot.x, dot.y);
    ctx.fillStyle = dot.fouled ? "rgba(255, 77, 77, 0.55)" : dot.color;
    ctx.beginPath();
    ctx.arc(px, py, 2.3, 0, Math.PI * 2);
    ctx.fill();
  }

  // Parked throw centroid markers (①, ②, ③) + laser caliper distance to pin
  drawParkedMarkersAndCaliper(ctx, vp, st.pin, metrics);

  // Live animated BCA volley in flight
  if (state.activeBurst) {
    const b = state.activeBurst;
    const prog = Math.min(1, (now - b.startTime) / b.durationMs);
    if (prog > 0.28 && !b.tickPlayed) {
      b.tickPlayed = true;
      audio.playCascadeTick(b.bird.mass, 0.85);
    }

    if (prog > 0.22) {
      const rProg = Math.min(1, (prog - 0.22) / 0.65);
      ctx.save();
      ctx.strokeStyle = "rgba(255, 110, 77, 0.5)";
      ctx.lineWidth = 1.0;
      for (const rPts of b.recoilTracks) {
        const lim = Math.max(2, Math.ceil(rPts.length * rProg));
        ctx.beginPath();
        for (let i = 0; i < lim && i < rPts.length; i += 1) {
          const [px, py] = vp.toPx(rPts[i][0], rPts[i][1]);
          if (i === 0) ctx.moveTo(px, py);
          else ctx.lineTo(px, py);
        }
        ctx.stroke();
      }
      ctx.restore();
    }

    ctx.save();
    ctx.strokeStyle = b.bird.color;
    ctx.shadowColor = b.bird.glow;
    ctx.shadowBlur = 8;
    ctx.lineWidth = 1.6;
    ctx.globalAlpha = 0.84;
    for (const tr of b.primaryTracks) {
      const lim = Math.max(2, Math.ceil(tr.pts.length * prog));
      ctx.beginPath();
      for (let i = 0; i < lim && i < tr.pts.length; i += 1) {
        const [px, py] = vp.toPx(tr.pts[i][0], tr.pts[i][1]);
        if (i === 0) ctx.moveTo(px, py);
        else ctx.lineTo(px, py);
      }
      ctx.stroke();

      const head = tr.pts[Math.min(tr.pts.length - 1, lim - 1)];
      const [hx, hy] = vp.toPx(head[0], head[1]);
      ctx.fillStyle = "#ffffff";
      ctx.beginPath();
      ctx.arc(hx, hy, 2.3, 0, Math.PI * 2);
      ctx.fill();
    }
    ctx.restore();

    if (prog >= 1) {
      const finished = state.activeBurst;
      state.activeBurst = null;
      finalizeBurst(finished);
    }
  }

  // ==========================================================================
  // ELECTROSTATIC ION SLINGSHOT CARRIAGE & VACUUM LINE-OF-SIGHT AIM
  // ==========================================================================
  const [perchPx, perchPy] = vp.toPx(PERCH_X_NM, state.beamSpotNm);
  const [railLeftPx] = vp.toPx(PERCH_X_NM, -125);
  const [railRightPx] = vp.toPx(PERCH_X_NM, 115);

  // Horizontal vacuum beamline rail
  ctx.strokeStyle = "#232a36";
  ctx.lineWidth = 3;
  ctx.beginPath();
  ctx.moveTo(railLeftPx, perchPy - 18);
  ctx.lineTo(railRightPx, perchPy - 18);
  ctx.stroke();

  // Slingshot fork posts
  ctx.strokeStyle = "#3ee0e8";
  ctx.lineWidth = 2.4;
  ctx.beginPath();
  ctx.moveTo(perchPx - 14, perchPy - 18);
  ctx.lineTo(perchPx - 12, perchPy + 4);
  ctx.moveTo(perchPx + 14, perchPy - 18);
  ctx.lineTo(perchPx + 12, perchPy + 4);
  ctx.stroke();

  // Draggable rail carriage handle
  ctx.fillStyle = "#161b24";
  ctx.strokeStyle = state.aim.draggingRail ? "#ffa028" : "#3ee0e8";
  ctx.lineWidth = 1.5;
  ctx.beginPath();
  ctx.roundRect(perchPx - 20, perchPy - 27, 40, 12, 3);
  ctx.fill();
  ctx.stroke();
  ctx.font = `700 8px ${MONO}`;
  ctx.fillStyle = "#8d97a5";
  ctx.textAlign = "center";
  ctx.fillText("⇄ SPOT", perchPx, perchPy - 18);
  ctx.textAlign = "left";

  const hasLiveBird =
    !state.stageDone &&
    !state.activeBurst &&
    state.birds[state.loadedIdx] &&
    !state.birds[state.loadedIdx].spent;

  if (hasLiveBird) {
    const bird = currentBirdSpec();
    const birdPx = state.aim.dragging ? perchPx + state.aim.pullDxPx : perchPx;
    const birdPy = state.aim.dragging ? perchPy + state.aim.pullDyPx : perchPy;

    if (state.aim.dragging) {
      ctx.save();
      ctx.strokeStyle = "rgba(62, 224, 232, 0.18)";
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.arc(perchPx, perchPy, MAX_PULL_PX, 0, Math.PI * 2);
      ctx.stroke();
      ctx.restore();
    }

    // Draw ONLY the vacuum direction ray to the wafer entry point (no underground cheat dot!)
    const angleRad = (state.aim.angleDeg * Math.PI) / 180;
    const dx = Math.cos(angleRad);
    const dy = Math.sin(angleRad);
    const hit = raycastFirstSolid(st, PERCH_X_NM, state.beamSpotNm, dx, dy);
    if (hit && (state.aim.dragging || state.started)) {
      const [hx, hy] = vp.toPx(hit.xHit, hit.yHit);
      ctx.save();
      ctx.strokeStyle = state.aim.dragging
        ? bird.color
        : "rgba(198, 205, 214, 0.24)";
      ctx.lineWidth = state.aim.dragging ? 1.8 : 1.1;
      ctx.setLineDash([5, 5]);
      ctx.beginPath();
      ctx.moveTo(perchPx, perchPy);
      ctx.lineTo(hx, hy);
      ctx.stroke();
      ctx.setLineDash([]);

      // Small entry spot ring on the wafer surface
      ctx.strokeStyle = hit.solid.keepOut ? "#ff4d4d" : bird.color;
      ctx.lineWidth = 1.5;
      ctx.beginPath();
      ctx.arc(hx, hy, 3.5, 0, Math.PI * 2);
      ctx.stroke();

      if (state.aim.dragging) {
        const sign = state.aim.angleDeg > 0.05 ? "+" : "";
        ctx.font = `700 11px ${MONO}`;
        ctx.fillStyle = "#ffffff";
        ctx.fillText(
          `${bird.label}  ${state.aim.energyKev.toFixed(0)} keV  ${sign}${state.aim.angleDeg.toFixed(1)}°`,
          perchPx + 24,
          perchPy - 6
        );
      }
      ctx.restore();
    }

    // Glowing slingshot electrostatic bands
    ctx.save();
    ctx.strokeStyle = state.aim.dragging ? "#ffa028" : "#3ee0e8";
    ctx.shadowColor = state.aim.dragging
      ? "rgba(255, 160, 40, 0.8)"
      : "rgba(62, 224, 232, 0.6)";
    ctx.shadowBlur = 10;
    ctx.lineWidth = state.aim.dragging ? 2.6 : 1.8;
    ctx.beginPath();
    ctx.moveTo(perchPx - 12, perchPy + 2);
    ctx.lineTo(birdPx, birdPy);
    ctx.lineTo(perchPx + 12, perchPy + 2);
    ctx.stroke();
    ctx.restore();

    // Ion Stone orb
    ctx.save();
    ctx.fillStyle = bird.color;
    ctx.shadowColor = bird.glow;
    ctx.shadowBlur = 18;
    ctx.beginPath();
    ctx.arc(birdPx, birdPy, bird.radiusPx, 0, Math.PI * 2);
    ctx.fill();

    ctx.fillStyle = "#0b0e13";
    ctx.font = `800 10px ${MONO}`;
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillText(bird.sym, birdPx, birdPy + 0.5);
    ctx.restore();

    if (state.started && state.shotCounter === 0 && !state.aim.dragging) {
      ctx.font = `700 10px ${MONO}`;
      ctx.fillStyle = "rgba(62, 224, 232, 0.82)";
      ctx.fillText("↖ PULL BACK TO SET keV & LINE", perchPx + 22, perchPy + 5);
    }
  }
}

// ============================================================================
// POINTER / TOUCH / KEYBOARD SLINGSHOT INTERACTION
// ============================================================================
function canvasPointFromEvent(e, canvas) {
  const rect = canvas.getBoundingClientRect();
  const sx = canvas.width / Math.max(1, rect.width);
  const sy = canvas.height / Math.max(1, rect.height);
  return [(e.clientX - rect.left) * sx, (e.clientY - rect.top) * sy];
}

function updateAimFromPull(dxPx, dyPx) {
  const bird = currentBirdSpec();
  const pullDist = Math.min(MAX_PULL_PX, Math.hypot(dxPx, dyPx));
  const clampedScale = pullDist > 0 ? pullDist / Math.hypot(dxPx, dyPx) : 0;
  state.aim.pullDxPx = dxPx * clampedScale;
  state.aim.pullDyPx = dyPx * clampedScale;

  let launchVx;
  let launchVy;
  if (dyPx <= 10) {
    launchVx = -dxPx;
    launchVy = Math.max(12, -dyPx);
  } else {
    launchVx = dxPx;
    launchVy = Math.max(12, dyPx);
  }

  const rawAngleDeg = (Math.atan2(launchVx, launchVy) * 180) / Math.PI;
  state.aim.angleDeg = Math.max(-72, Math.min(72, rawAngleDeg));
  state.aim.power01 = Math.max(
    0.04,
    Math.min(1, (pullDist - 6) / (MAX_PULL_PX - 6))
  );
  state.aim.energyKev =
    bird.minKev + state.aim.power01 * (bird.maxKev - bird.minKev);

  audio.updatePull(state.aim.power01);
  updateHud();
}

function wireCanvasSlingshot() {
  const canvas = el["game-canvas"];
  if (!canvas) return;

  canvas.addEventListener("pointerdown", (e) => {
    audio.arm();
    if (!state.started) {
      state.started = true;
      el["start-overlay"].classList.add("hidden");
    }
    if (state.stageDone) {
      resetStage(state.stageIdx, false);
    }
    if (state.activeBurst) return;

    const [px, py] = canvasPointFromEvent(e, canvas);
    const vp = getViewport(canvas);
    const [perchPx, perchPy] = vp.toPx(PERCH_X_NM, state.beamSpotNm);

    if (
      Math.abs(px - perchPx) <= 26 &&
      py >= perchPy - 34 &&
      py <= perchPy - 12
    ) {
      state.aim.draggingRail = true;
      canvas.setPointerCapture(e.pointerId);
      return;
    }

    state.aim.dragging = true;
    canvas.setPointerCapture(e.pointerId);
    updateAimFromPull(px - perchPx, py - perchPy);
  });

  canvas.addEventListener("pointermove", (e) => {
    if (!state.aim.dragging && !state.aim.draggingRail) return;
    const [px, py] = canvasPointFromEvent(e, canvas);
    const vp = getViewport(canvas);

    if (state.aim.draggingRail) {
      const [, yNm] = vp.toNm(px, py);
      state.beamSpotNm = Math.max(-125, Math.min(115, Math.round(yNm)));
      if (el["beam-spot-slider"]) {
        el["beam-spot-slider"].value = String(state.beamSpotNm);
      }
      return;
    }

    const [perchPx, perchPy] = vp.toPx(PERCH_X_NM, state.beamSpotNm);
    updateAimFromPull(px - perchPx, py - perchPy);
  });

  const finishDrag = (e) => {
    if (state.aim.draggingRail) {
      state.aim.draggingRail = false;
      try {
        canvas.releasePointerCapture(e.pointerId);
      } catch (_) {}
      return;
    }
    if (!state.aim.dragging) return;
    const pullDist = Math.hypot(state.aim.pullDxPx, state.aim.pullDyPx);
    state.aim.dragging = false;
    state.aim.pullDxPx = 0;
    state.aim.pullDyPx = 0;
    audio.endPull();
    try {
      canvas.releasePointerCapture(e.pointerId);
    } catch (_) {}

    if (pullDist >= MIN_PULL_PX) {
      fireSlingshot();
    }
  };

  canvas.addEventListener("pointerup", finishDrag);
  canvas.addEventListener("pointercancel", () => {
    state.aim.dragging = false;
    state.aim.draggingRail = false;
    audio.endPull();
  });
}

// ============================================================================
// MODE 02 // INTERACTIVE RANGE & TRAJECTORY LAB
// ============================================================================
function buildLabToml(ionSym, targetKey, energyKev, tiltDeg, ions) {
  const energyEv = energyKev * 1000.0;
  const recoilCutoff = Math.max(20.0, energyEv * 0.03);
  let targetBlock = "";
  let energiesBlock = `[physics.energies.Si]\ne_d_ev = 15.0\n`;

  if (targetKey === "si_amorphous") {
    targetBlock = `[target]\nsubstrate = "Si"\n`;
  } else if (targetKey === "si_crystal") {
    targetBlock = `[target]\nsubstrate = "Si"\n\n[[crystal]]\nlayers = [0]\npreset = "Si"\nnormal = [0, 0, 1]\nreference = [0, 1, 0]\n`;
  } else if (targetKey === "screen_sio2") {
    targetBlock = `${MATERIALS_TOML}\n[target]\nsubstrate = "Si"\n[[target.layers]]\nmaterial = "SiO2"\nthickness_nm = 10.0\n\n[[crystal]]\nlayers = [1]\npreset = "Si"\nnormal = [0, 0, 1]\nreference = [0, 1, 0]\n`;
  } else if (targetKey === "sio2_waveguide") {
    targetBlock = `${MATERIALS_TOML}\n[target]\nsubstrate = "Si"\n[[target.layers]]\nmaterial = "SiO2"\nthickness_nm = 25.0\n[[target.layers]]\nmaterial = "Si3N4"\nthickness_nm = 60.0\n[[target.layers]]\nmaterial = "SiO2"\nthickness_nm = 40.0\n`;
  } else {
    targetBlock = `[target]\nsubstrate = "W"\n`;
    energiesBlock = `[physics.energies.W]\ne_d_ev = 40.0\n`;
  }

  return `
[beam]
ion = "${ionSym}"
energy_ev = ${energyEv.toFixed(1)}
tilt_deg = ${tiltDeg.toFixed(2)}
azimuth_deg = 22.5

${targetBlock}

[physics]
potential = "zbl"
stopping = "lindhard-scharff"
free_path = "constant"
primary_cutoff_ev = 8.0
recoil_cutoff_ev = ${recoilCutoff.toFixed(1)}

${energiesBlock}

[run]
ions = ${ions}
seed = 1

[tally]
depth_bin_nm = 2.0
depth_bins = 150
`;
}

function runRangeLab() {
  if (!state.wasmReady) return;
  const ionSym = el["lab-ion"].value;
  const targetKey = el["lab-target"].value;
  const energyKev = Number(el["lab-energy"].value);
  const tiltDeg = Number(el["lab-tilt"].value);
  const ions = Number(el["lab-ions"].value);
  const bird = ION_BIRDS[ionSym] || ION_BIRDS.B;

  el["lab-status"].textContent = "RUNNING…";
  try {
    const toml = buildLabToml(ionSym, targetKey, energyKev, tiltDeg, ions);
    const sim = new Simulation(toml, 64, 5500);
    while (!sim.done()) {
      sim.step(256);
    }
    const traj = JSON.parse(sim.take_trajectories_json());
    const rep = JSON.parse(sim.report_json());

    const rpNm = (rep?.range?.depth?.mean || 0) * 1e9;
    const drpNm = (rep?.range?.depth?.std_dev || 0) * 1e9;
    const latSd = (rep?.range?.lateral_y?.std_dev || 0) * 1e9;
    const stopped = rep?.range?.stopped || 0;
    const backPct = (rep?.escapes?.backscatter_coefficient || 0) * 100;

    const primaries = [];
    let recoilCount = 0;

    for (const h of traj.histories || []) {
      for (const t of h.tracks || []) {
        const pts = (t.points || []).map((p) => [p[0] * 1e9, p[1] * 1e9]);
        if (t.generation === 0 && pts.length > 0) {
          primaries.push([[0, 0], ...pts]);
        } else if (t.generation > 0) {
          recoilCount += 1;
        }
      }
    }

    el["lab-kpi-rp"].textContent = `${rpNm.toFixed(1)} nm`;
    el["lab-kpi-drp"].textContent = `STRAGGLE ΔR_p: ${drpNm.toFixed(1)} nm`;
    el["lab-kpi-lat"].textContent = `${latSd.toFixed(1)} nm`;
    el["lab-kpi-stopped"].textContent = `STOPPED: ${stopped} / ${ions}`;
    el["lab-kpi-eta"].textContent = `${backPct.toFixed(1)}%`;
    el["lab-kpi-sputter"].textContent = `SAMPLED RECOILS: ${recoilCount}`;
    el["lab-status"].textContent = `DONE (${ions} IONS)`;

    drawLabCanvases(bird, primaries, rpNm, rep);
  } catch (err) {
    el["lab-status"].textContent = "ERROR";
    showToast(`Lab error: ${err.message || err}`);
  }
}

function drawLabCanvases(bird, primaries, rpNm, rep) {
  const tc = el["lab-traj-canvas"];
  const hc = el["lab-hist-canvas"];
  if (!tc || !hc) return;

  const maxDepth = Math.max(60, Math.min(320, rpNm * 2.2 + 30));
  const halfLat = maxDepth * 0.55;

  // 1. 2D Trajectory Fan
  {
    const ctx = tc.getContext("2d");
    const W = tc.width;
    const H = tc.height;
    ctx.fillStyle = "#0b0e13";
    ctx.fillRect(0, 0, W, H);

    const pad = 36;
    const pw = W - pad * 2;
    const ph = H - pad * 2;
    const toX = (yNm) => pad + ((yNm + halfLat) / (2 * halfLat)) * pw;
    const toY = (xNm) => pad + (xNm / maxDepth) * ph;

    ctx.strokeStyle = "rgba(35, 42, 54, 0.55)";
    for (let g = 0; g <= 4; g += 1) {
      const yy = pad + (g / 4) * ph;
      ctx.beginPath();
      ctx.moveTo(pad, yy);
      ctx.lineTo(W - pad, yy);
      ctx.stroke();
      ctx.font = `600 10px ${MONO}`;
      ctx.fillStyle = "#8d97a5";
      ctx.fillText(`${Math.round((g / 4) * maxDepth)}nm`, 4, yy + 3);
    }

    ctx.save();
    ctx.strokeStyle = bird.color;
    ctx.globalAlpha = 0.65;
    ctx.lineWidth = 1.2;
    for (const pts of primaries) {
      ctx.beginPath();
      pts.forEach(([xNm, yNm], idx) => {
        const px = toX(yNm);
        const py = toY(xNm);
        if (idx === 0) ctx.moveTo(px, py);
        else ctx.lineTo(px, py);
      });
      ctx.stroke();
    }
    ctx.restore();

    const rpY = toY(rpNm);
    if (rpY >= pad && rpY <= H - pad) {
      ctx.strokeStyle = "#ffa028";
      ctx.setLineDash([5, 4]);
      ctx.beginPath();
      ctx.moveTo(pad, rpY);
      ctx.lineTo(W - pad, rpY);
      ctx.stroke();
      ctx.setLineDash([]);
      ctx.font = `700 10px ${MONO}`;
      ctx.fillStyle = "#ffa028";
      ctx.fillText(`R_p = ${rpNm.toFixed(1)} nm`, W - pad - 104, rpY - 5);
    }
  }

  // 2. Depth Histogram from report_json()
  {
    const ctx = hc.getContext("2d");
    const W = hc.width;
    const H = hc.height;
    ctx.fillStyle = "#0b0e13";
    ctx.fillRect(0, 0, W, H);

    const dHist = rep?.range?.depth_histogram;
    const bins = dHist?.counts || [];
    const binW_nm =
      dHist?.binning && dHist.binning.bins > 0
        ? ((dHist.binning.hi - dHist.binning.lo) / dHist.binning.bins) * 1e9
        : 2.0;
    const maxBins = Math.min(
      bins.length,
      Math.max(20, Math.ceil(maxDepth / binW_nm))
    );
    const slice = bins.slice(0, maxBins);
    const peak = Math.max(1, ...slice);

    const padL = 42;
    const padR = 20;
    const padT = 26;
    const padB = 34;
    const pw = W - padL - padR;
    const ph = H - padT - padB;

    ctx.strokeStyle = "#232a36";
    ctx.strokeRect(padL, padT, pw, ph);

    const bw = pw / Math.max(1, slice.length);
    ctx.fillStyle = bird.color;
    slice.forEach((c, idx) => {
      const bh = (c / peak) * (ph - 8);
      ctx.globalAlpha = 0.78;
      ctx.fillRect(padL + idx * bw, padT + ph - bh, Math.max(1, bw - 1), bh);
    });
    ctx.globalAlpha = 1;

    ctx.font = `600 10px ${MONO}`;
    ctx.fillStyle = "#8d97a5";
    ctx.fillText("0 nm", padL, H - 12);
    ctx.fillText(
      `${Math.round(slice.length * binW_nm)} nm`,
      W - padR - 42,
      H - 12
    );
  }
}

// ============================================================================
// URL HASH STATE & SHARE / SCORECARD EXPORT
// ============================================================================
function readHashState() {
  const raw = window.location.hash.replace(/^#/, "");
  if (!raw) return;
  const params = new URLSearchParams(raw);
  const st = Number(params.get("stage"));
  if (Number.isInteger(st) && st >= 0 && st < STAGES.length) {
    state.stageIdx = st;
  }
  const sd = params.get("seed");
  if (sd) {
    const parsed = Number.parseInt(sd.replace(/^0x/i, ""), 16);
    if (Number.isFinite(parsed) && parsed > 0) state.seed = parsed >>> 0;
  }
}

function writeHashState() {
  const hash = `#stage=${state.stageIdx}&seed=${seedHex()}`;
  try {
    history.replaceState(null, "", hash);
  } catch (_) {}
}

async function copyShareLink() {
  writeHashState();
  const url = window.location.href;
  const st = currentStage();
  const m = computeHouseMetrics();
  const stars = "★".repeat(state.stars) + "☆".repeat(3 - state.stars);
  const distTag = Number.isFinite(m.bestCentroidDist)
    ? ` · Δ ${m.bestCentroidDist.toFixed(1)} nm`
    : "";
  const text =
    state.score > 0
      ? `${state.score.toLocaleString("en-US")} pts (${stars}${distTag}) on ${st.code} in lindhard — ${url}`
      : `lindhard — ${url}`;
  try {
    await navigator.clipboard.writeText(text);
    showToast("Copied link");
  } catch (_) {
    showToast(url);
  }
}

async function exportScorecard() {
  try {
    drawGameCanvas(performance.now());
    const st = currentStage();
    const m = computeHouseMetrics();
    const blob = await renderScorecardPng({
      stageTitle: st.shortTitle,
      score: state.score,
      stars: state.stars,
      closestCentroidStr: Number.isFinite(m.bestCentroidDist)
        ? `Δ ${m.bestCentroidDist.toFixed(1)} nm`
        : "—",
      closestIonStr: Number.isFinite(m.bestIonDist)
        ? `${m.bestIonDist.toFixed(1)} nm`
        : "—",
      ionsInHouseStr: `${m.totalInOuter} (${m.totalInButton} ON BUTTON)`,
      lastShotSummary: state.lastShotStats.summary,
      damagePct: state.damagePct,
      seedHex: seedHex(),
      gameCanvas: el["game-canvas"],
      owlImage: state.owlImage,
    });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = `lindhard-end0${state.stageIdx + 1}-${seedHex().toLowerCase()}.png`;
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 4000);
    showToast("Scorecard PNG downloaded");
  } catch (err) {
    showToast(`PNG error: ${err.message || err}`);
  }
}

function setMode(mode) {
  state.mode = mode === "lab" ? "lab" : mode === "about" ? "about" : "game";
  for (const m of ["game", "lab", "about"]) {
    const tab = el[`tab-${m}`];
    const panel = el[`panel-${m}`];
    const active = state.mode === m;
    tab.classList.toggle("active", active);
    tab.setAttribute("aria-selected", String(active));
    panel.classList.toggle("active", active);
  }
  if (state.mode === "lab" && !state.labResult) {
    state.labResult = true;
    runRangeLab();
  }
}

function wireUiEvents() {
  for (const m of ["game", "lab", "about"]) {
    el[`tab-${m}`].addEventListener("click", () => setMode(m));
  }

  el["btn-audio-toggle"].addEventListener("click", () => {
    const on = audio.toggle();
    el["btn-audio-toggle"].textContent = on ? "🔊 SOUND ON" : "🔇 MUTED";
    el["btn-audio-toggle"].classList.toggle("muted", !on);
  });

  el["btn-start-game"].addEventListener("click", () => {
    audio.arm();
    state.started = true;
    el["start-overlay"].classList.add("hidden");
    showStageToast(`${currentStage().shortTitle} — ${currentStage().hint}`);
  });

  el["btn-next-or-retry"].addEventListener("click", advanceOrRetryFromModal);
  el["btn-retry-stage"].addEventListener("click", () =>
    resetStage(state.stageIdx, false)
  );
  el["btn-reset-stage"].addEventListener("click", () =>
    resetStage(state.stageIdx, false)
  );

  el["result-overlay"].addEventListener("click", (e) => {
    if (e.target === el["result-overlay"]) {
      advanceOrRetryFromModal();
    }
  });

  el["hud-fault-lamp"].addEventListener("click", () => {
    if (state.stageDone) advanceOrRetryFromModal();
  });

  window.addEventListener("keydown", (e) => {
    if (
      state.mode !== "game" ||
      e.target.tagName === "INPUT" ||
      e.target.tagName === "SELECT"
    ) {
      return;
    }
    if (!state.started && (e.code === "Space" || e.code === "Enter")) {
      e.preventDefault();
      el["btn-start-game"].click();
      return;
    }
    if (state.stageDone && (e.code === "Space" || e.code === "Enter")) {
      e.preventDefault();
      advanceOrRetryFromModal();
      return;
    }
    if (e.key === "r" || e.key === "R") {
      e.preventDefault();
      resetStage(state.stageIdx, false);
      return;
    }
    if (e.key === "ArrowLeft" || e.key === "ArrowRight") {
      e.preventDefault();
      const step = e.key === "ArrowLeft" ? -6 : 6;
      state.beamSpotNm = Math.max(-125, Math.min(115, state.beamSpotNm + step));
      el["beam-spot-slider"].value = String(state.beamSpotNm);
    }
  });

  document.querySelectorAll("#stage-buttons .stage-btn").forEach((btn) => {
    btn.addEventListener("click", () => {
      state.started = true;
      el["start-overlay"].classList.add("hidden");
      resetStage(Number(btn.dataset.stage), true);
    });
  });

  el["chk-sandbox"].addEventListener("change", () => {
    state.sandbox = el["chk-sandbox"].checked;
    resetStage(state.stageIdx, false);
  });

  el["beam-spot-slider"].addEventListener("input", () => {
    if (state.stageDone) resetStage(state.stageIdx, false);
    state.beamSpotNm = Number(el["beam-spot-slider"].value);
  });

  el["btn-copy-link"].addEventListener("click", copyShareLink);
  el["btn-share-link-overlay"].addEventListener("click", copyShareLink);
  el["btn-download-png"].addEventListener("click", exportScorecard);
  el["btn-share-png-overlay"].addEventListener("click", exportScorecard);

  const syncLabLabels = () => {
    el["val-lab-energy"].textContent = `${el["lab-energy"].value} keV`;
    el["val-lab-tilt"].textContent = `${Number(el["lab-tilt"].value).toFixed(1)}°`;
    el["val-lab-ions"].textContent = el["lab-ions"].value;
  };
  for (const k of ["lab-energy", "lab-tilt", "lab-ions"]) {
    el[k].addEventListener("input", syncLabLabels);
    el[k].addEventListener("change", runRangeLab);
  }
  for (const k of ["lab-ion", "lab-target"]) {
    el[k].addEventListener("change", runRangeLab);
  }
  el["btn-run-lab"].addEventListener("click", runRangeLab);

  el["btn-about-play"].addEventListener("click", () => setMode("game"));
  el["btn-about-lab"].addEventListener("click", () => setMode("lab"));
  el["btn-footer-about"].addEventListener("click", () => setMode("about"));
}

async function bootstrap() {
  bindDom();
  preloadScorecardOwl().then((img) => {
    state.owlImage = img;
  });
  readHashState();
  wireUiEvents();
  wireCanvasSlingshot();
  resetStage(state.stageIdx, false);

  try {
    await init();
    state.wasmReady = true;
    // Pre-warm the universal ZBL quadrature table during the Start screen so throw #1 is <15 ms.
    setTimeout(() => {
      try {
        const warm = new Simulation(
          '[beam]\nion="B"\nenergy_ev=1000.0\n[target]\nsubstrate="Si"\n[physics]\npotential="zbl"\nstopping="lindhard-scharff"\nfree_path="constant"\nprimary_cutoff_ev=8.0\nrecoil_cutoff_ev=50.0\n[physics.energies.Si]\ne_d_ev=15.0\n[run]\nions=1\nseed=1\n[tally]\ndepth_bin_nm=5.0\ndepth_bins=10\n',
          0,
          4
        );
        warm.step(1);
      } catch (_) {}
    }, 30);
  } catch (err) {
    showToast(`WASM load failed: ${err.message || err}`);
  }

  function frame(now) {
    if (state.mode === "game") {
      drawGameCanvas(now);
    }
    requestAnimationFrame(frame);
  }
  requestAnimationFrame(frame);
}

bootstrap();
