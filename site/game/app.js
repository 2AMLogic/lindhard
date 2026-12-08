// 2AM LOGIC // lindhard — Ion Implantation Slingshot & Range Lab
// Powered by real-time Rust -> WebAssembly Monte Carlo BCA (lindhard-wasm).

import init, { Simulation } from "../calculator/pkg/lindhard_wasm.js";
import { LindhardAudioEngine } from "./audio.js";
import { preloadScorecardOwl, renderScorecardPng } from "./scorecard.js";

const MONO = '"JetBrains Mono", "SF Mono", "Menlo", "Consolas", monospace';
const SANS = 'system-ui, -apple-system, "Segoe UI", Roboto, sans-serif';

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
const VOLLEY_IONS = 64;
const RECORDED_HISTORIES = 48;

// 5-Ion "Bird" Roster (Z = 1 -> Z = 68, 167x mass span)
const ION_BIRDS = {
  H: {
    sym: "H",
    label: "¹H⁺",
    name: "Proton",
    role: "Deep Bragg Piercer",
    z: 1,
    mass: 1.008,
    minKev: 2.0,
    maxKev: 13.5,
    defaultKev: 7.5,
    color: "#eef8ff",
    glow: "rgba(220, 244, 255, 0.85)",
    radiusPx: 11,
  },
  B: {
    sym: "B",
    label: "¹¹B⁺",
    name: "Boron",
    role: "Halo Scatterer & Channeler",
    z: 5,
    mass: 10.81,
    minKev: 4.0,
    maxKev: 44.0,
    defaultKev: 18.0,
    color: "#3ee0e8",
    glow: "rgba(62, 224, 232, 0.85)",
    radiusPx: 13,
  },
  P: {
    sym: "P",
    label: "³¹P⁺",
    name: "Phosphorus",
    role: "Balanced N-Well Striker",
    z: 15,
    mass: 30.97,
    minKev: 10.0,
    maxKev: 110.0,
    defaultKev: 48.0,
    color: "#ffa028",
    glow: "rgba(255, 160, 40, 0.85)",
    radiusPx: 14,
  },
  As: {
    sym: "As",
    label: "⁷⁵As⁺",
    name: "Arsenic",
    role: "Ultra-Shallow S/D Heavy",
    z: 33,
    mass: 74.92,
    minKev: 12.0,
    maxKev: 125.0,
    defaultKev: 36.0,
    color: "#ff7844",
    glow: "rgba(255, 120, 68, 0.85)",
    radiusPx: 16,
  },
  Er: {
    sym: "Er",
    label: "¹⁶⁷Er⁺",
    name: "Erbium",
    role: "1.54 µm Photonics Cannonball",
    z: 68,
    mass: 167.26,
    minKev: 45.0,
    maxKev: 310.0,
    defaultKev: 185.0,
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

// 3 Handcrafted Levels (CSG solids listed in strict priority order: masks/spacers/layers before substrate)
const STAGES = [
  {
    id: 0,
    code: "01 // CMOS HALO",
    shortTitle: "01 // CMOS HALO & S/D",
    sub: "AMORPHOUS Si · GATE SPACER & 2 nm OXIDE",
    defaultSpotNm: -56,
    hint: "Shot 1: Shallow As⁺ straight into S/D. Shot 2: Angled B⁺ (~35° right) tucked under the Si₃N₄ spacer.",
    queue: ["As", "B", "P"],
    crystalSolids: [],
    solids: [
      {
        id: "gate_cap",
        label: "W GATE",
        material: "W",
        lo: [-36, 12],
        hi: [-18, 66],
        fill: "#262f3f",
        stroke: "#6e7d94",
      },
      {
        id: "poly_gate",
        label: "POLY GATE",
        material: "Si",
        lo: [-18, 12],
        hi: [-4, 66],
        fill: "#1b2330",
        stroke: "#48566b",
      },
      {
        id: "gate_ox",
        label: "2 nm GATE OXIDE (KEEP OUT)",
        material: "SiO2",
        lo: [-4, 10],
        hi: [2, 68],
        fill: "rgba(255, 77, 77, 0.24)",
        stroke: "#ff4d4d",
        keepOut: true,
        damageWeight: 3.4,
      },
      {
        id: "spacer_l",
        label: "Si₃N₄ SPACER",
        material: "Si3N4",
        lo: [-32, -8],
        hi: [0, 12],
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
        label: "Si SUBSTRATE",
        material: "Si",
        lo: [0, -165],
        hi: [210, 165],
        fill: "#0e131b",
        stroke: "#232a36",
      },
    ],
    pockets: [
      {
        id: "sd_ext",
        label: "SHALLOW S/D (As⁺)",
        lo: [4, -102],
        hi: [38, -22],
        goalHits: 22,
        accent: "#ffa028",
      },
      {
        id: "halo_pocket",
        label: "HALO POCKET (B⁺)",
        lo: [20, -8],
        hi: [72, 38],
        goalHits: 16,
        accent: "#3ee0e8",
      },
    ],
  },
  {
    id: 1,
    code: "02 // 7° CRYSTAL",
    shortTitle: "02 // THE 7° CRYSTAL TILT",
    sub: "<100> CRYSTALLINE Si · DE-CHANNELING & DEEP CUT",
    defaultSpotNm: -8,
    hint: "0° down <100> Si channels past the N-Well! Tilt P⁺ ~10° to de-channel, then fire H⁺ (or 0° channel) into the deep buried pocket.",
    queue: ["P", "H", "B"],
    // Solid index 3 is the <100> crystalline silicon substrate!
    crystalSolids: [3],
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
        label: "W BUMPER",
        material: "W",
        lo: [-28, 42],
        hi: [0, 165],
        fill: "#252e3d",
        stroke: "#6e7d94",
      },
      {
        id: "guard_ox",
        label: "GUARD OXIDE (KEEP OUT)",
        material: "SiO2",
        lo: [0, 56],
        hi: [14, 132],
        fill: "rgba(255, 77, 77, 0.22)",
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
    pockets: [
      {
        id: "nwell_mid",
        label: "7° TILT N-WELL (P⁺)",
        lo: [32, -48],
        hi: [96, 48],
        goalHits: 16,
        accent: "#ffa028",
      },
      {
        id: "buried_cut",
        label: "DEEP BURIED LAYER (H⁺)",
        lo: [115, -60],
        hi: [182, 50],
        goalHits: 15,
        accent: "#eef8ff",
      },
    ],
  },
  {
    id: 2,
    code: "03 // Er WAVEGUIDE",
    shortTitle: "03 // 1.54 µm ERBIUM WAVEGUIDE",
    sub: "Si₃N₄ PHOTONIC CORE · RARE-EARTH TELECOM DOPING",
    defaultSpotNm: 0,
    hint: "Fire heavy ¹⁶⁷Er⁺ dead-straight through the W aperture into the Si₃N₄ optical core (1.54 µm), then angle B⁺/H⁺ into the PIN contact.",
    queue: ["Er", "B", "H", "P"],
    crystalSolids: [],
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
        label: "SIDEWALL CLADDING (KEEP OUT)",
        material: "SiO2",
        lo: [26, -66],
        hi: [84, -34],
        fill: "rgba(255, 77, 77, 0.2)",
        stroke: "#ff4d4d",
        keepOut: true,
        damageWeight: 2.5,
      },
      {
        id: "cladding_r",
        label: "SIDEWALL CLADDING (KEEP OUT)",
        material: "SiO2",
        lo: [26, 34],
        hi: [84, 66],
        fill: "rgba(255, 77, 77, 0.2)",
        stroke: "#ff4d4d",
        keepOut: true,
        damageWeight: 2.5,
      },
      {
        id: "top_clad",
        label: "SiO₂ UPPER CLAD",
        material: "SiO2",
        lo: [0, -165],
        hi: [26, 165],
        fill: "#131b26",
        stroke: "#2d3a4b",
      },
      {
        id: "wg_core",
        label: "Si₃N₄ OPTICAL CORE",
        material: "Si3N4",
        lo: [26, -34],
        hi: [88, 34],
        fill: "#1a1730",
        stroke: "#e879f9",
      },
      {
        id: "box_oxide",
        label: "SiO₂ BURIED OXIDE",
        material: "SiO2",
        lo: [26, -165],
        hi: [96, 165],
        fill: "#111822",
        stroke: "#232a36",
      },
      {
        id: "si_slab",
        label: "Si PHOTONIC SLAB",
        material: "Si",
        lo: [96, -165],
        hi: [210, 165],
        fill: "#0d121a",
        stroke: "#232a36",
      },
    ],
    pockets: [
      {
        id: "er_mode_core",
        label: "1.54 µm MODE CORE (Er⁺)",
        lo: [34, -28],
        hi: [84, 28],
        goalHits: 22,
        accent: "#e879f9",
        isErbiumCore: true,
      },
      {
        id: "pin_heater",
        label: "DEEP Si CONTACT (H⁺ / B⁺)",
        lo: [102, -138],
        hi: [184, -22],
        goalHits: 10,
        accent: "#3ee0e8",
      },
    ],
  },
];

// Approximate LSS amorphous projected range preview (solely for the dotted reticle before firing;
// actual trajectories come 100% from lindhard-wasm Monte Carlo BCA!)
function estimatePreviewRangeNm(ionSym, energyKev) {
  switch (ionSym) {
    case "H":
      return 16 * Math.pow(energyKev, 0.82);
    case "B":
      return 5.4 * Math.pow(energyKev, 0.86);
    case "P":
      return 1.85 * Math.pow(energyKev, 0.91);
    case "As":
      return 1.02 * Math.pow(energyKev, 0.88);
    case "Er":
      return 0.52 * Math.pow(energyKev, 0.89);
    default:
      return 30;
  }
}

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
  // Bird queue entries: [{ sym, spent }]
  birds: [],
  loadedIdx: 0,
  // Current slingshot aim state
  aim: {
    dragging: false,
    draggingRail: false,
    pullDxPx: 0,
    pullDyPx: 0,
    angleDeg: 0,
    energyKev: ION_BIRDS.As.defaultKev,
    power01: 0.35,
  },
  // Pocket progress & oxide damage
  pocketHits: [],
  damagePct: 0,
  score: 0,
  stars: 0,
  stageDone: false,
  stageCleared: false,
  // Animated bursts on canvas
  bursts: [],
  activeBurst: null,
  stoppedDots: [],
  sparks: [],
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
  stageToastTimer = setTimeout(() => el["stage-toast"].classList.add("hidden"), 3200);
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
  return {
    W,
    H,
    padL,
    padR,
    padT,
    padB,
    plotW,
    plotH,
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
  // Collect candidate ray parameter t >= 0 intersections with every solid's 2D bounding box,
  // then pick the smallest t where the point nudged slightly forward lies inside a solid
  // (respecting CSG priority order: first solid in stage.solids containing the point wins).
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

// Build exact lindhard TOML for a 64-ion micro-burst shot on the current stage
function buildStageToml(stage, hitSolid, ionSym, energyKev, angleDeg, runSeed) {
  const energyEv = Math.max(250.0, energyKev * 1000.0);
  const tiltDeg = Math.min(84.0, Math.abs(angleDeg));
  const isCrystalHit = Boolean(hitSolid && hitSolid.isCrystal);
  // Real CMOS fabs twist <100> wafers by 22.5° azimuth so a 7° tilt avoids {001} planar channeling too!
  const azimuthDeg = isCrystalHit
    ? angleDeg >= 0
      ? 22.5
      : 202.5
    : angleDeg >= 0
      ? 0.0
      : 180.0;
  const recoilCutoffEv = Math.max(22.0, Math.round(energyEv * 0.035));

  // lindhard's [[crystal]] lattice mode attaches to planar [target] stacks;
  // when a shot enters the exposed <100> crystal window directly, run true 3D
  // diamond-cubic <100> lattice transport!
  let targetSection = "";
  if (hitSolid && hitSolid.isCrystal) {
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
    let solidsToml = "";
    for (const s of stage.solids) {
      solidsToml += `
[[target.solids]]
shape = "cuboid"
material = "${s.material}"
lo_nm = [${s.lo[0].toFixed(2)}, ${s.lo[1].toFixed(2)}, -400.0]
hi_nm = [${s.hi[0].toFixed(2)}, ${s.hi[1].toFixed(2)}, 400.0]
`;
    }
    targetSection = `${MATERIALS_TOML}\n${solidsToml}`;
  }

  return `
[beam]
ion = "${ionSym}"
energy_ev = ${energyEv.toFixed(1)}
tilt_deg = ${tiltDeg.toFixed(3)}
azimuth_deg = ${azimuthDeg.toFixed(1)}
[beam.divergence]
model = "gaussian"
sigma_deg = 0.6

${targetSection}

[physics]
potential = "zbl"
stopping = "lindhard-scharff"
free_path = "constant"
primary_cutoff_ev = 8.0
recoil_cutoff_ev = ${recoilCutoffEv.toFixed(1)}
follow_recoils = true

[physics.energies.Si]
e_d_ev = 15.0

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

  state.pocketHits = st.pockets.map(() => 0);
  state.damagePct = 0;
  state.score = 0;
  state.stars = 0;
  state.stageDone = false;
  state.stageCleared = false;
  state.bursts = [];
  state.activeBurst = null;
  state.stoppedDots = [];
  state.sparks = [];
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
    btn.title = `${spec.label} ${spec.name} (${spec.mass} u) — ${spec.role}`;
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

function computeStarsAndScore() {
  const st = currentStage();
  let dopedCount = 0;
  let fillFractionSum = 0;
  st.pockets.forEach((p, idx) => {
    const frac = Math.min(1.25, state.pocketHits[idx] / p.goalHits);
    fillFractionSum += Math.min(1, frac);
    if (state.pocketHits[idx] >= p.goalHits) dopedCount += 1;
  });

  const unusedBirds = state.sandbox
    ? 0
    : state.birds.filter((b) => !b.spent).length;
  const damagePenalty = Math.round(state.damagePct * 14);
  const rawScore =
    Math.round(fillFractionSum * 1200) +
    dopedCount * 600 +
    unusedBirds * 450 -
    damagePenalty;
  state.score = Math.max(0, rawScore);

  const allDoped = dopedCount === st.pockets.length;
  if (!allDoped || state.damagePct >= 100) {
    state.stars = 0;
  } else if (state.damagePct <= 18 && (unusedBirds >= 1 || st.queue.length <= st.pockets.length)) {
    state.stars = 3;
  } else if (state.damagePct <= 48) {
    state.stars = 2;
  } else {
    state.stars = 1;
  }
  return { dopedCount, allDoped };
}

function updateHud() {
  const st = currentStage();
  const bird = currentBirdSpec();
  const { dopedCount } = computeStarsAndScore();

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

  el["hud-pockets"].textContent = `${dopedCount} / ${st.pockets.length}`;
  const left = state.sandbox
    ? "FREE PLAY"
    : `${state.birds.filter((b) => !b.spent).length} LEFT`;
  el["hud-shots-left"].textContent = left;

  const avgFill =
    st.pockets.reduce(
      (acc, p, i) => acc + Math.min(1, state.pocketHits[i] / p.goalHits),
      0
    ) / st.pockets.length;
  el["hud-pocket-bar"].style.width = `${Math.round(avgFill * 100)}%`;

  const lamp = el["hud-fault-lamp"];
  lamp.className = "fault-lamp";
  if (state.stageDone) {
    if (state.stageCleared) {
      lamp.classList.add("clear");
      lamp.textContent =
        state.stageIdx < STAGES.length - 1 ? "▶ NEXT STAGE" : "↻ PLAY AGAIN";
    } else {
      lamp.classList.add("fault");
      lamp.textContent = "↻ RETRY";
    }
  } else if (state.damagePct >= 55) {
    lamp.classList.add("warn");
    lamp.textContent = `OXIDE ${state.damagePct.toFixed(0)}%`;
  } else {
    lamp.classList.add("armed");
    lamp.textContent =
      state.damagePct > 0
        ? `INTACT · ${state.damagePct.toFixed(0)}%`
        : "READY // AIM";
  }
}

// Execute a real Monte Carlo BCA shot in lindhard-wasm!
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
    showToast("Aim downward into the wafer stack");
    return;
  }

  state.shotCounter += 1;
  const runSeed = ((state.seed >>> 0) * 131 + state.shotCounter * 17 + state.stageIdx * 97) >>> 0;
  const toml = buildStageToml(
    st,
    hit.solid,
    bird.sym,
    state.aim.energyKev,
    state.aim.angleDeg,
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

  audio.playLaunch(bird.mass, state.aim.energyKev);

  // Extract primary tracks (generation 0) & recoil branches (generation >= 1) in nm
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
        // Stride-downsample dense proton tracks (>90 vertices) for crisp 60 fps canvas rendering
        // while keeping exact first and final rest points.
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
          });
        }

        // Check if primary track traversed a keep-out oxide region
        for (const ko of keepOutBoxes) {
          const hitKo = ptsNm.some(
            (pt) =>
              pt[0] >= ko.lo[0] &&
              pt[0] <= ko.hi[0] &&
              pt[1] >= ko.lo[1] &&
              pt[1] <= ko.hi[1]
          );
          if (hitKo) {
            keepOutPenalty += ko.damageWeight * (0.55 + Math.log10(bird.mass + 1) * 0.7);
          }
        }
      } else if (recoilTracks.length < 130 && ptsNm.length >= 2) {
        recoilTracks.push(ptsNm);
        for (const ko of keepOutBoxes) {
          const hitKo = ptsNm.some(
            (pt) =>
              pt[0] >= ko.lo[0] &&
              pt[0] <= ko.hi[0] &&
              pt[1] >= ko.lo[1] &&
              pt[1] <= ko.hi[1]
          );
          if (hitKo) keepOutPenalty += ko.damageWeight * 0.35;
        }
      }
    }
  }

  const rpNm = (reportObj?.range?.depth?.mean || 0) * 1e9;
  const backscatterCoeff = reportObj?.escapes?.backscatter_coefficient || 0;
  const backscatterPct = backscatterCoeff * 100;
  const sign = state.aim.angleDeg > 0.05 ? "+" : "";
  state.lastShotStats = {
    summary: `${bird.label} ${state.aim.energyKev.toFixed(0)} keV @ ${sign}${state.aim.angleDeg.toFixed(1)}° (R_p ${rpNm.toFixed(1)} nm)`,
    rpNm,
    backscatterPct,
  };

  if (!state.sandbox) {
    loaded.spent = true;
  }

  state.activeBurst = {
    bird,
    primaryTracks,
    recoilTracks,
    newStopped,
    keepOutPenalty,
    startTime: performance.now(),
    durationMs: 680,
    tickPlayed: false,
  };

  renderBirdQueue();
}

function finalizeBurst(burst) {
  const st = currentStage();
  const prevPocketsDoped = st.pockets.map(
    (p, i) => state.pocketHits[i] >= p.goalHits
  );

  // Tally stopped ions landing inside target pockets
  for (const dot of burst.newStopped) {
    state.stoppedDots.push(dot);
    st.pockets.forEach((p, idx) => {
      if (
        dot.x >= p.lo[0] &&
        dot.x <= p.hi[0] &&
        dot.y >= p.lo[1] &&
        dot.y <= p.hi[1]
      ) {
        // Scale 48 recorded trajectories to the 64-ion volley
        state.pocketHits[idx] += VOLLEY_IONS / RECORDED_HISTORIES;
      }
    });
  }

  state.damagePct = Math.min(100, state.damagePct + burst.keepOutPenalty);

  // Keep faded trail of completed bursts on the oscilloscope
  state.bursts.push({
    color: burst.bird.color,
    primaryTracks: burst.primaryTracks,
    recoilTracks: burst.recoilTracks,
  });
  if (state.bursts.length > 5) state.bursts.shift();

  // Audio feedback if any pocket newly reached 100%
  let newlyDopedErbium = false;
  let newlyDopedAny = false;
  st.pockets.forEach((p, i) => {
    if (!prevPocketsDoped[i] && state.pocketHits[i] >= p.goalHits) {
      newlyDopedAny = true;
      if (p.isErbiumCore || burst.bird.sym === "Er") newlyDopedErbium = true;
    }
  });

  // Advance to next available bird in queue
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

  const { dopedCount, allDoped } = computeStarsAndScore();
  const outOfBirds =
    !state.sandbox && state.birds.every((b) => b.spent);
  const oxideDestroyed = state.damagePct >= 100;

  if (oxideDestroyed) {
    setOwlState("damaged");
    audio.playOxideDamaged();
    openResultModal(false, "GATE OXIDE DAMAGED");
  } else if (allDoped) {
    if (state.stars >= 3) {
      audio.playFlawless();
    } else {
      audio.playPocketDoped(newlyDopedErbium);
    }
    openResultModal(
      true,
      state.stars >= 3 ? "FLAWLESS IMPLANT" : "STAGE CLEARED"
    );
  } else if (outOfBirds) {
    if (newlyDopedAny) audio.playPocketDoped(newlyDopedErbium);
    openResultModal(false, `UNDER-DOPED (${dopedCount} / ${st.pockets.length})`);
  } else if (newlyDopedAny) {
    audio.playPocketDoped(newlyDopedErbium);
    showStageToast("POCKET DOPED — AIM NEXT ION");
  }

  renderBirdQueue();
  updateHud();
}

function openResultModal(cleared, titleText) {
  state.stageDone = true;
  state.stageCleared = cleared;
  const st = currentStage();
  const { dopedCount } = computeStarsAndScore();

  el["res-banner"].textContent = titleText;
  el["res-banner"].classList.toggle("failed", !cleared);
  el["res-score"].textContent = state.score.toLocaleString("en-US");
  const starGlyphs = "★".repeat(state.stars) + "☆".repeat(3 - state.stars);
  el["res-stars"].textContent = cleared
    ? `${starGlyphs} YIELD`
    : `${starGlyphs} INCOMPLETE`;
  el["res-stage-name"].textContent = st.code;
  el["res-seed-tag"].textContent = `SEED ${seedHex()}`;

  el["res-pockets"].textContent = `${dopedCount} / ${st.pockets.length}`;
  el["res-rp"].textContent = `${state.lastShotStats.rpNm.toFixed(1)} nm`;
  el["res-backscatter"].textContent = `${state.lastShotStats.backscatterPct.toFixed(1)}%`;
  el["res-damage"].textContent = `${state.damagePct.toFixed(0)}%`;
  el["res-damage"].className =
    state.damagePct >= 50 ? "spec-v red-text" : "spec-v";

  const hasNext = cleared && state.stageIdx < STAGES.length - 1;
  el["btn-next-label"].textContent = hasNext
    ? `▶ NEXT: ${STAGES[state.stageIdx + 1].code}`
    : cleared
      ? "▶ PLAY STAGE 01"
      : "▶ RETRY STAGE";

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
// 60 FPS OSCILLOSCOPE WAFER & SLINGSHOT RENDERER
// ============================================================================
function drawGameCanvas(now) {
  const canvas = el["game-canvas"];
  if (!canvas) return;
  const ctx = canvas.getContext("2d");
  const vp = getViewport(canvas);
  const { W, H } = vp;
  const st = currentStage();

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

  // Draw CSG Solids (reverse order so high-priority masks draw ON TOP of substrate!)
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

    // Subtle vertical <100> crystal lattice lines when crystalline Si is active
    if (s.isCrystal) {
      ctx.save();
      ctx.strokeStyle = "rgba(62, 224, 232, 0.08)";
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

  // Draw Target Doping Pockets ("The Pigs")
  st.pockets.forEach((p, idx) => {
    const [x0, y0] = vp.toPx(p.lo[0], p.lo[1]);
    const [x1, y1] = vp.toPx(p.hi[0], p.hi[1]);
    const rx = Math.min(x0, x1);
    const ry = Math.min(y0, y1);
    const rw = Math.abs(x1 - x0);
    const rh = Math.abs(y1 - y0);

    const hits = state.pocketHits[idx] || 0;
    const frac = Math.min(1, hits / p.goalHits);
    const done = frac >= 1;

    ctx.save();
    // Fill rises with accumulated dopant dose; lights up brightly when 100% doped!
    ctx.fillStyle = done
      ? p.isErbiumCore
        ? "rgba(232, 121, 249, 0.28)"
        : "rgba(62, 224, 232, 0.23)"
      : "rgba(255, 160, 40, 0.08)";
    ctx.fillRect(rx, ry + rh * (1 - frac), rw, rh * frac);

    ctx.strokeStyle = done ? "#3ee0e8" : p.accent;
    ctx.lineWidth = done ? 2.4 : 1.8;
    if (!done) ctx.setLineDash([6, 4]);
    else {
      ctx.shadowColor = p.isErbiumCore ? "#e879f9" : "#3ee0e8";
      ctx.shadowBlur = 14;
    }
    ctx.strokeRect(rx, ry, rw, rh);
    ctx.setLineDash([]);

    ctx.font = `700 10px ${MONO}`;
    ctx.fillStyle = done ? "#3ee0e8" : p.accent;
    const pctStr = `${Math.min(100, Math.round(frac * 100))}%`;
    ctx.fillText(
      done ? `✓ ${p.label}` : `${p.label} · ${pctStr}`,
      rx + 6,
      ry + 14
    );
    ctx.restore();
  });

  // Faded historical ion trajectories from earlier shots on this stage
  for (const b of state.bursts) {
    ctx.save();
    ctx.strokeStyle = b.color;
    ctx.globalAlpha = 0.16;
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

  // Implanted stopped-ion glowing dots inside wafer
  for (const dot of state.stoppedDots) {
    const [px, py] = vp.toPx(dot.x, dot.y);
    ctx.fillStyle = dot.color;
    ctx.beginPath();
    ctx.arc(px, py, 2.1, 0, Math.PI * 2);
    ctx.fill();
  }

  // Live animated BCA volley in flight!
  if (state.activeBurst) {
    const b = state.activeBurst;
    const prog = Math.min(1, (now - b.startTime) / b.durationMs);
    if (prog > 0.28 && !b.tickPlayed) {
      b.tickPlayed = true;
      audio.playCascadeTick(b.bird.mass, 0.85);
    }

    // Recoil / displaced-atom branches (neon-red/amber knock-on sparks)
    if (prog > 0.22) {
      const rProg = Math.min(1, (prog - 0.22) / 0.65);
      ctx.save();
      ctx.strokeStyle = "rgba(255, 110, 77, 0.55)";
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

    // Primary ion trajectories fanning out at 60 fps
    ctx.save();
    ctx.strokeStyle = b.bird.color;
    ctx.shadowColor = b.bird.glow;
    ctx.shadowBlur = 8;
    ctx.lineWidth = 1.6;
    ctx.globalAlpha = 0.82;
    for (const tr of b.primaryTracks) {
      const lim = Math.max(2, Math.ceil(tr.pts.length * prog));
      ctx.beginPath();
      for (let i = 0; i < lim && i < tr.pts.length; i += 1) {
        const [px, py] = vp.toPx(tr.pts[i][0], tr.pts[i][1]);
        if (i === 0) ctx.moveTo(px, py);
        else ctx.lineTo(px, py);
      }
      ctx.stroke();

      // Leading glowing ion head
      const head = tr.pts[Math.min(tr.pts.length - 1, lim - 1)];
      const [hx, hy] = vp.toPx(head[0], head[1]);
      ctx.fillStyle = "#ffffff";
      ctx.beginPath();
      ctx.arc(hx, hy, 2.2, 0, Math.PI * 2);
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
  // ELECTROSTATIC ION SLINGSHOT CARRIAGE & AIM RETICLE (ANGRY BIRDS LOOP)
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

    // Max-pull ring & dotted ballistic + amorphous LSS range reticle while aiming
    if (state.aim.dragging) {
      ctx.save();
      ctx.strokeStyle = "rgba(62, 224, 232, 0.18)";
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.arc(perchPx, perchPy, MAX_PULL_PX, 0, Math.PI * 2);
      ctx.stroke();
      ctx.restore();
    }

    // Draw aiming trajectory + LSS amorphous range estimate crosshair
    const angleRad = (state.aim.angleDeg * Math.PI) / 180;
    const dx = Math.cos(angleRad);
    const dy = Math.sin(angleRad);
    const hit = raycastFirstSolid(st, PERCH_X_NM, state.beamSpotNm, dx, dy);
    if (hit && (state.aim.dragging || state.started)) {
      const [hx, hy] = vp.toPx(hit.xHit, hit.yHit);
      ctx.save();
      ctx.strokeStyle = state.aim.dragging
        ? bird.color
        : "rgba(198, 205, 214, 0.25)";
      ctx.lineWidth = state.aim.dragging ? 1.8 : 1.1;
      ctx.setLineDash([5, 5]);
      ctx.beginPath();
      ctx.moveTo(perchPx, perchPy);
      ctx.lineTo(hx, hy);
      ctx.stroke();

      // Naive amorphous LSS projected range preview marker inside solid
      const estRp = estimatePreviewRangeNm(bird.sym, state.aim.energyKev);
      const estX = hit.xHit + dx * estRp;
      const estY = hit.yHit + dy * estRp;
      const [ex, ey] = vp.toPx(estX, estY);

      ctx.strokeStyle = "rgba(255, 160, 40, 0.45)";
      ctx.beginPath();
      ctx.moveTo(hx, hy);
      ctx.lineTo(ex, ey);
      ctx.stroke();
      ctx.setLineDash([]);

      ctx.strokeStyle = bird.color;
      ctx.lineWidth = 1.5;
      ctx.beginPath();
      ctx.arc(ex, ey, 6, 0, Math.PI * 2);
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

    // Glowing slingshot elastic electrostatic bands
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

    // Draw the Ion Bird orb itself!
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

    // Gentle pull-back prompt before first shot
    if (state.started && state.shotCounter === 0 && !state.aim.dragging) {
      ctx.font = `700 10px ${MONO}`;
      ctx.fillStyle = "rgba(62, 224, 232, 0.82)";
      ctx.fillText("↖ DRAG ION UP/BACK & RELEASE", perchPx + 22, perchPy + 5);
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
  // Pulling UP/BACK (dyPx < 0) shoots DOWN into wafer; if player drags below perch,
  // mirror vertical component so pulling in either habit aims smoothly into the wafer!
  const pullDist = Math.min(MAX_PULL_PX, Math.hypot(dxPx, dyPx));
  const clampedScale = pullDist > 0 ? pullDist / Math.hypot(dxPx, dyPx) : 0;
  state.aim.pullDxPx = dxPx * clampedScale;
  state.aim.pullDyPx = dyPx * clampedScale;

  // Launch vector in screen coords: if pulled upward (dyPx <= 6), launch opposite pull (-dx, -dy);
  // if dragged downward deep into wafer (dyPx > 14), aim directly toward pointer (dx, dy)!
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

    // Check if grabbing the "⇄ SPOT" rail handle above the fork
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
  }

  return `
[beam]
ion = "${ionSym}"
energy_ev = ${energyEv.toFixed(1)}
tilt_deg = ${tiltDeg.toFixed(2)}
azimuth_deg = 22.0

${targetBlock}

[physics]
potential = "zbl"
stopping = "lindhard-scharff"
free_path = "constant"
primary_cutoff_ev = 8.0
recoil_cutoff_ev = ${recoilCutoff.toFixed(1)}

[physics.energies.Si]
e_d_ev = 15.0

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

    // R_p horizontal marker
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
  const stars = "★".repeat(state.stars) + "☆".repeat(3 - state.stars);
  const text =
    state.score > 0
      ? `${state.score.toLocaleString("en-US")} pts (${stars}) on ${st.code} in lindhard — ${url}`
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
    const { dopedCount } = computeStarsAndScore();
    const blob = await renderScorecardPng({
      stageTitle: st.shortTitle,
      score: state.score,
      stars: state.stars,
      pocketsSummary: `${dopedCount} / ${st.pockets.length} DOPED`,
      lastShotSummary: state.lastShotStats.summary,
      damagePct: state.damagePct,
      seedHex: seedHex(),
      gameCanvas: el["game-canvas"],
      owlImage: state.owlImage,
    });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = `lindhard-stage0${state.stageIdx + 1}-${seedHex().toLowerCase()}.png`;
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

  // Tap darkened backdrop outside result card to replay/advance immediately
  el["result-overlay"].addEventListener("click", (e) => {
    if (e.target === el["result-overlay"]) {
      advanceOrRetryFromModal();
    }
  });

  el["hud-fault-lamp"].addEventListener("click", () => {
    if (state.stageDone) advanceOrRetryFromModal();
  });

  // Keyboard shortcuts: Space / Enter advances or retries; R resets current stage; 1-5 picks ion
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

  // Range Lab wiring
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
    // Pre-warm the universal ZBL quadrature table during the Start screen so shot #1 is <5 ms!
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
