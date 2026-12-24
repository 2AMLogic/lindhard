// 1200x675 (2x DPR = 2400x1350) PNG Scorecard Compositor for 2AM LOGIC // lindhard

const MONO = 'ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, "Liberation Mono", "Courier New", monospace';
const SANS = 'ui-sans-serif, system-ui, -apple-system, "Segoe UI", Roboto, Helvetica, Arial, sans-serif';

let cachedOwlPromise = null;

export function preloadScorecardOwl() {
  if (cachedOwlPromise) return cachedOwlPromise;
  cachedOwlPromise = new Promise((resolve) => {
    if (typeof Image === "undefined") {
      resolve(null);
      return;
    }
    const img = new Image();
    img.decoding = "async";
    img.onload = () => resolve(img);
    img.onerror = () => resolve(null);
    img.src = new URL("./brand/owl-hero.webp", import.meta.url).href;
  });
  return cachedOwlPromise;
}

function drawOwlBadge(ctx, owlImg, x, y, w, h) {
  ctx.save();
  ctx.fillStyle = "#0b0e13";
  ctx.strokeStyle = "#232a36";
  ctx.lineWidth = 1.5;
  ctx.beginPath();
  ctx.roundRect(x, y, w, h, 7);
  ctx.fill();
  ctx.stroke();
  if (owlImg && owlImg.complete && owlImg.naturalWidth > 0) {
    ctx.clip();
    const scale = Math.min((w - 4) / owlImg.naturalWidth, (h - 4) / owlImg.naturalHeight);
    const dw = owlImg.naturalWidth * scale;
    const dh = owlImg.naturalHeight * scale;
    ctx.drawImage(owlImg, x + (w - dw) * 0.5, y + (h - dh) * 0.5, dw, dh);
  }
  ctx.restore();
}

export async function renderScorecardPng({
  stageTitle,
  score,
  stars,
  closestCentroidStr,
  closestIonStr,
  ionsInHouseStr,
  lastShotSummary,
  damagePct,
  seedHex,
  gameCanvas,
  owlImage,
}) {
  const resolvedOwl =
    owlImage && owlImage.complete && owlImage.naturalWidth > 0
      ? owlImage
      : await preloadScorecardOwl();

  const W = 1200;
  const H = 675;
  const DPR = 2;
  const canvas = document.createElement("canvas");
  canvas.width = W * DPR;
  canvas.height = H * DPR;
  const ctx = canvas.getContext("2d");
  ctx.scale(DPR, DPR);

  ctx.fillStyle = "#0b0e13";
  ctx.fillRect(0, 0, W, H);

  ctx.strokeStyle = "rgba(35, 42, 54, 0.45)";
  ctx.lineWidth = 1;
  for (let x = 40; x < W; x += 40) {
    ctx.beginPath();
    ctx.moveTo(x, 0);
    ctx.lineTo(x, H);
    ctx.stroke();
  }
  for (let y = 40; y < H; y += 40) {
    ctx.beginPath();
    ctx.moveTo(0, y);
    ctx.lineTo(W, y);
    ctx.stroke();
  }

  ctx.strokeStyle = "#232a36";
  ctx.lineWidth = 2;
  ctx.strokeRect(18, 18, W - 36, H - 36);

  // Header strip
  ctx.fillStyle = "#161b24";
  ctx.fillRect(30, 30, W - 60, 66);
  ctx.strokeStyle = "#232a36";
  ctx.lineWidth = 1;
  ctx.strokeRect(30, 30, W - 60, 66);

  drawOwlBadge(ctx, resolvedOwl, 42, 39, 56, 48);

  ctx.save();
  ctx.font = `800 20px ${SANS}`;
  ctx.fillStyle = "#ffa028";
  ctx.shadowColor = "rgba(255, 160, 40, 0.7)";
  ctx.shadowBlur = 14;
  ctx.fillText("2AM LOGIC", 110, 58);
  ctx.restore();

  ctx.font = `700 20px ${MONO}`;
  ctx.fillStyle = "#232a36";
  ctx.fillText("//", 232, 58);
  ctx.fillStyle = "#ffffff";
  ctx.fillText("lindhard", 264, 58);

  ctx.font = `500 11px ${MONO}`;
  ctx.fillStyle = "#8d97a5";
  ctx.fillText("ION IMPLANTATION CURLING · MONTE CARLO BCA", 110, 80);

  ctx.fillStyle = "#0b0e13";
  ctx.strokeStyle = "#2aa8b0";
  ctx.beginPath();
  ctx.roundRect(W - 236, 46, 190, 34, 4);
  ctx.fill();
  ctx.stroke();
  ctx.font = `700 12px ${MONO}`;
  ctx.fillStyle = "#3ee0e8";
  ctx.textAlign = "center";
  ctx.fillText("MIT RUST → WASM", W - 141, 67);
  ctx.textAlign = "left";

  // Left viewport
  const vx = 30;
  const vy = 110;
  const vw = 716;
  const vh = 492;
  ctx.fillStyle = "#10141b";
  ctx.fillRect(vx, vy, vw, vh);
  ctx.strokeStyle = damagePct >= 100 ? "#ff4d4d" : "#232a36";
  ctx.lineWidth = 1.5;
  ctx.strokeRect(vx, vy, vw, vh);

  if (gameCanvas) {
    ctx.drawImage(gameCanvas, vx + 6, vy + 34, vw - 12, vh - 42);
  }
  ctx.fillStyle = "#161b24";
  ctx.fillRect(vx + 1, vy + 1, vw - 2, 30);
  ctx.font = `700 11px ${MONO}`;
  ctx.fillStyle = "#3ee0e8";
  ctx.fillText(`WAFER HOUSE // ${stageTitle}`, vx + 12, vy + 20);

  // Right telemetry column
  const rx = 762;
  const ry = 110;
  const rw = W - 30 - rx;
  const rh = 492;
  ctx.fillStyle = "#161b24";
  ctx.fillRect(rx, ry, rw, rh);
  ctx.strokeStyle = "#232a36";
  ctx.lineWidth = 1;
  ctx.strokeRect(rx, ry, rw, rh);

  ctx.fillStyle = stars >= 3 ? "#3ee0e8" : "#ffa028";
  ctx.fillRect(rx, ry, rw, 3);

  if (resolvedOwl && resolvedOwl.complete && resolvedOwl.naturalWidth > 0) {
    ctx.save();
    ctx.beginPath();
    ctx.rect(rx + 1, ry + 3, rw - 2, 102);
    ctx.clip();
    ctx.globalCompositeOperation = "lighten";
    ctx.globalAlpha = 0.34;
    const ow = 122;
    const oh = ow * (resolvedOwl.naturalHeight / resolvedOwl.naturalWidth);
    ctx.drawImage(resolvedOwl, rx + rw - ow - 8, ry + 6, ow, oh);
    ctx.restore();
  }

  const starStr = "★".repeat(Math.max(0, stars)) + "☆".repeat(Math.max(0, 3 - stars));
  ctx.font = `700 11px ${MONO}`;
  ctx.fillStyle = "#8d97a5";
  ctx.fillText(`HOUSE SCORE // ${starStr}`, rx + 20, ry + 32);

  ctx.save();
  ctx.font = `800 44px ${MONO}`;
  ctx.fillStyle = "#ffa028";
  ctx.shadowColor = "rgba(255, 160, 40, 0.6)";
  ctx.shadowBlur = 18;
  ctx.fillText(Math.round(score).toLocaleString("en-US"), rx + 20, ry + 82);
  ctx.restore();

  const rows = [
    ["END", stageTitle, "#3ee0e8"],
    ["CLOSEST CENTROID", closestCentroidStr || "--", "#ffffff"],
    ["CLOSEST ION & HOUSE", `${closestIonStr || "--"} · ${ionsInHouseStr || "0"}`, "#3ee0e8"],
    ["LAST THROW", lastShotSummary || "--", "#ffa028"],
    [
      "OXIDE FOULS",
      `${damagePct.toFixed(0)}%`,
      damagePct >= 100 ? "#ff4d4d" : "#c6cdd6",
    ],
    ["SEED & ENGINE", `${seedHex} · ZBL + LS BCA`, "#3ee0e8"],
  ];

  let yCursor = ry + 106;
  for (const [k, v, color] of rows) {
    ctx.fillStyle = "#0b0e13";
    ctx.strokeStyle = "#232a36";
    ctx.beginPath();
    ctx.roundRect(rx + 18, yCursor, rw - 36, 56, 4);
    ctx.fill();
    ctx.stroke();

    ctx.font = `600 10px ${MONO}`;
    ctx.fillStyle = "#8d97a5";
    ctx.fillText(k, rx + 30, yCursor + 20);

    ctx.font = `700 13px ${MONO}`;
    ctx.fillStyle = color;
    ctx.fillText(v, rx + 30, yCursor + 42);

    yCursor += 63;
  }

  ctx.fillStyle = "#161b24";
  ctx.fillRect(30, 614, W - 60, 34);
  ctx.strokeStyle = "#232a36";
  ctx.strokeRect(30, 614, W - 60, 34);

  ctx.font = `700 12px ${MONO}`;
  ctx.fillStyle = "#3ee0e8";
  ctx.fillText("lindhard.2amlogic.com · lindhard.org/game", 46, 635);

  ctx.font = `500 11px ${MONO}`;
  ctx.fillStyle = "#8d97a5";
  ctx.textAlign = "right";
  ctx.fillText("2amlogic.com · github.com/2AMLogic/lindhard", W - 46, 635);
  ctx.textAlign = "left";

  return new Promise((resolve, reject) => {
    canvas.toBlob((blob) => {
      if (blob) resolve(blob);
      else reject(new Error("Canvas PNG export failed"));
    }, "image/png");
  });
}
