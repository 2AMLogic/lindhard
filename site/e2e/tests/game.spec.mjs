// Browser E2E tests for the ion implantation curling game (/game/).
import { test, expect, canvasColours } from "./fixtures.mjs";

test("built game HTML and JS carry cache-busting asset hashes", async ({ request }) => {
  const htmlRes = await request.get("game/index.html");
  expect(htmlRes.status()).toBe(200);
  const html = await htmlRes.text();
  expect(html).toMatch(/href="\.\/style\.css\?v=[0-9a-f]{16}"/);
  const appMatch = html.match(/src="\.\/app\.js\?v=([0-9a-f]{16})"/);
  expect(appMatch).not.toBeNull();
  const vid = appMatch[1];

  const appRes = await request.get(`game/app.js?v=${vid}`);
  expect(appRes.status()).toBe(200);
  const appJs = await appRes.text();
  expect(appJs).toContain(`../calculator/pkg/lindhard_wasm.js?v=${vid}`);
  expect(appJs).toContain(`../calculator/pkg/lindhard_wasm_bg.wasm?v=${vid}`);
  expect(appJs).toContain(`./audio.js?v=${vid}`);
  expect(appJs).toContain(`./scorecard.js?v=${vid}`);
});

test("vacuum slingshot drag, wafer-target click, and throw button all launch ions", async ({ page }) => {
  await page.setViewportSize({ width: 1280, height: 900 });
  await page.goto("game/index.html");

  // Wait for WASM engine readiness and stone queue initialization.
  await expect(page.locator("#hud-fault-lamp")).toContainText("READY", { timeout: 30_000 });
  await expect(page.locator("#bird-queue .bird-chip")).toHaveCount(3);
  await expect(page.locator("#hud-shots-left")).toHaveText("3 THROWS LEFT");

  await page.locator("#btn-start-game").click();
  await expect(page.locator("#start-overlay")).toBeHidden();
  expect(await canvasColours(page.locator("#game-canvas"))).toBeGreaterThan(8);

  // 1. Launch throw #1 via the explicit Control Deck ▶ THROW button (uses pre-aimed +38° under gate oxide).
  await page.locator("#btn-fire-shot").click();
  await expect(page.locator("#hud-shots-left")).toHaveText("2 THROWS LEFT", { timeout: 10_000 });
  await expect(page.locator("#hud-pockets")).not.toHaveText("— nm", { timeout: 10_000 });

  // 2. Launch throw #2 by clicking inside the wafer beneath the left edge of the house.
  const box = await page.locator("#game-canvas").boundingBox();
  await page.mouse.click(box.x + box.width * 0.45, box.y + box.height * 0.58);
  await expect(page.locator("#hud-shots-left")).toHaveText("1 THROW LEFT", { timeout: 10_000 });
  await expect(page.locator("#result-overlay")).toBeHidden();

  // 3. Launch throw #3 via a vacuum slingshot drag on the left side of the gate oxide.
  const startX = box.x + box.width * 0.28;
  const startY = box.y + box.height * 0.14;
  await page.mouse.move(startX, startY);
  await page.mouse.down();
  await page.mouse.move(startX + 36, startY + 56, { steps: 6 });
  await page.mouse.up();
  await expect(page.locator("#result-overlay")).toBeVisible({ timeout: 10_000 });
  expect(Number((await page.locator("#res-score").innerText()).replace(/,/g, ""))).toBeGreaterThan(0);
});
