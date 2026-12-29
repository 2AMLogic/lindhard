// The simulator page, driven as a reader would: set up a beam and a target,
// run it in the Web Worker, and read the counters, plots and exports.
//
// The cases follow the live-verification list of issue #469. Ion counts are
// small so the suite stays quick; the physics is tested natively and under
// Node (lindhard-wasm/tests), and here the question is whether the page works.
import { mkdirSync, readFileSync, writeFileSync } from "node:fs";
import { join } from "node:path";
import { test, expect, canvasColours, cellNumber } from "./fixtures.mjs";

const DONE = "Done (± is one standard error).";

/** Open the page and wait for the example run it makes on load to finish. */
async function open(page) {
  await page.goto("calculator/simulator.html");
  await expect(page.locator("#status")).toHaveText(DONE, { timeout: 60_000 });
}

/** Fill the scalar fields of the setup. */
async function configure(page, { ion, energyKeV, tilt, ions = 300, mode } = {}) {
  if (ion) await page.locator("#ion").fill(ion);
  if (energyKeV != null) await page.locator("#energy").fill(String(energyKeV));
  if (tilt != null) await page.locator("#tilt").fill(String(tilt));
  if (mode) await page.locator(`#mode-${mode}`).check();
  await page.locator("#ions").fill(String(ions));
}

/**
 * Add a preset layer below the others. The element table has no displacement
 * energy for some elements (Si among them), and the page asks for one: give
 * the 15 eV the default layer uses.
 */
async function addPreset(page, preset) {
  await page.locator("#preset").selectOption(preset);
  await page.locator("#add-layer").click();
  for (const field of await page.locator('#layers input[aria-label^="displacement energy"][placeholder="required"]').all()) {
    if ((await field.inputValue()) === "") await field.fill("15");
  }
}

/** Replace the default Si substrate with a preset substrate. */
async function substrate(page, preset) {
  await page.getByRole("button", { name: "Delete layer" }).click();
  await addPreset(page, preset);
}

async function run(page, { timeout = 60_000 } = {}) {
  await expect(page.locator("#problems-box")).toBeHidden();
  await page.locator("#btn-run").click();
  await expect(page.locator("#status")).toHaveText(DONE, { timeout });
}

async function expectResults(page, ions) {
  await expect(page.locator("#c-done")).toHaveText(`${ions} / ${ions}`);
  await expect(page.locator("#progress")).toHaveJSProperty("value", 1);
  expect(await canvasColours(page.locator("#traj"))).toBeGreaterThan(3);
  await expect(page.locator("#traj-note")).toContainText("recorded histor");
  expect(await page.locator("#traj-legend li").count()).toBeGreaterThanOrEqual(4);
  const plots = page.locator("#plots .plot");
  await expect(plots).toHaveCount(7);
  for (const canvas of await plots.locator("canvas[role=img]").all()) {
    expect(await canvasColours(canvas)).toBeGreaterThan(2);
  }
  expect(await page.locator("#caveats li").count()).toBeGreaterThan(0);
  await expect(page.locator("#dl-json")).toBeEnabled();
  await expect(page.locator("#btn-run")).toBeEnabled();
  await expect(page.locator("#btn-stop")).toBeDisabled();
}

test("the page opens ready to run B at 10 keV into Si", async ({ page }) => {
  await open(page);
  await expect(page.locator("#ion")).toHaveValue("B");
  await expect(page.locator("#energy")).toHaveValue("10");
  await expect(page.locator("#energy-unit")).toHaveValue("keV");
  await expect(page.locator("#layers .layer")).toHaveCount(1);
  await expect(page.locator("#toml")).toHaveValue(/ion = "B"/);
  await expect(page.locator("#problems-box")).toBeHidden();
  await expect(page.locator("#cap-note")).toContainText("ions");
});

test("a short run paints the legend and trajectories as soon as it is done", async ({ page }) => {
  // The last progress report and `finished` can arrive in one animation
  // frame; the final draw must flush the pending report, not discard it.
  await open(page);
  await configure(page, { ion: "B", energyKeV: 10 });
  await run(page);
  expect(await page.locator("#traj-legend li").count()).toBeGreaterThanOrEqual(1);
  expect(await canvasColours(page.locator("#traj"))).toBeGreaterThan(3);
});

for (const [ion, energyKeV] of [["B", 10], ["P", 30], ["As", 50]]) {
  test(`${ion} into Si runs to the end`, async ({ page }) => {
    await open(page);
    await configure(page, { ion, energyKeV });
    await run(page);
    await expectResults(page, 300);
    expect(await cellNumber(page, "c-rp")).toBeGreaterThan(1);
    expect(await cellNumber(page, "c-drp")).toBeGreaterThan(0);
    expect(await cellNumber(page, "c-stopped")).toBeGreaterThan(200);
    await expect(page.locator("#c-vac-mode")).toContainText(/quick|full cascades/);
  });
}

test("the layer stack drawing follows the layers and the tilt", async ({ page }) => {
  await open(page);
  const blocks = page.locator("#stack .stack-block");
  await expect(blocks).toHaveCount(1);
  await addPreset(page, "SiO2");
  await expect(blocks).toHaveCount(2);
  await page.locator("#layers .layer").nth(1).getByRole("button", { name: "Delete layer" }).click();
  await expect(blocks).toHaveCount(1);
  const beam = page.locator("#stack line.stack-beam");
  const before = await beam.getAttribute("y1");
  await page.locator("#tilt").fill("45");
  expect(await beam.getAttribute("y1")).not.toBe(before);
  await expect(page.locator("#stack svg")).toHaveAccessibleDescription(/45° from the surface normal/);
});

// Issue #692: the drawing at normal incidence, and with a name far longer
// than the block it labels.
test("the layer stack drawing at tilt 0 has a level beam and says so", async ({ page }) => {
  await open(page);
  await addPreset(page, "SiO2");
  await page.locator("#tilt").fill("45");
  const beam = page.locator("#stack line.stack-beam");
  expect(await beam.getAttribute("y1")).not.toBe(await beam.getAttribute("y2"));
  await page.locator("#tilt").fill("0");
  await expect(page.locator("#stack svg")).toHaveCount(1);
  expect(await beam.getAttribute("y1")).toBe(await beam.getAttribute("y2"));
  await expect(page.locator("#stack .stack-block")).toHaveCount(2);
  const svg = page.locator("#stack svg");
  await expect(svg).toHaveAccessibleDescription(/^Beam at 0° from the surface normal, /);
  await expect(svg).toHaveAccessibleDescription(/1: Si, [^;]*; 2: SiO2, substrate/);
});

test("a long layer name is shortened inside its block and kept in full for assistive technology", async ({ page }) => {
  const name = "thermally grown silicon dioxide film on the wafer";
  expect(name.length).toBeGreaterThan(40);
  await open(page);
  await page.locator('#layers input[aria-label="name of layer 1"]').fill(name);
  const svg = page.locator("#stack svg");
  await expect(svg).toHaveCount(1);
  await expect(svg).toHaveAccessibleDescription(new RegExp(`1: ${name}, substrate`));
  const label = page.locator("#stack text.stack-text").first();
  // The label's own text node; textContent would also include the child <title>.
  const shown = await label.evaluate((el) => el.firstChild.textContent);
  expect(shown).toMatch(/^[^…]+…$/);
  expect(shown.length).toBeLessThan(name.length);
  await expect(label.locator("title")).toHaveText(name);
  const box = await page.evaluate(() => {
    const t = document.querySelector("#stack text.stack-text").getBBox();
    const b = document.querySelector("#stack path.stack-block").getBBox();
    return { textLeft: t.x, textRight: t.x + t.width, blockLeft: b.x, blockRight: b.x + b.width };
  });
  expect(box.textLeft).toBeGreaterThanOrEqual(box.blockLeft);
  expect(box.textRight).toBeLessThanOrEqual(box.blockRight);
});

test("a thin layer beside a thick one is drawn at a minimum width and marked not to scale", async ({ page }) => {
  await open(page);
  await addPreset(page, "SiO2");
  await addPreset(page, "Cu");
  await expect(page.locator("#stack")).not.toContainText("not to scale");
  await page.locator("#thick-0").fill("1");
  await page.locator("#thick-1").fill("1000");
  await expect(page.locator("#stack")).toContainText("not to scale");
});

test("the setup has no truncated control at phone width", async ({ page }) => {
  await page.setViewportSize({ width: 390, height: 800 });
  await open(page);
  await addPreset(page, "SiO2");
  const clipped = await page.evaluate(() => [...document.querySelectorAll("#setup input, #setup select, #setup label, #setup button")]
    .filter((e) => e.offsetParent !== null && e.scrollWidth > e.clientWidth + 1)
    .map((e) => e.id || e.getAttribute("aria-label") || e.textContent.slice(0, 20)));
  expect(clipped).toEqual([]);
  expect(await page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth)).toBe(true);
});

test("As into SiO2 on Si runs with two layers built in the form", async ({ page }) => {
  await open(page);
  await configure(page, { ion: "As", energyKeV: 50 });
  await addPreset(page, "SiO2");
  await page.locator("#layers .layer").nth(1).getByRole("button", { name: "Move up" }).click();
  await page.locator("#thick-0").fill("10");
  await page.locator("#semi-1").check();
  await expect(page.locator("#layers .layer")).toHaveCount(2);
  await expect(page.locator("#toml")).toHaveValue(/substrate = "Si"[\s\S]*material = "SiO2"\s+thickness_nm = 10\.0/);
  await run(page);
  await expectResults(page, 300);
  expect(await cellNumber(page, "c-rp")).toBeGreaterThan(10);
});

test("the repository's two-layer example loads from its file and runs", async ({ page }) => {
  await open(page);
  const example = new URL("../../../examples/as_50keV_si_sio2.toml", import.meta.url);
  await page.locator("#load").setInputFiles({
    name: "as_50keV_si_sio2.toml", mimeType: "text/plain", buffer: readFileSync(example),
  });
  await expect(page.locator("#status")).toHaveText("Loaded as_50keV_si_sio2.toml.");
  await expect(page.locator("#ion")).toHaveValue("As");
  await expect(page.locator("#layers .layer")).toHaveCount(2);
  await page.locator("#ions").fill("300");
  await run(page);
  await expectResults(page, 300);
});

// The crystal fieldset, driven as a reader would: enable it, read the TOML it
// writes, load the repository's crystal example back, and keep the lattice on
// the same material while the stack around it changes. The crystal's layer
// indices are positional, so every layer mutation must remap them: a move
// that silently re-pointed the lattice at another material would run
// end-to-end without a single warning (the defect this guards against).
test("the crystal fieldset writes the crystal tables and drops the ion count", async ({ page }) => {
  await open(page);
  // A crystal run costs ~17x per ion: enabling the crystal drops the
  // amorphous default of 10000 to a usable 2000, but keeps a count the user
  // chose. The page opens on its 1000-ion example, so restore the default.
  await expect(page.locator("#ions")).toHaveValue("1000");
  await page.locator("#ions").fill("10000");
  await page.locator("#crystal-on").check();
  await expect(page.locator("#ions")).toHaveValue("2000");
  await expect(page.locator("#crystal-controls")).toBeVisible();
  await page.locator("#crystal-preset").selectOption("Si");
  await page.locator("#cn-0").fill("0");
  await page.locator("#cn-1").fill("0");
  await page.locator("#cn-2").fill("1");
  await page.locator("#cr-0").fill("0");
  await page.locator("#cr-1").fill("1");
  await page.locator("#cr-2").fill("0");
  await page.locator("#crystal-wafer").fill("45");
  await page.locator("#crystal-temp").fill("150");
  await page.locator("#azimuth").fill("22");
  await expect(page.locator("#toml")).toHaveValue(/azimuth_deg = 22/);
  await expect(page.locator("#toml")).toHaveValue(
    /\[\[crystal\]\]\nlayers = \[0\]\npreset = "Si"\nnormal = \[0, 0, 1\]\nreference = \[0, 1, 0\]\nwafer_rotation_deg = 45\.0\n\n\[crystal\.thermal\]\ntemperature_k = 150\.0/);
  await page.locator("#crystal-on").uncheck();
  await expect(page.locator("#toml")).not.toHaveValue(/\[\[crystal\]\]/);
});

test("the crystal example loads from its file and the controls round-trip it", async ({ page }) => {
  await open(page);
  const example = new URL("../../../examples/b_5keV_si_crystal.toml", import.meta.url);
  await page.locator("#load").setInputFiles({
    name: "b_5keV_si_crystal.toml", mimeType: "text/plain", buffer: readFileSync(example),
  });
  await expect(page.locator("#status")).toHaveText("Loaded b_5keV_si_crystal.toml.");
  await expect(page.locator("#crystal-on")).toBeChecked();
  await expect(page.locator("#crystal-controls")).toBeVisible();
  await expect(page.locator("#crystal-preset")).toHaveValue("Si");
  await expect(page.locator("#azimuth")).toHaveValue("22");
  await expect(page.locator("#crystal-wafer")).toHaveValue("0");
  await expect(page.locator("#crystal-temp")).toHaveValue("300");
  await expect(page.locator("#cn-2")).toHaveValue("1");
  await expect(page.locator("#cr-1")).toHaveValue("1");
  await expect(page.locator('#crystal-layers input[data-layer="0"]')).toBeChecked();
  // The regenerated tables carry the file's values, so Run gets the same setup.
  const toml = await page.locator("#toml").inputValue();
  for (const line of [
    "azimuth_deg = 22.0", "[[crystal]]", "layers = [0]", 'preset = "Si"',
    "normal = [0, 0, 1]", "reference = [0, 1, 0]", "wafer_rotation_deg = 0.0",
    "[crystal.thermal]", "temperature_k = 300.0",
  ]) {
    expect(toml, line).toContain(line);
  }
});

test("moving or deleting a layer keeps the lattice on the same material", async ({ page }) => {
  await open(page);
  const example = new URL("../../../examples/as_50keV_si_sio2.toml", import.meta.url);
  await page.locator("#load").setInputFiles({
    name: "as_50keV_si_sio2.toml", mimeType: "text/plain", buffer: readFileSync(example),
  });
  await expect(page.locator("#layers .layer")).toHaveCount(2);
  await page.locator("#crystal-on").check();
  // The handler picks the substrate: layer 2, Si.
  await expect(page.locator('#crystal-layers input[data-layer="1"]')).toBeChecked();
  await expect(page.locator('#crystal-layers label:has(input[data-layer="1"])')).toHaveText(/2: Si$/);
  // Moving the Si substrate up: the lattice must follow the Si, not the
  // position it held (which is SiO2 after the swap).
  await page.locator("#layers .layer").nth(1).getByRole("button", { name: "Move up" }).click();
  await expect(page.locator("#toml")).toHaveValue(/^layers = \[0\]$/m);
  await expect(page.locator('#crystal-layers input[data-layer="0"]')).toBeChecked();
  await expect(page.locator('#crystal-layers label:has(input[data-layer="0"])')).toHaveText(/1: Si$/);
  // Deleting the SiO2 layer below it keeps the Si on the lattice.
  await page.locator("#layers .layer").nth(1).getByRole("button", { name: "Delete layer" }).click();
  await expect(page.locator("#toml")).toHaveValue(/^layers = \[0\]$/m);
  await expect(page.locator('#crystal-layers input[data-layer="0"]')).toBeChecked();
  // Deleting the crystallized layer itself drops the index and says so.
  await page.locator("#layers .layer").nth(0).getByRole("button", { name: "Delete layer" }).click();
  await expect(page.locator("#problems-box")).toBeVisible();
  await expect(page.locator("#problems")).toContainText("crystal.layers");
  await expect(page.locator("#btn-run")).toBeDisabled();
});

test("a file that is not a lindhard input is refused with a message", async ({ page }) => {
  await open(page);
  await page.locator("#load").setInputFiles({ name: "notes.toml", mimeType: "text/plain", buffer: Buffer.from("this is = = not toml") });
  await expect(page.locator("#status")).toHaveClass("error");
  await expect(page.locator("#status")).toContainText("notes.toml was not loaded");
  await expect(page.locator("#ion")).toHaveValue("B");
});

test("Ar into Cu with full cascades sputters", async ({ page }) => {
  await open(page);
  await configure(page, { ion: "Ar", energyKeV: 1, tilt: 0, mode: "full" });
  await substrate(page, "Cu");
  await run(page);
  await expectResults(page, 300);
  expect(await cellNumber(page, "c-sput")).toBeGreaterThan(0);
  expect(await cellNumber(page, "c-vac")).toBeGreaterThan(0);
  // Recoils are drawn: hiding the cascades leaves fewer segments.
  const segments = async () => Number((await page.locator("#traj-note").innerText()).match(/(\d+) segments/)[1]);
  const withCascades = await segments();
  await page.locator("#traj-cascades").uncheck();
  expect(await segments()).toBeLessThan(withCascades);
  await page.locator("#traj-view").selectOption("end");
  expect(await canvasColours(page.locator("#traj"))).toBeGreaterThan(3);
});

test("the 3D trajectory view draws, turns with a drag and the keys, and resets", async ({ page }) => {
  await open(page);
  await configure(page, {});
  await run(page);
  const canvas = page.locator("#traj");
  const flat = await canvas.boundingBox();
  await expect(page.locator("#traj-reset")).toBeHidden();
  await page.locator("#traj-view").selectOption("3d");
  await expect(page.locator("#traj-reset")).toBeVisible();
  await expect(page.locator("#traj-note")).toContainText("Equal scale on all three axes");
  await expect.poll(async () => (await canvas.boundingBox()).height).toBeGreaterThan(flat.height * 1.2);
  expect(await canvasColours(canvas)).toBeGreaterThan(3);
  const picture = () => canvas.evaluate((c) => c.toDataURL());
  const home = await picture();
  await canvas.scrollIntoViewIfNeeded();
  const box = await canvas.boundingBox();
  await page.mouse.move(box.x + box.width / 2, box.y + box.height / 2);
  await page.mouse.down();
  await page.mouse.move(box.x + box.width / 2 + 90, box.y + box.height / 2 + 25, { steps: 5 });
  await page.mouse.up();
  await expect.poll(picture).not.toBe(home);
  const dragged = await picture();
  await canvas.focus();
  await page.keyboard.press("ArrowLeft");
  await expect.poll(picture).not.toBe(dragged);
  await page.locator("#traj-reset").click();
  await expect.poll(picture).toBe(home);
  // The flat views are unchanged by a drag.
  await page.locator("#traj-view").selectOption("side");
  await expect(page.locator("#traj-reset")).toBeHidden();
  expect(await canvasColours(canvas)).toBeGreaterThan(3);
});

test("in the two-column layout the Setup column stacks its panels and nothing overlaps", async ({ page }) => {
  await page.setViewportSize({ width: 1440, height: 900 });
  await open(page);
  const setup = await page.locator("#setup").boundingBox();
  // Ion, Calculation and Target layers each take the column's width.
  for (const box of await page.locator("#setup fieldset:visible").all()) {
    expect((await box.boundingBox()).width).toBeGreaterThan(setup.width * 0.85);
  }
  // The layer form has the column to itself, and the stack drawing sits below it.
  const layers = await page.locator("#layers").boundingBox();
  const stack = await page.locator("figure.stack").boundingBox();
  expect(layers.width).toBeGreaterThan(setup.width * 0.75);
  expect(stack.y).toBeGreaterThanOrEqual(layers.y + layers.height);
  // No control of the layer runs past the layer's box.
  const layer = page.locator("#layers .layer").first();
  const edge = await layer.boundingBox();
  for (const control of await layer.locator("input, select, button").all()) {
    const b = await control.boundingBox();
    expect(b.x + b.width).toBeLessThanOrEqual(edge.x + edge.width + 0.5);
  }
});

test("a thin film that transmits every ion draws without error", async ({ page }) => {
  await open(page);
  await configure(page, { ion: "H", energyKeV: 500, tilt: 0 });
  await page.locator("#semi-0").uncheck();
  await page.locator("#thick-0").fill("10");
  await run(page);
  await expect(page.locator("#c-done")).toHaveText("300 / 300");
  expect(await cellNumber(page, "c-trans")).toBeGreaterThan(0.99);
  await expect(page.locator("#c-stopped")).toHaveText("0");
  await expect(page.locator("#plots .plot")).toHaveCount(7);
});

test("oblique incidence at 60 degrees runs", async ({ page }) => {
  await open(page);
  await configure(page, { tilt: 60 });
  await run(page);
  await expectResults(page, 300);
});

test("the same seed gives the same counters, and another seed does not", async ({ page }) => {
  await open(page);
  await configure(page, {});
  const once = async () => {
    await run(page);
    return page.locator("#counters").innerText();
  };
  const first = await once();
  expect(await once()).toBe(first);
  await page.locator("#seed").fill("7");
  expect(await once()).not.toBe(first);
});

test("pause holds the run, resume continues it, stop ends it", async ({ page }) => {
  await open(page);
  await configure(page, { ion: "Ar", energyKeV: 5, tilt: 0, mode: "full", ions: 100000 });
  await substrate(page, "Cu");
  await page.locator("#btn-run").click();
  await expect(page.locator("#status")).toHaveText("Running…");
  const done = async () => Number((await page.locator("#c-done").innerText()).split("/")[0]);
  await expect.poll(done).toBeGreaterThan(0);

  await page.locator("#btn-pause").click();
  await expect(page.locator("#status")).toHaveText("Paused.");
  // Pause takes effect within one step of the worker (about 50 ms).
  await page.waitForTimeout(500);
  const held = await done();
  await page.waitForTimeout(700);
  expect(await done()).toBe(held);
  expect(held).toBeLessThan(100000);
  // One control pauses and resumes: its label flips.
  await expect(page.locator("#btn-pause")).toHaveText("Resume");
  await expect(page.locator("#btn-resume")).toHaveCount(0);

  await page.locator("#btn-pause").click();
  await expect(page.locator("#btn-pause")).toHaveText("Pause");
  await expect.poll(done).toBeGreaterThan(held);

  await page.locator("#btn-stop").click();
  await expect(page.locator("#status")).toContainText(/^Stopped after \d+ of 100000 ions\.$/);
  await expect(page.locator("#btn-run")).toBeEnabled();
});

test("the input file, the report, the plots and the picture download", async ({ page }) => {
  await open(page);
  await configure(page, {});
  const save = async (click) => {
    const [download] = await Promise.all([page.waitForEvent("download"), click()]);
    return { name: download.suggestedFilename(), body: readFileSync(await download.path()) };
  };

  await page.locator("#input-file > summary").click();
  const toml = await save(() => page.locator("#download").click());
  expect(toml.name).toBe("lindhard-input.toml");
  expect(toml.body.toString()).toBe(await page.locator("#toml").inputValue());

  await run(page);

  const report = await save(() => page.locator("#dl-json").click());
  expect(report.name).toBe("lindhard-report.json");
  expect(Object.keys(JSON.parse(report.body.toString())).length).toBeGreaterThan(0);

  const png = await save(() => page.locator("#dl-png").click());
  expect(png.name).toBe("lindhard-trajectories.png");
  expect(png.body.subarray(0, 8).toString("latin1")).toBe("\x89PNG\r\n\x1a\n");

  const buttons = page.locator("#plots .plot").getByRole("button", { name: "Download CSV" });
  await expect(buttons).toHaveCount(7);
  for (const button of await buttons.all()) {
    const csv = await save(() => button.click());
    expect(csv.name).toMatch(/^lindhard-[a-z-]+\.csv$/);
    const lines = csv.body.toString().trim().split("\n");
    expect(lines.length, csv.name).toBeGreaterThan(1);
    expect(lines[0], csv.name).toContain(",");
  }
});

test("a setup the page cannot run is explained and Run is disabled", async ({ page }) => {
  await open(page);
  await page.locator("#ions").fill("200000");
  await expect(page.locator("#problems-box")).toBeVisible();
  await expect(page.locator("#problems")).toContainText("run.ions");
  await expect(page.locator("#btn-run")).toBeDisabled();
  await page.locator("#ions").fill("300");
  await page.locator("#ion").fill("Xx");
  await expect(page.locator("#problems-box")).toBeVisible();
  await page.locator("#ion").fill("B");
  await expect(page.locator("#problems-box")).toBeHidden();
});

test("the tabs and the run work from the keyboard on a phone", async ({ page }) => {
  await page.setViewportSize({ width: 390, height: 844 });
  await open(page);
  await configure(page, {});
  await page.locator("#tab-setup").focus();
  await page.keyboard.press("ArrowRight");
  await expect(page.locator("#tab-run")).toBeFocused();
  await expect(page.locator("#tab-run")).toHaveAttribute("aria-selected", "true");
  await expect(page.locator("#run")).toBeVisible();
  await expect(page.locator("#setup")).toBeHidden();
  // The run bar is outside both panels: Run is reachable from either tab.
  await page.locator("#btn-run").focus();
  await page.keyboard.press("Enter");
  await expect(page.locator("#status")).toHaveText(DONE, { timeout: 60_000 });
  await page.locator("#tab-run").focus();
  await page.keyboard.press("ArrowLeft");
  await expect(page.locator("#setup")).toBeVisible();
  await expect(page.locator("#btn-run")).toBeVisible();
});

test("the run is operable from the keyboard on a desktop: Run, Pause, Stop", async ({ page }) => {
  await open(page);
  await configure(page, { ion: "Ar", energyKeV: 5, tilt: 0, mode: "full", ions: 100000 });
  await substrate(page, "Cu");
  await page.locator("#btn-run").focus();
  await page.keyboard.press("Enter");
  await expect(page.locator("#status")).toHaveText("Running…");
  await page.locator("#btn-pause").focus();
  await page.keyboard.press("Enter");
  await expect(page.locator("#status")).toHaveText("Paused.");
  await page.locator("#btn-stop").focus();
  await page.keyboard.press("Enter");
  await expect(page.locator("#status")).toContainText(/^Stopped after/);
});

test("at 1440 px the inputs, the run bar and the results are visible together", async ({ page }) => {
  await page.setViewportSize({ width: 1440, height: 900 });
  await open(page);
  await expect(page.locator("nav[role=tablist]")).toBeHidden();
  await expect(page.locator("#setup")).toBeVisible();
  await expect(page.locator("#run")).toBeVisible();
  await expect(page.getByRole("button", { name: "Run", exact: true })).toHaveCount(1);
  await configure(page, {});
  await run(page);
  await expectResults(page, 300);
  const box = async (sel) => page.locator(sel).boundingBox();
  const setup = await box("#setup"), tile = await box("#c-rp"), bar = await box("#runbar");
  expect(tile.x).toBeGreaterThan(setup.x + setup.width - 1);
  expect(bar.x).toBeGreaterThan(setup.x + setup.width - 1);
  // The caveats, the standard-error note and the validation link need no click.
  await expect(page.locator("#caveats li").first()).toBeVisible();
  await expect(page.locator("#strip")).toContainText("± is one standard error");
  await expect(page.locator("#strip a")).toHaveAttribute("href", /validation\.md$/);
  // Plots sit two across.
  const plots = await page.locator("#plots-main .plot").all();
  expect((await plots[0].boundingBox()).y).toBeCloseTo((await plots[1].boundingBox()).y, 0);
  expect(await page.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth)).toBeLessThanOrEqual(0);
});

test("the layout follows the width and a run survives a resize across 64rem", async ({ page }) => {
  await open(page);
  await configure(page, {});
  await run(page);
  const before = await page.locator("#counters").innerText();
  await page.setViewportSize({ width: 700, height: 900 });
  await expect(page.locator("nav[role=tablist]")).toBeVisible();
  // The run made at desktop width stays on screen when the window narrows.
  await expect(page.locator("#run")).toBeVisible();
  await expect(page.locator("#setup")).toBeHidden();
  await page.locator("#tab-setup").click();
  await expect(page.locator("#setup")).toBeVisible();
  await expect(page.locator("#run")).toBeHidden();
  await page.locator("#tab-run").click();
  await expect(page.locator("#counters")).toBeVisible();
  expect(await page.locator("#counters").innerText()).toBe(before);
  await page.setViewportSize({ width: 1280, height: 800 });
  await expect(page.locator("#setup")).toBeVisible();
  await expect(page.locator("#run")).toBeVisible();
  await expect(page.locator("#status")).toHaveText(DONE);
});

test("the page runs the example on load, labelled, with the same tiles for every visitor", async ({ page, browser }) => {
  await page.goto("calculator/simulator.html");
  // The form stays usable while the example runs.
  await expect(page.locator("#example-label")).toHaveText("Example run: 1000 ions, seed 1.");
  await expect(page.locator("#ions")).toHaveValue("1000");
  await expect(page.locator("#seed")).toHaveValue("1");
  await expect(page.locator("#ion")).toBeEnabled();
  await expect(page.locator("#status")).toHaveText(DONE, { timeout: 60_000 });
  await expect(page.locator("#c-done")).toHaveText("1000 / 1000");
  await expect(page.locator("#counters")).toBeVisible();
  expect(await canvasColours(page.locator("#plots .plot canvas[role=img]").first())).toBeGreaterThan(2);
  const tiles = await page.locator("#counters").innerText();
  // A second visitor gets the same example.
  const other = await (await browser.newContext()).newPage();
  await other.goto(page.url());
  await expect(other.locator("#status")).toHaveText(DONE, { timeout: 60_000 });
  expect(await other.locator("#counters").innerText()).toBe(tiles);
  await other.context().close();
});

test("the first edit or a Run replaces the example label, and the examples still load", async ({ page }) => {
  await open(page);
  await expect(page.locator("#example-label")).toBeVisible();
  await page.locator("#seed").fill("2");
  await expect(page.locator("#example-label")).toBeHidden();
  await page.reload();
  await expect(page.locator("#status")).toHaveText(DONE, { timeout: 60_000 });
  await expect(page.locator("#example-label")).toBeVisible();
  await page.locator("#btn-run").click();
  await expect(page.locator("#example-label")).toBeHidden();
  await expect(page.locator("#status")).toHaveText(DONE, { timeout: 60_000 });
  await page.locator('#examples [data-example="as-sio2-si"]').click();
  await expect(page.locator("#ion")).toHaveValue("As");
  await expect(page.locator("#layers .layer")).toHaveCount(2);
  await page.locator('#examples [data-example="ar-cu"]').click();
  await expect(page.locator("#mode-full")).toBeChecked();
  await expect(page.locator("#layers .layer")).toHaveCount(1);
});

test("a Run during the example run replaces it", async ({ page }) => {
  await page.goto("calculator/simulator.html");
  await expect(page.locator("#btn-run")).toBeEnabled();
  await page.locator("#seed").fill("2");
  await page.locator("#btn-run").click();
  await expect(page.locator("#status")).toHaveText(DONE, { timeout: 60_000 });
  await expect(page.locator("#example-label")).toBeHidden();
});

test("a value and its error share a decimal place, the error to two figures", async ({ page }) => {
  await open(page);
  const fmt = (v, e) => page.evaluate(async ([v, e]) => (await import("./run_view.js")).roundToError(v, e), [v, e]);
  expect(await fmt(46.38, 0.999)).toEqual({ value: "46.4", err: "1.0" });
  expect(await fmt(46.38, 0.131)).toEqual({ value: "46.38", err: "0.13" });
  expect(await fmt(56789.4, 1234)).toEqual({ value: "56800", err: "1200" });
  expect(await fmt(5, 0)).toEqual({ value: "5", err: "0" });
  expect(await fmt(3, null)).toEqual({ value: "3", err: null });
  await configure(page, {});
  await run(page);
  await expect(page.locator("#c-rp .err")).toHaveText(/^± \d+(\.\d+)? nm$/);
});

for (const scheme of ["light", "dark"]) {
  test(`the ${scheme} system setting renders dark on-brand page and canvases`, async ({ page }) => {
    await page.emulateMedia({ colorScheme: scheme });
    await open(page);
    await configure(page, {});
    await run(page);
    await expectResults(page, 300);
    const luminance = (rgb) => rgb.reduce((a, b) => a + b, 0) / 3;
    const body = await page.evaluate(() => getComputedStyle(document.body).backgroundColor.match(/\d+/g).map(Number));
    // The corner of a plot is its background.
    const corner = await page.locator("#plots canvas[role=img]").first().evaluate((c) => Array.from(c.getContext("2d").getImageData(c.width - 2, 2, 1, 1).data.slice(0, 3)));
    expect(luminance(body)).toBeLessThan(80);
    expect(luminance(corner)).toBeLessThan(80);
  });
}

test("species are told apart without colour: toggles and dash patterns are named", async ({ page }) => {
  await open(page);
  await configure(page, { ion: "As", energyKeV: 50, mode: "full" });
  await addPreset(page, "SiO2");
  await run(page);
  const legend = await page.locator("#traj-legend").innerText();
  for (const word of ["solid", "dashed", "dotted"]) expect(legend).toContain(word);
  expect(legend).not.toContain("circle");
  const boxes = page.locator("#traj-legend input[type=checkbox]");
  expect(await boxes.count()).toBeGreaterThanOrEqual(2);
  const segments = async () => Number((await page.locator("#traj-note").innerText()).match(/(\d+) segments/)[1]);
  const all = await segments();
  await boxes.nth(0).uncheck();
  expect(await segments()).toBeLessThan(all);
  await boxes.nth(0).check();
  expect(await segments()).toBe(all);
});

test("the page is usable at 1280 px", async ({ page }) => {
  await page.setViewportSize({ width: 1280, height: 800 });
  await open(page);
  await configure(page, {});
  await run(page);
  await expectResults(page, 300);
  expect(await page.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth)).toBeLessThanOrEqual(0);
});

// Issue #668: Setup fits one 1440x900 screen for a one-layer target. Since
// issue #666 Setup is the sticky left column of the two-column layout, a
// panel at most one viewport tall that scrolls inside itself, so its controls
// no longer all end above 900 px of page height (they measured 1557 px in the
// 22-28 rem column). What is held now: the panel is sticky, is no taller than
// the screen, and the Run button in the run bar is on that first screen.
test("Setup's panel fits a 1440x900 screen for a one-layer target", async ({ page }) => {
  await page.setViewportSize({ width: 1440, height: 900 });
  await open(page);
  await expect(page.locator("#layers .layer")).toHaveCount(1);
  const setup = await page.evaluate(() => {
    const e = document.querySelector("#setup");
    return { position: getComputedStyle(e).position, overflowY: getComputedStyle(e).overflowY, height: e.getBoundingClientRect().height };
  });
  expect(setup.position).toBe("sticky");
  expect(setup.overflowY).toBe("auto");
  expect(setup.height).toBeLessThanOrEqual(900);
  const run = await page.locator("#btn-run").boundingBox();
  expect(run.y + run.height).toBeLessThanOrEqual(900);
});

test("Setup and Results fit a phone screen", async ({ page }) => {
  await page.setViewportSize({ width: 390, height: 844 });
  await open(page);
  const overflow = () => page.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth);
  expect(await overflow()).toBeLessThanOrEqual(0);
  await configure(page, {});
  // The run controls are reachable from Setup, and Run switches to Results.
  await expect(page.locator("#setup")).toBeVisible();
  await expect(page.locator("#btn-run")).toBeVisible();
  await run(page);
  await expect(page.locator("#run")).toBeVisible();
  expect(await overflow()).toBeLessThanOrEqual(0);
  await expect(page.locator("#traj")).toBeVisible();
});

// Issue #469 asks that the page work offline after its first load. The
// service worker (issue #653) precaches the files each run's Worker fetches.
test("a second run works after the network is gone", async ({ page, context }) => {
  await open(page);
  // The worker answers fetches only once it is active and controls the page.
  await page.evaluate(() => navigator.serviceWorker.ready);
  await page.waitForFunction(() => navigator.serviceWorker.controller !== null);
  await configure(page, {});
  await run(page);
  await context.setOffline(true);
  await page.locator("#btn-run").click();
  await expect(page.locator("#status")).toHaveText(DONE, { timeout: 60_000 });
  await expectResults(page, 300);
});

// Issue #691: "Add element" called an `el` that simulator.js never imported.
test("Add element appends a row without a page error", async ({ page }) => {
  const errors = [];
  page.on("pageerror", (e) => errors.push(e.message));
  await open(page);
  const rows = page.locator("#layers .layer").first().locator(".el-row");
  const before = await rows.count();
  await page.locator("#layers .layer").first().getByRole("button", { name: "Add element" }).click();
  await expect(rows).toHaveCount(before + 1);
  expect(errors).toEqual([]);
});

// Issue #674: canvases are sized from their CSS box and the pixel ratio, and
// redrawn when the box or the colour scheme changes.
const CANVASES = "#traj, #plots canvas[role=img]";

/** For each canvas: bitmap size, CSS content-box size and the ratio in force. */
const canvasSizes = (page) =>
  page.evaluate((sel) => Array.from(document.querySelectorAll(sel), (c) => ({
    w: c.width, h: c.height, cw: c.clientWidth, ch: c.clientHeight, dpr: window.devicePixelRatio,
    right: c.getBoundingClientRect().right,
  })), CANVASES);

test.describe("canvases at device pixel ratio 2", () => {
  test.use({ deviceScaleFactor: 2, viewport: { width: 390, height: 844 } });

  test("the bitmap is the CSS size times the pixel ratio and nothing overflows at 390 px", async ({ page }) => {
    await open(page);
    await configure(page, {});
    await run(page);
    await expectResults(page, 300);
    const sizes = await canvasSizes(page);
    expect(sizes.length).toBeGreaterThan(1);
    for (const c of sizes) {
      expect(c.dpr).toBe(2);
      expect(c.w).toBe(Math.round(c.cw * 2));
      expect(c.h).toBe(Math.round(c.ch * 2));
      expect(c.right).toBeLessThanOrEqual(390);
    }
  });
});

test("resizing the viewport redraws every canvas at the new size", async ({ page }) => {
  await page.setViewportSize({ width: 1280, height: 800 });
  await open(page);
  await configure(page, {});
  await run(page);
  await expectResults(page, 300);
  const wide = await canvasSizes(page);
  await page.setViewportSize({ width: 390, height: 844 });
  await expect.poll(async () => (await canvasSizes(page)).every((c) => c.w === c.cw * c.dpr)).toBe(true);
  const narrow = await canvasSizes(page);
  expect(narrow[0].w).toBeLessThan(wide[0].w);
  for (const c of narrow) expect(c.right).toBeLessThanOrEqual(390);
  expect(await canvasColours(page.locator("#traj"))).toBeGreaterThan(3);
});

test("switching the colour scheme redraws the canvases without a reload", async ({ page }) => {
  await page.emulateMedia({ colorScheme: "light" });
  await open(page);
  await configure(page, {});
  await run(page);
  await expectResults(page, 300);
  // Both system settings keep the dark palette. The expected colours are the
  // page's own custom properties: a plot's corner is the --bg background, the
  // trajectory view's lies in a --panel layer band that runs to the edge.
  const palette = () => page.evaluate(() => {
    const ctx = document.createElement("canvas").getContext("2d");
    const css = getComputedStyle(document.documentElement);
    return Object.fromEntries(["bg", "panel"].map((name) => {
      ctx.fillStyle = css.getPropertyValue(`--${name}`).trim();
      ctx.fillRect(0, 0, 1, 1);
      return [name, Array.from(ctx.getImageData(0, 0, 1, 1).data.slice(0, 3))];
    }));
  });
  const corners = () => page.locator(CANVASES).evaluateAll((cs) =>
    cs.map((c) => [c.id, Array.from(c.getContext("2d").getImageData(c.width - 2, 2, 1, 1).data.slice(0, 3)).join(",")]));
  for (const colorScheme of ["light", "dark", "light"]) {
    await page.emulateMedia({ colorScheme });
    const { bg, panel } = await palette();
    for (const rgb of [bg, panel]) expect(Math.max(...rgb), `dark under ${colorScheme}`).toBeLessThan(64);
    await expect.poll(async () => (await corners()).length).toBeGreaterThan(1);
    await expect.poll(async () => (await corners()).filter(([id, rgb]) => rgb !== (id === "traj" ? panel : bg).join(",")),
      `canvases off the palette under ${colorScheme}`).toEqual([]);
  }
});

test("the PNG export has a fixed size, whatever the window", async ({ page }) => {
  const size = async (w) => {
    await page.setViewportSize({ width: w, height: 800 });
    const [download] = await Promise.all([page.waitForEvent("download"), page.locator("#dl-png").click()]);
    const body = readFileSync(await download.path());
    return [body.readUInt32BE(16), body.readUInt32BE(20)]; // IHDR width, height
  };
  await page.setViewportSize({ width: 1280, height: 800 });
  await open(page);
  await configure(page, {});
  await run(page);
  const big = await size(1280);
  expect(big).toEqual([1800, 720]);
  expect(await size(390)).toEqual(big);
});

// ---- electron and dynamic runs of an input file (issue #1113) ----------------

const repoFile = (path) => readFileSync(new URL(`../../../${path}`, import.meta.url));
const upload = (name, buffer) => ({ name, mimeType: "text/plain", buffer });

/** Run what is in the input-file panel and wait for the status to say it is done. */
async function runFile(page, done) {
  await page.locator("#file-run").click();
  await expect(page.locator("#status")).toHaveText(done, { timeout: 150_000 });
}

async function downloadText(page, button) {
  const [file] = await Promise.all([page.waitForEvent("download"), button.click()]);
  return readFileSync(await file.path(), "utf8");
}

/** Every plot of the file run has been painted. */
async function expectFilePlots(page, count) {
  const plots = page.locator("#file-plots .plot");
  await expect(plots).toHaveCount(count);
  for (const canvas of await plots.locator("canvas[role=img]").all()) expect(await canvasColours(canvas)).toBeGreaterThan(2);
}

async function openFilePanel(page) {
  await open(page);
  await page.locator("#file-runs > summary").click();
}

test("an electron preset runs and is labelled as synthetic data", async ({ page }) => {
  test.setTimeout(240_000); // the cross-section tables take a while to build
  await openFilePanel(page);
  await page.locator('[data-file-preset="e-si"]').click();
  await expect(page.locator("#file-synthetic")).toBeVisible();
  await expect(page.locator("#file-synthetic")).toContainText("SYNTHETIC");
  const toml = await page.locator("#file-text").inputValue();
  await page.locator("#file-text").fill(toml.replace("histories = 1000", "histories = 48"));
  await runFile(page, "Done: 48 of 48 histories.");
  await expect(page.locator("#file-results-synthetic")).toBeVisible();
  await expect(page.locator("#file-results-synthetic")).toContainText("SYNTHETIC");
  await expect(page.locator("#results")).toBeHidden();
  await expect(page.locator("#file-tiles")).toContainText("48");
  expect(await canvasColours(page.locator("#e-traj"))).toBeGreaterThan(3);
  await expect(page.locator("#e-traj-note")).toContainText("recorded histor");
  await expect(page.locator("#e-budget")).toContainText("Deposited");
  await expect(page.locator("#e-layers")).toContainText("Si");
  await expectFilePlots(page, 3);
  for (const title of await page.locator("#file-plots h3").all()) await expect(title).toContainText("synthetic");
  const [download] = await Promise.all([page.waitForEvent("download"), page.locator("#dl-json").click()]);
  expect(download.suggestedFilename()).toBe("lindhard-synthetic-report.json");

  // A static run afterwards shows the static results again.
  await page.locator("#btn-run").click();
  await expect(page.locator("#status")).toHaveText(DONE, { timeout: 60_000 });
  await expect(page.locator("#file-results")).toBeHidden();
  await expect(page.locator("#results")).toBeVisible();
  await expect(page.locator("#plots .plot")).toHaveCount(7);
});

test("the dynamic preset runs to the end and plots against depth and fluence", async ({ page }) => {
  await openFilePanel(page);
  await page.locator('[data-file-preset="d-as-si"]').click();
  await expect(page.locator("#file-synthetic")).toBeHidden();
  await runFile(page, "Done: 4000 of 4000 ions.");
  await expect(page.locator("#progress")).toHaveJSProperty("value", 1);
  await expect(page.locator("#electron-results")).toBeHidden();
  await expect(page.locator("#file-tiles")).toContainText("Fluence");
  await expectFilePlots(page, 4);
});

test("a reader's electron file runs with its data file, and a missing one is named", async ({ page }) => {
  await openFilePanel(page);
  await page.locator("#file-toml").setInputFiles(upload("mine.toml", repoFile("lindhard-wasm/tests/electron.toml")));
  await page.locator("#file-run").click();
  await expect(page.locator("#status")).toContainText("synthetic_plasmon_elf.toml", { timeout: 60_000 });
  await expect(page.locator("#status")).toHaveClass("error");
  await page.locator("#file-data").setInputFiles(
    upload("synthetic_plasmon_elf.toml", repoFile("examples/electron/synthetic_plasmon_elf.toml")));
  await runFile(page, "Done: 257 of 257 histories.");
  await expectFilePlots(page, 3);
  await page.locator("#file-results-sources summary").click();
  await expect(page.locator("#file-results-sources li")).toHaveText([
    /Si optical ELF — synthetic Drude-Lorentz ELF/, /Si band — Synthetic test values/,
  ]);
});

test("an uploaded Cu ELF shows its measured provenance on the input and results", async ({ page }) => {
  await openFilePanel(page);
  // Even the preset's filename can hold measured data.
  const name = "synthetic_plasmon_elf.toml";
  const toml = `
electron.beam.energy_ev = 100.0
electron.transport.cutoff_ev = 50.0
electron.elastic.potential = "thomas-fermi-yukawa"
electron.tables = { min_energy_ev = 51.0, points_per_decade = 3.0 }
electron.materials.Cu.optical_elf = "non-synthetic/${name}"
target.substrate = "Cu"
run = { histories = 1, seed = 1 }`;
  await page.locator("#file-text").fill(toml);
  await page.locator("#file-data").setInputFiles(upload(name, repoFile("validation/data/optical/cu_elf_hagemann1975.toml")));
  await expect(page.locator("#file-run")).toBeEnabled();
  await expect(page.locator("#file-synthetic")).toBeHidden();
  const checkSource = async (id) => {
    await page.locator(`#${id} summary`).click();
    await expect(page.locator(`#${id} li`)).toHaveCount(1);
    await expect(page.locator(`#${id} li`)).toContainText("Cu optical ELF");
    await expect(page.locator(`#${id} li`)).toContainText("H.-J. Hagemann");
  };
  await checkSource("file-sources");
  await runFile(page, "Done: 1 of 1 histories.");
  await expect(page.locator("#file-results-synthetic")).toBeHidden();
  await checkSource("file-results-sources");
  const [download] = await Promise.all([page.waitForEvent("download"), page.locator("#dl-json").click()]);
  expect(download.suggestedFilename()).toBe("lindhard-report.json");
});

test("reselecting the preset optical file preserves the synthetic warning and download label", async ({ page }) => {
  await openFilePanel(page);
  await page.locator('[data-file-preset="e-si"]').click();
  await expect(page.locator("#file-synthetic")).toBeVisible();
  const name = "synthetic_plasmon_elf.toml";
  await page.locator("#file-data").setInputFiles(upload(name, repoFile(`examples/electron/${name}`)));
  await expect(page.locator("#file-run")).toBeEnabled();
  await expect(page.locator("#file-synthetic")).toBeVisible();
  const text = page.locator("#file-text");
  await text.fill((await text.inputValue()).replace("energy_ev = 10000.0", "energy_ev = 300.0")
    .replace("histories = 1000", "histories = 1"));
  await runFile(page, "Done: 1 of 1 histories.");
  await expect(page.locator("#file-results-synthetic")).toContainText("SYNTHETIC");
  await expect(page.locator("#file-results-synthetic")).toBeVisible();
  await expect(page.locator("#file-plots h3")).toHaveText([/synthetic/, /synthetic/, /synthetic/]);
  const [download] = await Promise.all([page.waitForEvent("download"), page.locator("#dl-json").click()]);
  expect(download.suggestedFilename()).toBe("lindhard-synthetic-report.json");
});

test("equivalent voxel and Cartesian grids export the same deposited energy at every depth", async ({ page }) => {
  test.setTimeout(180_000); // Each grid runs in its own worker and builds both materials' tables.
  await openFilePanel(page);
  const input = repoFile("examples/electron/e_10keV_si_masked.toml").toString()
    .replace("energy_ev = 10000.0", "energy_ev = 300.0").replace("histories = 1000", "histories = 16")
    .replace("points_per_decade = 8.0", "points_per_decade = 3.0");
  const voxel = input.replace(/\[electron\.tally\.cartesian\][^\[]+/, `[electron.tally.voxel]
origin_nm = [0, -100, -1500]
spacing_nm = [5, 5, 3000]
dims = [20, 40, 1]

`);
  const text = page.locator("#file-text");
  await text.fill(input);
  const name = "synthetic_plasmon_elf.toml";
  await page.locator("#file-data").setInputFiles(upload(name, repoFile(`examples/electron/${name}`)));
  const plot = page.locator('[data-plot="e-dose"]');
  const exportDose = async () => {
    await runFile(page, "Done: 16 of 16 histories.");
    const csv = await downloadText(page, plot.getByRole("button", { name: "Download CSV" }));
    return csv.trim().split(/\r?\n/).slice(1).map((row) => row.split(",").slice(1).map(Number));
  };
  const cartesianRows = await exportDose();
  expect(cartesianRows).toHaveLength(20);
  await text.fill(voxel);
  const voxelRows = await exportDose();
  await expect(plot.locator(".note")).toContainText("Voxel grid summed over y and z");
  expect(voxelRows).toHaveLength(cartesianRows.length);
  for (const [i, [lo, hi, energy]] of voxelRows.entries()) {
    expect([lo, hi]).toEqual(cartesianRows[i].slice(0, 2));
    expect(energy).toBeCloseTo(cartesianRows[i][2], 10);
  }
  const report = JSON.parse(await downloadText(page, page.locator("#dl-json")));
  const inGrid = report.voxel.voxels.reduce((sum, { cell }) =>
    sum + cell.electronic_ev + cell.lattice_ev + cell.rest_ev, 0);
  expect(inGrid).toBeGreaterThan(0);
  const integrated = voxelRows.reduce((sum, [lo, hi, energy]) => sum + (hi - lo) * energy * report.histories, 0);
  expect(integrated).toBeCloseTo(inGrid, 8);
});

test("Load runs a quoted dynamic input and exports the self-implanted film inventory", async ({ page }) => {
  await open(page);
  await page.locator("#input-file summary").click();
  const quoted = repoFile("examples/dynamic/as_1keV_si_film.toml").toString()
    .replace('ion = "As"', 'ion = "Si"').replace('substrate = "Si"', 'substrate = "Ge"')
    .replace("[dynamic.energies.As]", "[physics.energies.Ge]").replaceAll("[dynamic", "['dynamic'")
    .replace("ions = 4000", "ions = 400").replace("fluence_cm2 = 2.0e16", "fluence_cm2 = 2.0e15");
  await page.locator("#load").setInputFiles(upload("mine.toml", Buffer.from(quoted)));
  await expect(page.locator("#status")).toContainText("dynamic run");
  await expect(page.locator("#file-text")).toHaveValue(quoted);
  await runFile(page, "Done: 400 of 400 ions.");
  const inventory = page.locator('[data-plot="d-retained"]');
  await expect(inventory.locator(".legend")).toContainText("Si slab inventory");
  const csv = await downloadText(page, inventory.getByRole("button", { name: "Download CSV" }));
  const silicon = csv.trim().split("\r\n").filter((line) => line.startsWith("Si slab inventory,"));
  const { composition, steps } = JSON.parse(await downloadText(page, page.locator("#dl-json")));
  const slabStep = composition.columns.indexOf("step"), atoms = composition.columns.indexOf("atoms_per_cm2_Si");
  const expected = steps.rows.map((step) => composition.rows
    .filter((r) => r[slabStep] === step[steps.columns.indexOf("step")])
    .reduce((sum, r) => sum + r[atoms], 0));
  expect(expected[0]).toBeGreaterThan(0);
  expect(expected.at(-1)).toBeGreaterThan(expected[0]);
  expect(silicon.map((line) => Number(line.split(",")[3]))).toEqual(expected);
});

test("the presets run offline after the first load", async ({ page, context, browserName }) => {
  test.skip(browserName !== "chromium", "offline emulation of service workers is reliable in Chromium only");
  await open(page);
  await page.evaluate(() => navigator.serviceWorker.ready.then(() => true));
  await context.setOffline(true);
  await page.reload();
  await expect(page.locator("#status")).toHaveText(DONE, { timeout: 60_000 });
  await page.locator("#file-runs > summary").click();
  await page.locator('[data-file-preset="d-as-si"]').click();
  await runFile(page, "Done: 4000 of 4000 ions.");
});

// Hold the first matching read after it has its bytes. Releasing it after
// the replacement has loaded makes the completion order deterministic.
async function holdRead(page, type, method, suffix) {
  await page.evaluate(({ type, method, suffix }) => {
    const proto = window[type].prototype;
    const original = proto[method];
    window.releaseRead = null;
    proto[method] = async function (...args) {
      if (!(this.url ?? this.name).endsWith(suffix)) return original.apply(this, args);
      proto[method] = original;
      const result = await original.apply(this, args);
      await new Promise((resolve) => { window.releaseRead = resolve; });
      return result;
    };
  }, { type, method, suffix });
}

async function expectReadPending(page) {
  await page.waitForFunction(() => typeof window.releaseRead === "function");
  await expect(page.locator("#file-run")).toBeDisabled();
}

async function releaseRead(page) {
  await page.evaluate(async () => {
    window.releaseRead();
    await new Promise((resolve) => setTimeout(resolve, 0));
  });
}

test("a late electron preset cannot replace a newer dynamic preset", async ({ page }) => {
  await openFilePanel(page);
  await page.locator("#file-text").fill(repoFile("lindhard-wasm/tests/as_dynamic.toml").toString());
  await expect(page.locator("#file-run")).toBeEnabled();
  await holdRead(page, "Response", "text", "e_10keV_si.toml");
  await page.locator('[data-file-preset="e-si"]').click();
  await expectReadPending(page);
  await page.locator('[data-file-preset="d-as-si"]').click();
  await expect(page.locator("#status")).toContainText("as_1keV_si_film.toml loaded");
  await releaseRead(page);
  await runFile(page, "Done: 4000 of 4000 ions.");
  await expect(page.locator("#file-data-list")).toHaveText("No data files.");
});

test("a late input or data-file read cannot replace a newer upload", async ({ page }) => {
  await openFilePanel(page);
  await holdRead(page, "File", "text", "older.toml");
  await page.locator("#file-toml").setInputFiles(upload("older.toml", repoFile("lindhard-wasm/tests/as_dynamic.toml")));
  await expectReadPending(page);
  const toml = repoFile("lindhard-wasm/tests/electron.toml").toString()
    .replace("synthetic_plasmon_elf.toml", String.raw`spectra\\elf.toml`);
  await page.locator("#file-toml").setInputFiles(upload("newer.toml", Buffer.from(toml)));
  await expect(page.locator("#file-text")).toHaveValue(toml);
  await releaseRead(page);
  await expect(page.locator("#file-text")).toHaveValue(toml);

  await holdRead(page, "File", "arrayBuffer", "elf.toml");
  await page.locator("#file-data").setInputFiles(upload("elf.toml", Buffer.from("invalid optical data")));
  await expectReadPending(page);
  await page.locator("#file-data").setInputFiles(upload("elf.toml", repoFile("examples/electron/synthetic_plasmon_elf.toml")));
  await expect(page.locator("#file-run")).toBeEnabled();
  await releaseRead(page);
  await runFile(page, "Done: 257 of 257 histories.");
});

test("a folder distinguishes two materials with the same optical filename", async ({ page }, info) => {
  await openFilePanel(page);
  const toml = repoFile("examples/electron/e_10keV_resist_on_si.toml").toString()
    .replace('"synthetic_plasmon_elf.toml"', '"resist/elf.toml"')
    .replace('"synthetic_plasmon_elf.toml"', '"si/elf.toml"')
    .replace("energy_ev = 10000.0", "energy_ev = 100.0")
    .replace("histories = 1000", "histories = 1");
  await page.locator("#file-text").fill(toml);
  const elf = repoFile("examples/electron/synthetic_plasmon_elf.toml");
  await page.locator("#file-data").setInputFiles(upload("elf.toml", elf));
  await page.locator("#file-run").click();
  for (const path of ["resist/elf.toml", "si/elf.toml"]) await expect(page.locator("#status")).toContainText(path);
  await expect(page.locator("#file-results")).toBeHidden();

  const folder = (name, siData) => {
    const root = info.outputPath(name);
    for (const material of ["resist", "si"]) {
      mkdirSync(join(root, material), { recursive: true });
      writeFileSync(join(root, material, "elf.toml"), material === "si" ? siData : elf);
    }
    return root;
  };
  await page.locator("#file-folder").setInputFiles(folder("broken", "invalid optical data"));
  await page.locator("#file-run").click();
  await expect(page.locator("#status")).toContainText("electron.materials.Si.optical_elf");
  await expect(page.locator("#status")).toContainText("si/elf.toml");

  await page.locator("#file-folder").setInputFiles(folder("corrected", elf));
  await runFile(page, "Done: 1 of 1 histories.");
  await expect(page.locator("#file-results-synthetic")).toBeVisible();
});

test("a large dose tally finishes, displays the charge tail and downloads", async ({ page }) => {
  await openFilePanel(page);
  const toml = repoFile("lindhard-wasm/tests/electron.toml").toString()
    .replace("histories = 257", "histories = 1").replace("seed = 11", "seed = 2")
    .replace("hi_nm = 32.0, bins = 8", "hi_nm = 64.0, bins = 256")
    .replace("depth_bins_per_layer = 4", "depth_bins_per_layer = 65536");
  await page.locator("#file-text").fill(toml);
  await page.locator("#file-data").setInputFiles(upload("synthetic_plasmon_elf.toml",
    repoFile("examples/electron/synthetic_plasmon_elf.toml")));
  await runFile(page, "Done: 1 of 1 histories.");
  const note = await page.locator('[data-plot="e-charge"] .note').innerText();
  const axisEnd = note.match(/trimmed to ([\d.]+)/);
  // The grid extends to 64 nm. Seed 2 has net negative charge at 12.75–13 nm.
  expect(axisEnd ? Number(axisEnd[1]) : 64).toBeGreaterThanOrEqual(13);
  const [download] = await Promise.all([page.waitForEvent("download"), page.locator("#dl-json").click()]);
  const report = JSON.parse(readFileSync(await download.path(), "utf8"));
  expect(report.dose.depth.ev_per_nm).toHaveLength(131072);
});
