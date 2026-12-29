// The offline cache on a host with clean URLs. The public host answers
// "simulator.html" with a 308 to "simulator" and "index.html" with a 308 to its
// directory; the local server of playwright.config.mjs does neither, so this
// file starts its own that does. Against a deployed site (SITE_URL) the test
// in simulator.spec.mjs meets the real host.
import { createServer } from "node:http";
import { readFile } from "node:fs/promises";
import { extname, join, normalize } from "node:path";
import { fileURLToPath } from "node:url";
import { test, expect } from "./fixtures.mjs";

const DONE = "Done (± is one standard error).";
const dir = process.env.SITE_DIR ?? fileURLToPath(new URL("../../dist", import.meta.url));
const TYPES = {
  ".html": "text/html; charset=utf-8",
  ".js": "text/javascript",
  ".css": "text/css",
  ".wasm": "application/wasm",
  ".json": "application/json",
};

/** Serve the built site as a clean-URL host does; `missing` answers 404. */
async function serve(missing) {
  const server = createServer(async (req, res) => {
    const { pathname, search } = new URL(req.url, "http://localhost");
    if (pathname.endsWith(".html")) {
      const clean = pathname.replace(/(\/)index\.html$|\.html$/, "$1");
      res.writeHead(308, { location: clean + search }).end();
      return;
    }
    let file = normalize(decodeURIComponent(pathname));
    if (file.endsWith("/")) file += "index.html";
    else if (!extname(file)) file += ".html";
    try {
      if (missing && file.endsWith(`/${missing}`)) throw new Error("missing");
      const body = await readFile(join(dir, file));
      res.writeHead(200, { "content-type": TYPES[extname(file)] ?? "application/octet-stream" }).end(body);
    } catch {
      res.writeHead(404).end();
    }
  });
  await new Promise((resolve) => server.listen(0, "127.0.0.1", resolve));
  return {
    origin: `http://127.0.0.1:${server.address().port}`,
    close: () => new Promise((resolve) => { server.close(resolve); server.closeAllConnections(); }),
  };
}

test.skip(!!process.env.SITE_URL, "serves the local built tree");

for (const [entry, landed] of [["simulator.html", "simulator"], ["index.html", ""]]) {
  test(`with clean URLs, calculator/${entry} reloads offline and runs`, async ({ page, context, browserName }) => {
    test.skip(browserName !== "chromium", "offline emulation of service workers is reliable in Chromium only");
    const host = await serve();
    try {
      await page.goto(`${host.origin}/calculator/${entry}`);
      await expect(page).toHaveURL(`${host.origin}/calculator/${landed}`);
      await expect(page.locator("#status")).toHaveText(DONE, { timeout: 60_000 });
      await page.evaluate(() => navigator.serviceWorker.ready.then(() => true));
      await context.setOffline(true);
      await page.reload();
      await expect(page.locator("#status")).toHaveText(DONE, { timeout: 60_000 });
      if (entry === "index.html") {
        // Quick range has no file presets: run its own setup again.
        await page.locator("#btn-run").click();
        await expect(page.locator("#status")).toHaveText(DONE, { timeout: 60_000 });
      } else {
        await page.locator("#file-runs > summary").click();
        await page.locator('[data-file-preset="d-as-si"]').click();
        await expect(page.locator("#file-run")).toBeEnabled();
        await page.locator("#file-run").click();
        await expect(page.locator("#status")).toHaveText("Done: 4000 of 4000 ions.", { timeout: 60_000 });
      }
    } finally {
      await host.close();
    }
  });
}

test("the first load works when a precached file is missing", async ({ page }) => {
  const host = await serve("as_1keV_si_film.toml");
  try {
    await page.goto(`${host.origin}/calculator/simulator.html`);
    await expect(page.locator("#status")).toHaveText(DONE, { timeout: 60_000 });
  } finally {
    await host.close();
  }
});
