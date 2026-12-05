// Browser check for the Quillmesh page.
// Usage: node web/tests/check.mjs [screenshot-dir]
// Needs web/dist/quillmesh.wasm (web/build.sh), the `playwright` package
// (1.65) resolvable from the working directory, and a cached Chromium.
import { createServer } from "node:http";
import { readFile } from "node:fs/promises";
import { extname, join, normalize } from "node:path";
import { fileURLToPath } from "node:url";
import { createRequire } from "node:module";

const require = createRequire(join(process.cwd(), "noop.js"));
const { chromium } = require("playwright");

const root = fileURLToPath(new URL("..", import.meta.url));
const shots = process.argv[2] || null;
const types = { ".html": "text/html", ".js": "text/javascript", ".css": "text/css", ".wasm": "application/wasm" };

const server = createServer(async (req, res) => {
  const path = normalize(decodeURIComponent(new URL(req.url, "http://x").pathname));
  const file = join(root, path.endsWith("/") ? path + "index.html" : path);
  if (!file.startsWith(root)) {
    res.writeHead(403).end();
    return;
  }
  try {
    const body = await readFile(file);
    res.writeHead(200, { "content-type": types[extname(file)] || "application/octet-stream" });
    res.end(body);
  } catch {
    res.writeHead(404).end();
  }
});
await new Promise((r) => server.listen(0, "127.0.0.1", r));
const url = `http://127.0.0.1:${server.address().port}/`;

let failures = 0;
function check(cond, msg) {
  console.log(`${cond ? "ok  " : "FAIL"} ${msg}`);
  if (!cond) failures++;
}

async function inked(page, id) {
  return page.evaluate((id) => {
    const c = document.getElementById(id);
    const d = c.getContext("2d").getImageData(0, 0, c.width, c.height).data;
    let n = 0;
    for (let i = 3; i < d.length; i += 4) if (d[i] > 0) n++;
    return n;
  }, id);
}

const browser = await chromium.launch({ args: ["--use-angle=swiftshader", "--enable-unsafe-swiftshader"] });
try {
  for (const width of [375, 1024, 1280]) {
    const page = await browser.newPage({ viewport: { width, height: 900 } });
    const errors = [];
    page.on("pageerror", (e) => errors.push(e.message));
    page.on("console", (m) => m.type() === "error" && errors.push(m.text()));
    await page.addInitScript(() => {
      document.addEventListener("DOMContentLoaded", () => {
        const s = document.createElement("style");
        s.textContent = "* { font-family: Verdana !important; }";
        document.head.appendChild(s);
      });
    });
    await page.goto(url);
    await page.waitForFunction(() => document.querySelectorAll("#stats dd").length > 3);
    const stat = (name) =>
      page.evaluate((name) => {
        const dts = [...document.querySelectorAll("#stats dt")];
        const dt = dts.find((d) => d.textContent === name);
        return dt ? dt.nextElementSibling.textContent : null;
      }, name);

    // The lake loads refined at 20.7 degrees.
    const minAngle = parseFloat(await stat("Min angle"));
    check(minAngle >= 20.7, `${width}px: refined lake meets the 20.7 degree bound (${minAngle})`);
    check((await inked(page, "board")) > 5000, `${width}px: refined mesh drawn`);
    const tris20 = parseInt(await stat("Triangles"), 10);

    await page.getByRole("slider", { name: "Minimum angle" }).fill("30");
    const min30 = parseFloat(await stat("Min angle"));
    const tris30 = parseInt(await stat("Triangles"), 10);
    check(min30 >= 30 && tris30 > tris20, `${width}px: 30 degrees gives more triangles (${tris20} -> ${tris30}, min ${min30})`);

    for (const name of ["Delaunay", "Constrained", "Voronoi", "Refined"]) {
      await page.getByRole("button", { name, exact: true }).click();
      const n = parseInt(await stat("Triangles"), 10);
      check(n > 0 && (await inked(page, "board")) > 3000, `${width}px: ${name} view draws ${n} triangles`);
    }

    // Clear, then click three points and drag one segment.
    await page.getByRole("button", { name: "Clear" }).click();
    await page.getByRole("button", { name: "Constrained", exact: true }).click();
    const box = await page.locator("#board").boundingBox();
    const at = (fx, fy) => [box.x + fx * box.width, box.y + fy * box.height];
    for (const [fx, fy] of [[0.2, 0.2], [0.8, 0.25], [0.5, 0.8], [0.25, 0.7]]) {
      await page.mouse.click(...at(fx, fy));
    }
    check((await stat("Input points")) === "4", `${width}px: clicks add points`);
    await page.mouse.move(...at(0.2, 0.2));
    await page.mouse.down();
    await page.mouse.move(...at(0.5, 0.5), { steps: 5 });
    await page.mouse.move(...at(0.5, 0.8), { steps: 5 });
    await page.mouse.up();
    check((await stat("Segments")) === "1", `${width}px: drag draws a segment`);
    check((await stat("Triangles")) === "2", `${width}px: constrained triangulation of 4 points with a diagonal segment has 2 triangles`);

    // Step through Bowyer-Watson.
    await page.getByRole("button", { name: "Random points" }).click();
    const step = page.getByRole("button", { name: /Step insertion|Next point/ });
    await step.click();
    for (let i = 0; i < 9; i++) await step.click();
    const ins = await stat("Inserting");
    const cav = parseInt(await stat("Cavity"), 10);
    check(ins.startsWith("point 10 of 44") && cav > 0, `${width}px: step 10 shows a cavity of ${cav} triangles (${ins})`);
    if (shots) await page.screenshot({ path: `${shots}/step-${width}.png`, fullPage: true });
    await page.getByRole("button", { name: "Stop stepping" }).click();
    await page.getByRole("button", { name: "Lake shape" }).click();

    const overflow = await page.evaluate(() => document.documentElement.scrollWidth - window.innerWidth);
    check(overflow <= 0, `${width}px: no sideways overflow (${overflow})`);
    const outside = await page.evaluate(() => {
      const bad = [];
      for (const el of document.querySelectorAll("input, select, button")) {
        const r = el.getBoundingClientRect();
        const p = el.parentElement.getBoundingClientRect();
        if (r.left < p.left - 1 || r.right > p.right + 1 || r.right > window.innerWidth) bad.push(el.id || el.textContent);
      }
      return bad;
    });
    check(outside.length === 0, `${width}px: controls stay inside their boxes ${outside.join(",")}`);
    if (shots) await page.screenshot({ path: `${shots}/page-${width}.png`, fullPage: true });
    check(errors.length === 0, `${width}px: no console errors ${errors.join(" | ")}`);
    await page.close();
  }
} finally {
  await browser.close();
  server.close();
}
if (failures) {
  console.log(`${failures} check(s) failed`);
  process.exit(1);
}
console.log("all page checks passed");
