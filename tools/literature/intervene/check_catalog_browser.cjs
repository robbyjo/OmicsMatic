// Run with Node, Playwright, an installed Chromium browser and the local generated catalog.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright");

async function check(browserPath, catalogPath, stage) {
  assert.ok(["roles", "qualified"].includes(stage));
  const browser = await chromium.launch({ executablePath: browserPath, headless: true });
  try {
    const page = await browser.newPage();
    const errors = [];
    page.on("pageerror", error => errors.push(error.message));
    await page.route(/^https?:/, route => route.abort());
    await page.goto(pathToFileURL(path.resolve(catalogPath)).href, { waitUntil: "load" });
    const dataDir = path.resolve(path.dirname(catalogPath), "../docs/literature/omics-2023-2026");
    const embedded = JSON.parse(await page.locator("#review-data").textContent());
    for (const [field, file] of Object.entries({papers: "papers.json", tools: "tool-inventory.json", summary: "summary.json"})) {
      assert.deepEqual(embedded[field], JSON.parse(await fs.readFile(path.join(dataDir, file), "utf8")));
    }
    assert.equal(await page.locator("#results article").count(), 250);
    await page.locator("#query").fill("Intervene");
    const ids = await page.locator("#results article").evaluateAll(cards => cards.map(card => card.id));
    assert.deepEqual(ids, ["P013", "P046", "P169"]);
    for (const id of ids) {
      const row = page.locator("#" + id + " tbody tr").filter({
        has: page.locator("td:first-child").filter({ hasText: /^Intervene/ })
      });
      assert.equal(await row.count(), 1);
      await row.locator("details > summary").click();
      const text = await row.innerText();
      assert.ok(text.includes("unreported"));
      if (stage === "qualified") {
        const evidence = {P013: "early/late figure still needs matched call sets", P046: "all 15 intersection ranks matched Figure 1e",
                          P169: "Study replay needs approved EGA BEDs"};
        assert.ok((await row.textContent()).includes(evidence[id]));
      }
      if (id === "P169") {
        assert.ok(text.includes("physical page 17 of 19"));
        assert.equal(await row.locator('a[href*="#page=17"]').count(), 1);
      } else {
        const index = id === "P013" ? 99 : 38;
        assert.ok(text.includes("paragraph " + index));
      }
    }
    await page.locator("#tools-tab").click();
    assert.equal(await page.locator("#results article").count(), 1);
    assert.ok((await page.locator("#results h2").innerText()).includes("Intervene"));
    const status = stage === "qualified" ? "native-subset-validated" : "missing";
    await page.locator("#coverage").selectOption(status);
    assert.equal(await page.locator("#results article").count(), 1);
    assert.deepEqual(errors, []);
    console.log("PASS: three paper roles, exact XML/PDF locators, one searchable tool and its coverage filter.");
  } finally {
    await browser.close();
  }
}

if (process.argv.length !== 5) {
  console.error("Usage: node check_catalog_browser.cjs CHROMIUM_EXECUTABLE CATALOG_HTML roles|qualified");
  process.exit(2);
}
check(...process.argv.slice(2)).catch(error => {
  console.error(error);
  process.exitCode = 1;
});
