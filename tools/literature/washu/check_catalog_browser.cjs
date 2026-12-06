// Run against the generated review pages using Playwright and an installed Chromium browser.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright");

async function check(executablePath, root) {
  const browser = await chromium.launch({executablePath, headless: true});
  try {
    const page = await browser.newPage();
    const errors = [];
    page.on("pageerror", error => errors.push(error.message));
    await page.route(/^https?:/, route => route.abort());
    const site = pageName => pathToFileURL(path.resolve(root, "site", pageName)).href;
    await page.goto(site("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    const docs = path.resolve(root, "docs/literature/omics-2023-2026");
    for (const [key, file] of Object.entries({papers:"papers.json", tools:"tool-inventory.json", summary:"summary.json"}))
      assert.deepEqual(data[key], JSON.parse(await fs.readFile(path.join(docs, file), "utf8")));
    assert.equal(await page.locator("#results article").count(), 250);
    const rowSelector = "xpath=.//tbody/tr[td[1]/text()[1]='WashU Epigenome Browser']";
    const target = page.locator("#results").locator(rowSelector);
    assert.deepEqual(await target.evaluateAll(rows => rows.map(row => row.closest("article").id)), ["P003", "P046", "P053", "P089", "P126"]);
    for (const [id, section] of [["P003","Chromatin dataset processing"], ["P046","Data availability"], ["P053","Single-cell assays of the M1 in four mammals"], ["P089","Additional software used"], ["P126","In silico interpretation of new noncoding variants"]]) {
      const row = page.locator("#"+id).locator(rowSelector);
      assert.equal(await row.count(),1);
      await row.locator("details > summary").click();
      assert.ok((await row.textContent()).includes(section));
      assert.ok((await row.textContent()).includes("native-subset-validated"));
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("paired BED anchors, comparative alignment projection");
    await page.locator("#coverage").selectOption("native-subset-validated");
    assert.equal(await page.locator("#results article").count(),1);
    assert.ok((await page.locator("#results h2").innerText()).startsWith("WashU Epigenome Browser"));
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await page.locator("#results article").count(),0);
    for (const name of ["literature-review.html", "literature-warnings.html"]) {
      await page.goto(site(name));
      const notice = page.locator("#washu-notice");
      assert.equal(await notice.count(),1);
      const text = await notice.innerText();
      for (const term of ["323 validated families", "92 native", "231 upstream", "228 missing labels", "2,970 of 2,970", "GRCh38", "bait-selection", "SKIP3", "FAIL2"])
        assert.ok(text.includes(term), term+" missing on "+name);
      const link = await notice.getByRole("link").getAttribute("href");
      assert.ok(link.endsWith("literature/washu/README.md"));
    }
    assert.deepEqual(errors, []);
    console.log("PASS. Both local review pages, 250 paper cards, four WashU analytical roles and the separate public glial-cell session, inclusion and exclusion filters, evidence anchors and corrective actions.");
  } finally {
    await browser.close();
  }
}

if (process.argv.length !== 4) {
  console.error("Usage: node check_catalog_browser.cjs CHROMIUM_EXECUTABLE REPOSITORY_ROOT");
  process.exit(2);
}
check(...process.argv.slice(2)).catch(error => {console.error(error); process.exitCode = 1;});
