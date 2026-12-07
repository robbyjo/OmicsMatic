// Execute from the feature checkout with Playwright and a locally installed Chromium.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright");

async function check(executablePath, root, profile) {
  const context = await chromium.launchPersistentContext(profile, {executablePath, headless: true});
  try {
    await context.route(/^https?:/, route => route.abort());
    const page = await context.newPage();
    const errors = [];
    page.on("pageerror", error => errors.push(error.message));
    const site = name => pathToFileURL(path.resolve(root, "site", name)).href;
    await page.goto(site("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, name] of Object.entries({papers:"papers.json", tools:"tool-inventory.json", summary:"summary.json"})) {
      const file = path.resolve(root, "docs/literature/omics-2023-2026", name);
      assert.deepEqual(data[key], JSON.parse(await fs.readFile(file, "utf8")));
    }
    const record = data.tools.find(t => t.id === "drep");
    assert.deepEqual(record.papers, ["P037", "P054"]);
    assert.equal(record.native_commands.length, 5);
    assert.equal(record.upstream_commands.length, 2);
    assert.equal(await page.locator("#results article").count(), 250);
    const selector = "xpath=.//tbody/tr[td[1]/text()[1]='dRep']";
    const rows = page.locator("#results").locator(selector);
    assert.deepEqual(await rows.evaluateAll(items => items.map(row => row.closest("article").id)), ["P037", "P054"]);
    for (const [id, section] of [["P037", "MAG dereplication, curation and abundance calculations"], ["P054", "Metagenomic assembly and binning"]]) {
      const row = page.locator("#" + id).locator(selector);
      const evidence = row.locator("summary").filter({hasText: /^Evidence locator$/});
      assert.equal(await evidence.count(), 1);
      await evidence.click();
      assert.ok(await evidence.evaluate(summary => summary.parentElement.open));
      const info = await row.textContent();
      assert.ok(info.includes(section) && info.includes("native-subset-validated"), id);
      assert.ok(info.includes("2.6.2"), id + " missing historical release");
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("dRep groups assemblies and selects representatives");
    await page.locator("#coverage").selectOption("native-subset-validated");
    assert.equal(await page.locator("#results article").count(), 1);
    assert.ok((await page.locator("#results h2").innerText()).startsWith("dRep"));
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await page.locator("#results article").count(), 0);
    for (const name of ["literature-review.html", "literature-warnings.html"]) {
      await page.goto(site(name));
      const notice = page.locator("#drep-notice");
      const text = await notice.innerText();
      for (const value of ["338 validated families", "103 native", "235 upstream", "220 missing labels", "2,990 of 2,990", "P037", "P054", "1,000 final published quality rows", "Four of five selected representatives", "SKIP3", "FAIL2"]) {
        assert.ok(text.includes(value), name + " missing " + value);
      }
      assert.ok((await notice.getByRole("link").getAttribute("href")).endsWith("literature/drep/README.md"));
    }
    assert.deepEqual(errors, []);
    console.log("PASS. Both offline pages, complete catalog payload, two published paper disclosures, filters and warnings.");
  } finally {
    await context.close();
  }
}

if (process.argv.length !== 5) throw new Error("Usage: node check_catalog_browser.cjs CHROMIUM ROOT EMPTY_PROFILE_DIRECTORY");
check(...process.argv.slice(2)).catch(error => { console.error(error); process.exitCode = 1; });
