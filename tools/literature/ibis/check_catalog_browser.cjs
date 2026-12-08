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
    const record = data.tools.find(t => t.id === "ibis");
    assert.deepEqual(record.papers, ["P078"]);
    assert.deepEqual(record.native_commands, ["ibis detect","ibis add-map","ibis map-length","ibis coefficients","ibis evaluate"]);
    assert.deepEqual(record.upstream_commands, ["ibis original"]);
    assert.equal(await page.locator("#results article").count(), 250);
    const selector = "xpath=.//tbody/tr[td[1]/text()[1]='IBIS']";
    const rows = page.locator("#results").locator(selector);
    assert.deepEqual(await rows.evaluateAll(items => items.map(row => row.closest("article").id)), ["P078"]);
    const evidence = rows.locator("summary").filter({hasText: /^Evidence locator$/});
    assert.equal(await evidence.count(), 1);
    await evidence.click();
    assert.ok(await evidence.evaluate(summary => summary.parentElement.open));
    const info = await rows.textContent();
    for (const text of ["IBIS", "native-subset-validated", "homozygotes"]) {
      assert.ok(info.includes(text), "Source row missing " + text);
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("IBIS calls long identity-by-descent segments");
    await page.locator("#coverage").selectOption("native-subset-validated");
    assert.equal(await page.locator("#results article").count(), 1);
    assert.ok((await page.locator("#results h2").innerText()).startsWith("IBIS"));
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await page.locator("#results article").count(), 0);
    for (const name of ["literature-review.html", "literature-warnings.html"]) {
      await page.goto(site(name));
      const notice = page.locator("#ibis-notice");
      const text = await notice.innerText();
      for (const value of ["356 validated families", "121 native", "235 upstream", "202 missing labels",
                           "2,990 of 2,990", "Check the genetic map", "--fam", "FID:IID", "595", "32 people", "P078", "SKIP3", "FAIL2"]) {
        assert.ok(text.includes(value), name + " missing " + value);
      }
      assert.ok((await notice.getByRole("link").getAttribute("href")).endsWith("literature/ibis/README.md"));
    }
    assert.deepEqual(errors, []);
    console.log("PASS. Both offline pages, complete catalog payload, P078 methods and shared segments, filters and warnings.");
  } finally {
    await context.close();
  }
}

if (process.argv.length !== 5) throw new Error("Usage: node check_catalog_browser.cjs CHROMIUM ROOT EMPTY_PROFILE_DIRECTORY");
check(...process.argv.slice(2)).catch(error => { console.error(error); process.exitCode = 1; });
