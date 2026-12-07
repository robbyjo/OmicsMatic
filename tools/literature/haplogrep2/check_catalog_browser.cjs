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
    assert.equal(await page.locator("#results article").count(), 250);
    const selector = "xpath=.//tbody/tr[td[1]/text()[1]='HaploGrep 2']";
    const rows = page.locator("#results").locator(selector);
    assert.deepEqual(await rows.evaluateAll(items => items.map(row => row.closest("article").id)), ["P002", "P041", "P045", "P071", "P180"]);
    for (const [id, section] of [["P002", "Methods (bibliographic citation)"], ["P041", "Supplementary Note 7"], ["P045", "2.1.16"], ["P071", "Build 17"], ["P180", "Table S1"]]) {
      const row = page.locator("#" + id).locator(selector);
      const evidence = row.locator("summary").filter({hasText: /^Evidence locator$/});
      assert.equal(await evidence.count(), 1);
      await evidence.click();
      assert.ok(await evidence.evaluate(summary => summary.parentElement.open));
      const info = await row.textContent();
      assert.ok(info.includes(section) && info.includes("upstream-adapter-validated"), id);
      if (id === "P002") assert.ok(info.includes("CR82") && info.includes("Bibliographic method attribution"));
      if (id === "P041") {
        assert.ok(info.includes("HaploGrep2"));
        assert.ok(info.includes("Supplementary PDF") && info.includes("physical page 25 of 28"));
        const link = row.getByRole("link", {name: "Source PDF"});
        assert.ok((await link.getAttribute("href")).endsWith("41586_2023_6831_MOESM1_ESM.pdf#page=25"));
      }
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("HaploGrep 2 assigns mitochondrial haplogroups to human profiles");
    await page.locator("#coverage").selectOption("upstream-adapter-validated");
    assert.equal(await page.locator("#results article").count(), 1);
    assert.ok((await page.locator("#results h2").innerText()).startsWith("HaploGrep 2"));
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await page.locator("#results article").count(), 0);
    for (const name of ["literature-review.html", "literature-warnings.html"]) {
      await page.goto(site(name));
      const notice = page.locator("#haplogrep2-notice");
      const text = await notice.innerText();
      for (const value of ["332 validated families", "99 native", "233 upstream", "221 missing labels", "2,978 of 2,978", "P002", "P041", "P045", "P071", "P180", "2.1.16", "Build 17", "Overall_Rank", "SKIP3", "FAIL2"]) {
        assert.ok(text.includes(value), name + " missing " + value);
      }
      assert.ok((await notice.getByRole("link").getAttribute("href")).endsWith("literature/haplogrep2/README.md"));
    }
    assert.deepEqual(errors, []);
    console.log("PASS. Both offline pages, complete catalog payload, five reviewed sources, supplemental page link, filters and warnings.");
  } finally {
    await context.close();
  }
}

if (process.argv.length !== 5) throw new Error("Usage: node check_catalog_browser.cjs CHROMIUM ROOT EMPTY_PROFILE_DIRECTORY");
check(...process.argv.slice(2)).catch(error => { console.error(error); process.exitCode = 1; });
