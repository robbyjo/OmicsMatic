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
    const originalSuite = data.tools.find(tool => tool.id === "admixtools");
    assert.equal(originalSuite.implementation_status, "upstream-adapter-validated");
    assert.deepEqual(originalSuite.papers, ["P025", "P041", "P071", "P180"]);
    const rPackage = data.tools.find(tool => tool.id === "admixtools2");
    assert.deepEqual(rPackage.native_commands, ["admixtools2 graph-constraints"]);
    assert.equal(rPackage.upstream_commands.length, 6);
    assert.deepEqual(rPackage.papers, ["P071", "P180"]);
    const selector = "xpath=.//tbody/tr[td[1]/text()[1]='ADMIXTOOLS2']";
    const rows = page.locator("#results").locator(selector);
    assert.deepEqual(await rows.evaluateAll(items => items.map(row => row.closest("article").id)), ["P071", "P180"]);
    for (const [id, section] of [["P071", "findGraphs"], ["P180", "qpAdm"]]) {
      const row = page.locator("#" + id).locator(selector);
      const evidence = row.locator("summary").filter({hasText: /^Evidence locator$/});
      assert.equal(await evidence.count(), 1);
      await evidence.click();
      assert.ok(await evidence.evaluate(summary => summary.parentElement.open));
      const info = await row.textContent();
      assert.ok(info.includes(section) && info.includes("native-subset-validated"), id);
      const paper = data.papers.find(item => item.paper_id === id);
      const use = paper.tools.find(item => item.tool_id === "admixtools2");
      assert.ok(use.evidence_locator.startsWith("https://pmc.ncbi.nlm.nih.gov/articles/" + paper.pmcid + "/#"), id);
      assert.ok(info.includes("paragraph " + use.evidence_paragraph_index) && info.includes(use.evidence_paragraph_sha256), id);
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("ADMIXTOOLS2 fits population admixture models");
    await page.locator("#coverage").selectOption("native-subset-validated");
    assert.equal(await page.locator("#results article").count(), 1);
    assert.ok((await page.locator("#results h2").innerText()).startsWith("ADMIXTOOLS2"));
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await page.locator("#results article").count(), 0);
    for (const name of ["literature-review.html", "literature-warnings.html"]) {
      await page.goto(site(name));
      const notice = page.locator("#admixtools2-notice");
      const text = await notice.innerText();
      for (const value of ["334 validated families", "100 native", "234 upstream", "221 missing labels", "2,984 of 2,984", "P025", "P071", "P180", "v2.0.1", "2.0.0", "77.1%", "SKIP3", "FAIL2"]) {
        assert.ok(text.includes(value), name + " missing " + value);
      }
      assert.ok((await notice.getByRole("link").getAttribute("href")).endsWith("literature/admixtools2/README.md"));
    }
    assert.deepEqual(errors, []);
    console.log("PASS. Both offline pages, complete catalog payload, two source-reviewed R applications, primary evidence locations, filters and warnings.");
  } finally {
    await context.close();
  }
}

if (process.argv.length !== 5) throw new Error("Usage: node check_catalog_browser.cjs CHROMIUM ROOT EMPTY_PROFILE_DIRECTORY");
check(...process.argv.slice(2)).catch(error => { console.error(error); process.exitCode = 1; });
