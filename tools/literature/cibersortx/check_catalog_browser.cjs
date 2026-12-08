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
    const selector = "xpath=.//tbody/tr[td[1]/text()[1]='CIBERSORTx']";
    const rows = page.locator("#results").locator(selector);
    assert.deepEqual(await rows.evaluateAll(items => items.map(row => row.closest("article").id)), ["P046", "P148"]);
    for (const [id, section] of [["P046", "Characterizing bulk RNA-seq with scRNA-seq"], ["P148", "Decomposition of tumor immune environments"]]) {
      const row = page.locator("#" + id).locator(selector);
      const evidence = row.locator("summary").filter({hasText: /^Evidence locator$/});
      assert.equal(await evidence.count(), 1);
      await evidence.click();
      assert.ok(await evidence.evaluate(summary => summary.parentElement.open));
      const info = await row.textContent();
      assert.ok(info.includes(section) && info.includes("native-subset-validated"), id);
      assert.ok(info.includes("B-mode"), id + " missing explicit historical correction");
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("CIBERSORTx estimates cell-type abundances");
    await page.locator("#coverage").selectOption("native-subset-validated");
    assert.equal(await page.locator("#results article").count(), 1);
    assert.ok((await page.locator("#results h2").innerText()).startsWith("CIBERSORTx"));
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await page.locator("#results article").count(), 0);
    for (const name of ["literature-review.html", "literature-warnings.html"]) {
      await page.goto(site(name));
      const notice = page.locator("#cibersortx-notice");
      // Newly published notices nest earlier ones in collapsed details.
      await notice.evaluate(element => {
        for (let parent = element.parentElement; parent; parent = parent.parentElement) {
          if (parent.tagName === "DETAILS") parent.open = true;
        }
      });
      const text = await notice.innerText();
      for (const value of ["329 validated families", "98 native", "231 upstream", "222 missing labels", "2,971 of 2,971", "B-mode", "9999", "112 displayed fractions", "SKIP3", "FAIL2"]) {
        assert.ok(text.includes(value), name + " missing " + value);
      }
      for (const setup of ["your own Stanford CIBERSORTx license", "licensed local Fractions image", "CIBERSORTX_EMAIL", "CIBERSORTX_TOKEN"]) {
        assert.ok(text.includes(setup), name + " missing " + setup);
      }
      const earlier = await page.locator("#sccoda-compositional-model-notice").textContent();
      assert.ok(earlier.includes("Fresh licensed B-mode runs were skipped."));
      assert.ok(!earlier.includes("CIBERSORTx bulk deconvolution in P046 and P148 remains pending."));
      assert.ok((await notice.getByRole("link").getAttribute("href")).endsWith("literature/cibersortx/README.md"));
    }
    assert.deepEqual(errors, []);
    console.log("PASS. Both offline pages, complete catalog payload, two published paper disclosures, filters and warnings.");
  } finally {
    await context.close();
  }
}

if (process.argv.length !== 5) throw new Error("Usage: node check_catalog_browser.cjs CHROMIUM ROOT EMPTY_PROFILE_DIRECTORY");
check(...process.argv.slice(2)).catch(error => { console.error(error); process.exitCode = 1; });
