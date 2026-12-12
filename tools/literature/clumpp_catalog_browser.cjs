// Run with local Playwright, Chromium and a fresh disposable browser profile.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright");

async function check(executablePath, root, profile) {
  const context = await chromium.launchPersistentContext(profile, {executablePath, headless: true});
  try {
    await context.route(/^https?:/, request => request.abort());
    const page = await context.newPage();
    const errors = [];
    page.on("pageerror", error => errors.push(error.message));
    const site = name => pathToFileURL(path.resolve(root, "site", name)).href;
    await page.goto(site("literature-review.html"));
    const catalog = JSON.parse(await page.locator("#review-data").textContent());
    for (const [field, file] of Object.entries({papers: "papers.json", tools: "tool-inventory.json", summary: "summary.json"})) {
      const source = path.resolve(root, "docs/literature/omics-2023-2026", file);
      assert.deepEqual(catalog[field], JSON.parse(await fs.readFile(source, "utf8")));
    }
    const cards = page.locator("#results article");
    assert.equal(await cards.count(), 250);
    await page.locator("#query").fill("10.1016/j.ajhg.2024.10.022");
    assert.equal(await cards.count(), 1);
    const use = catalog.papers.find(paper => paper.paper_id === "P180").tools.find(tool => tool.tool_id === "clumpp");
    const row = page.locator("#P180").locator("xpath=.//tbody/tr[td[1]/text()[1]='CLUMPP']");
    assert.equal(await row.count(), 1);
    await row.getByText("Evidence locator", {exact: true}).click();
    const evidence = await row.innerText();
    for (const text of [use.use_summary, use.implementation_scope_note, use.evidence_section, "paragraph 15", use.evidence_paragraph_sha256]) {
      assert.ok(evidence.includes(text), "Paper view missing " + text);
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("");
    assert.equal(await cards.count(), 608);
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await cards.count(), 133);
    await page.locator("#query").fill("CLUMPP");
    assert.equal(await cards.count(), 0);
    await page.locator("#coverage").selectOption("native-subset-validated");
    assert.equal(await cards.count(), 1);
    const tool = catalog.tools.find(item => item.id === "clumpp");
    assert.equal(tool.implementation_status, "native-subset-validated");
    assert.ok((await cards.innerText()).includes(tool.implementation_scope));
    await cards.getByText("Paper IDs", {exact: true}).click();
    assert.ok((await cards.innerText()).includes("P180"));
    for (const file of ["literature-review.html", "literature-warnings.html"]) {
      await page.goto(site(file));
      const notice = page.locator("#clumpp-notice");
      const text = await notice.innerText();
      for (const phrase of ["451 validated families", "133 missing article-text labels", "199,597", "36 Armenian", "SKIP3", "FAIL2"]) {
        assert.ok(text.includes(phrase), file + " missing " + phrase);
      }
      assert.ok((await notice.getByRole("link").getAttribute("href")).endsWith("literature/clumpp/NATIVE.md"));
    }
    assert.deepEqual(errors, []);
    console.log("PASS: 250 paper cards, P180 paragraph evidence and scope, 608 tool cards, 133 missing tools, current notices on both pages, and zero page errors.");
  } finally {
    await context.close();
  }
}

if (process.argv.length !== 5) throw new Error("Usage: node clumpp_catalog_browser.cjs CHROMIUM CHECKOUT NEW_PROFILE");
check(...process.argv.slice(2)).catch(error => {console.error(error); process.exitCode = 1;});
