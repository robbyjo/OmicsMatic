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
    await page.locator("#query").fill("10.1038/s41588-024-01989-z");
    assert.equal(await cards.count(), 1);
    const use = catalog.papers.find(paper => paper.paper_id === "P079").tools.find(tool => tool.tool_id === "sprinter");
    const row = page.locator("#P079").locator("xpath=.//tbody/tr[td[1]/text()[1]='SPRINTER']");
    assert.equal(await row.count(), 1);
    await row.getByText("Evidence locator", {exact: true}).click();
    const evidence = await row.innerText();
    for (const text of [use.use_summary, use.implementation_scope_note, use.evidence_section, "paragraph 29", use.evidence_paragraph_sha256]) {
      assert.ok(evidence.includes(text), "Paper view missing " + text);
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("");
    assert.equal(await cards.count(), 608);
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await cards.count(), 134);
    await page.locator("#query").fill("SPRINTER");
    assert.equal(await cards.count(), 1);
    const tool = catalog.tools.find(item => item.id === "sprinter");
    assert.equal(tool.implementation_status, "missing");
    assert.ok((await cards.innerText()).includes(tool.implementation_scope));
    await cards.getByText("Paper IDs", {exact: true}).click();
    assert.ok((await cards.innerText()).includes("P079"));
    await page.locator("#coverage").selectOption("native-subset-validated");
    assert.equal(await cards.count(), 0);
    for (const file of ["literature-review.html", "literature-warnings.html"]) {
      await page.goto(site(file));
      const notice = page.locator("#sprinter-phase-notice");
      const text = await notice.innerText();
      for (const phrase of ["450 validated families", "134 missing article-text labels", "14,994", "5,281", "SKIP3", "FAIL2"]) {
        assert.ok(text.includes(phrase), file + " missing " + phrase);
      }
      assert.ok((await notice.getByRole("link").getAttribute("href")).endsWith("literature/sprinter/NATIVE.md"));
    }
    assert.deepEqual(errors, []);
    console.log("PASS: 250 paper cards, P079 paragraph evidence and scope, 608 tool cards, 134 missing tools, current notices on both pages, and zero page errors.");
  } finally {
    await context.close();
  }
}

if (process.argv.length !== 5) throw new Error("Usage: node sprinter_catalog_browser.cjs CHROMIUM CHECKOUT NEW_PROFILE");
check(...process.argv.slice(2)).catch(error => {console.error(error); process.exitCode = 1;});
