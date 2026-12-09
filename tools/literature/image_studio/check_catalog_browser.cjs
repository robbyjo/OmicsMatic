// Exercise the published catalog and its source links with all external requests blocked.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright");

async function verify(executablePath, root, profile) {
  const read = name => fs.readFile(path.join(root, name), "utf8");
  const json = name => read(name).then(JSON.parse);
  const ids = ["P001", "P018", "P020", "P057", "P144", "P174"];
  const loc = "docs/literature/image-studio/";
  const roles = await json(loc + "SOURCE-ROLES.json");
  const scope = await json(loc + "CATALOG-SCOPE.json");
  const ledger = await json("tools/literature/reviewed-uses.json");
  const handover = await read("docs/literature/HANDOVER_CURRENT.md");
  for (const s of ["**387 tool families**", "139 native Java", "248 upstream integrations", "187 missing labels",
                   "image-studio/REGISTRY.json", "Next genetics-specific priority is ContamMix"])
    assert.ok(handover.includes(s), s);
  const context = await chromium.launchPersistentContext(profile, {executablePath, headless: true});
  try {
    await context.route(/^https?:/, route => route.abort());
    const page = await context.newPage(), errors = [];
    page.on("pageerror", e => errors.push(e.message));
    const site = name => pathToFileURL(path.resolve(root, "site", name)).href;
    await page.goto(site("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, file] of Object.entries({papers: "papers.json", tools: "tool-inventory.json", summary: "summary.json"}))
      assert.deepEqual(data[key], await json("docs/literature/omics-2023-2026/" + file));
    assert.equal(await page.locator("#results article").count(), 250);
    assert.equal(new Set(data.papers.map(p => p.doi)).size, 250);
    assert.equal(data.papers.flatMap(p => p.tools).length, 3024);
    assert.equal(ledger.reviews.length, 3024);
    assert.equal(data.tools.length, 595);
    assert.equal(data.tools.filter(x => x.implementation_status === "missing").length, 187);
    const item = data.tools.find(x => x.id === "image-studio");
    assert.deepEqual(item.papers, ids);
    assert.deepEqual(item.native_commands, ["image-studio acquisition", "image-studio measure", "image-studio normalize"]);
    assert.deepEqual(item.upstream_commands, []);
    assert.equal(item.implementation_status, "native-subset-validated");
    assert.equal(scope.qualified_family_credit, 1);
    for (const id of ids) {
      const paper = data.papers.find(p => p.paper_id === id);
      const use = paper.tools.find(t => t.tool_id === item.id);
      const review = ledger.reviews.find(t => t.tool_id === item.id && t.pmcid === paper.pmcid);
      const hash = roles.papers[id].primary.sha256;
      assert.equal(use.evidence_paragraph_sha256, hash);
      assert.equal(review.evidence_paragraph_sha256, hash);
      assert.equal(use.implementation_scope_note, item.paper_role_coverage[id]);
      assert.equal(review.implementation_scope_note, use.implementation_scope_note);
      const row = page.locator("#" + id).locator("xpath=.//tbody/tr[td[1]/text()[1]='Image Studio']");
      assert.equal(await row.count(), 1);
      assert.ok((await row.locator("details").first().textContent()).includes(hash));
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("Image Studio");
    await page.locator("#coverage").selectOption("native-subset-validated");
    assert.ok((await page.locator("#results h2").allTextContents()).some(x => x.startsWith("Image Studio")));
    await page.locator("#coverage").selectOption("missing");
    assert.ok(!(await page.locator("#results h2").allTextContents()).some(x => x.startsWith("Image Studio")));
    for (const name of ["literature-review.html", "literature-warnings.html"]) {
      await page.goto(site(name));
      const notice = page.locator("#image-studio-notice");
      assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"), "image-studio-notice");
      const text = await notice.innerText();
      for (const marker of ["250 papers", "595 named tools", "387 validated families", "139 native", "248 upstream",
                            "3,024 of 3,024", "187 missing labels", "SKIP3", "FAIL2"])
        assert.ok(text.includes(marker), name + " " + marker);
      assert.ok(text.includes(item.validation_note));
      assert.ok((await notice.getByRole("link").getAttribute("href")).endsWith("literature/image-studio/README.md"));
    }
    assert.deepEqual(errors, []);
    console.log("Verified both offline pages, six Image Studio sources, filters, scope, user actions and catalog totals.");
  } finally {
    await context.close();
  }
}

if (process.argv.length !== 5) throw new Error("Usage: node check_catalog_browser.cjs CHROMIUM ROOT EMPTY_PROFILE_DIRECTORY");
verify(...process.argv.slice(2)).catch(error => { console.error(error); process.exitCode = 1; });
