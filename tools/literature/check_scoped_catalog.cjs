// Run the current literature catalog offline after promoting a scoped tool family.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright");

async function verify(executablePath, root, profile, family) {
  assert.match(family, /^[a-z0-9-]+$/);
  const read = name => fs.readFile(path.join(root, name), "utf8");
  const json = async name => JSON.parse(await read(name));
  const base = "docs/literature/" + family + "/";
  const scope = await json(base + "CATALOG-SCOPE.json");
  const roles = await json(base + "SOURCE-ROLES.json");
  const ledger = await json("tools/literature/reviewed-uses.json");
  const totals = scope.counts;
  const context = await chromium.launchPersistentContext(profile, {executablePath, headless: true});
  try {
    await context.route(/^https?:/, route => route.abort());
    const page = await context.newPage();
    const errors = [];
    page.on("pageerror", e => errors.push(e.message));
    const site = name => pathToFileURL(path.resolve(root, "site", name)).href;
    await page.goto(site("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, name] of Object.entries({papers:"papers.json", tools:"tool-inventory.json", summary:"summary.json"}))
      assert.deepEqual(data[key], await json("docs/literature/omics-2023-2026/" + name));
    assert.equal(await page.locator("#results article").count(), totals.papers);
    assert.equal(new Set(data.papers.map(p => p.doi)).size, totals.papers);
    assert.equal(data.papers.flatMap(p => p.tools).length, totals.observations);
    assert.equal(ledger.reviews.length, totals.reviewed_uses);
    assert.equal(data.tools.length, totals.named_labels);
    assert.equal(data.tools.filter(t => t.implementation_status === "missing").length, totals.missing_labels);
    const item = data.tools.find(t => t.id === family);
    assert.deepEqual(item.papers, scope.applied_papers);
    assert.deepEqual(item.native_commands, scope.native_commands);
    assert.deepEqual(item.upstream_commands, scope.upstream_commands);
    assert.equal(item.implementation_status, scope.status);
    assert.equal(scope.qualified_family_credit, 1);
    for (const id of item.papers) {
      const paper = data.papers.find(p => p.paper_id === id);
      const use = paper.tools.find(t => t.tool_id === family);
      const review = ledger.reviews.find(t => t.tool_id === family && t.pmcid === paper.pmcid);
      const hash = roles.papers[id].primary.sha256;
      assert.equal(use.evidence_paragraph_sha256, hash);
      assert.equal(review.evidence_paragraph_sha256, hash);
      assert.equal(use.implementation_scope_note, item.paper_role_coverage[id]);
      assert.equal(review.implementation_scope_note, use.implementation_scope_note);
      const table = page.locator("#" + id + " tbody tr");
      const linked = await table.evaluateAll((rows, name) => rows.filter(r =>
        r.cells[0]?.firstChild?.textContent.trim() === name
      ).map(r => r.querySelector("details")?.textContent), item.name);
      assert.equal(linked.length, 1, id);
      assert.ok(linked[0].includes(hash), id);
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill(item.name);
    await page.locator("#coverage").selectOption(scope.status);
    assert.ok((await page.locator("#results h2").allTextContents()).some(s => s.startsWith(item.name)));
    await page.locator("#coverage").selectOption("missing");
    assert.ok(!(await page.locator("#results h2").allTextContents()).some(s => s.startsWith(item.name)));
    for (const name of ["literature-review.html", "literature-warnings.html"]) {
      await page.goto(site(name));
      const notice = page.locator('[id$="-notice"]').first();
      assert.equal(await notice.getAttribute("id"), family + "-notice");
      const text = await notice.innerText();
      for (const mark of [totals.papers + " papers", totals.named_labels + " named tools",
                          totals.scoped_families + " validated families", totals.native + " native",
                          totals.upstream + " upstream", totals.missing_labels + " missing labels",
                          "Warnings and required actions", item.validation_note])
        assert.ok(text.includes(mark), name + " " + mark);
      assert.ok((await notice.getByRole("link").getAttribute("href")).endsWith(item.current_documentation));
    }
    assert.deepEqual(errors, []);
    console.log("Verified", family, "in both offline pages, including paper roles, filters, scope, warnings and counts.");
  } finally {
    await context.close();
  }
}

if (process.argv.length !== 6) throw new Error("Usage: node check_scoped_catalog.cjs CHROMIUM ROOT EMPTY_PROFILE FAMILY");
verify(...process.argv.slice(2)).catch(error => { console.error(error); process.exitCode = 1; });
