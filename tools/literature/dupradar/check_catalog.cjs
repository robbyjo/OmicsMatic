// Exercise paper attributions and dupradar coverage in the offline site.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright");

async function verify(executablePath, root, profile) {
  const read = async name => JSON.parse(await fs.readFile(path.join(root, name), "utf8"));
  const base = "docs/literature/dupradar/";
  const roles = await read(base + "SOURCE-ROLES.json");
  const scope = await read(base + "CATALOG-SCOPE.json");
  const ledger = (await read("tools/literature/reviewed-uses.json")).reviews;
  assert.equal(scope.qualified_family_credit, 1);
  const context = await chromium.launchPersistentContext(profile, {executablePath, headless: true});
  try {
    await context.route(/^https?:/, route => route.abort());
    const page = await context.newPage();
    const errors = [];
    page.on("pageerror", e => errors.push(e.message));
    const url = name => pathToFileURL(path.join(root, "site", name)).href;
    await page.goto(url("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key,file] of Object.entries({papers:"papers",tools:"tool-inventory",summary:"summary"})) {
      assert.deepEqual(data[key], await read("docs/literature/omics-2023-2026/" + file + ".json"), key);
    }
    assert.equal(await page.locator("#results article").count(), 250);
    assert.equal(data.tools.length, 600);
    assert.equal(roles.frozen_papers, 250);
    assert.deepEqual(Object.keys(roles.papers), ["P182"]);
    assert.equal(roles.direct_uses, 1);
    assert.equal(data.papers.flatMap(p => p.tools).length, 3075);
    assert.equal(ledger.length, 3075);
    assert.equal(data.tools.filter(t => t.implementation_status === "missing").length, 168);
    const item = data.tools.find(t => t.id === "dupradar");
    assert.equal(item.implementation_status, "native-subset-validated");
    assert.deepEqual([...item.papers].sort(), ["P182"]);
    assert.deepEqual(item.native_commands, ["dupradar rates", "dupradar fit", "dupradar expression-bins"]);
    assert.deepEqual(item.upstream_commands, ["dupradar analyze-original"]);
    for (const [id, source] of Object.entries(roles.papers)) {
      const paper = data.papers.find(p => p.paper_id === id);
      assert.equal(paper.doi, source.doi);
      const uses = paper.tools.filter(t => t.tool_id === item.id);
      assert.equal(uses.length,1);
      const article = page.locator("#"+id);
      const primary = await article.getByRole("link",{name:"Primary full text"}).getAttribute("href");
      assert.ok(primary.includes(source.pmcid));
      const rows = await article.locator("tbody tr").evaluateAll((nodes,name) =>
        nodes.filter(r => r.cells[0]?.firstChild?.textContent.trim() === name)
             .map(r => r.cells[1].querySelector("details")?.textContent), item.name);
      assert.equal(rows.length,1);
      assert.ok(rows[0].includes(uses[0].evidence_paragraph_sha256));
      assert.equal(uses[0].evidence_paragraph_sha256,source.primary.sha256);
    }
    const paper = data.papers.find(p => p.paper_id === "P182");
    assert.ok(paper.tools.some(t => t.tool_id === "picard"), "Picard attribution retained");
    const dup = paper.tools.find(t => t.tool_id === "dupradar");
    assert.ok(dup.implementation_scope_note.includes("Duplication_pct_picard_dupradar"));
    assert.ok(dup.implementation_scope_note.includes("fastp"));
    assert.equal(ledger.filter(t => t.tool_id === "dupradar").length, 1);
    assert.equal(scope.new_observations, 0);
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("dupradar");
    const matches = () => page.locator("#results h2").evaluateAll(list =>
      list.filter(h => h.firstChild?.textContent.trim() === "dupRadar").length);
    for (const [status,n] of [["native-subset-validated",1],["missing",0]]) {
      await page.locator("#coverage").selectOption(status);
      assert.equal(await matches(), n);
    }
    for (const file of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(url(file));
      const notice = page.locator("#dupradar-notice");
      assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"), "dupradar-notice");
      const text = await notice.innerText();
      for (const term of ["250 papers","600 named tools","411 validated families","161 native","250 upstream",
                          "168 missing labels","Warnings and required actions"]) {
        assert.ok(text.includes(term), file + " " + term);
      }
      const href = "https://github.com/robbyjo/OmicsMatic/blob/main/" + item.current_documentation;
      const links = await notice.getByRole("link").evaluateAll(anchors => anchors.map(a => a.href));
      assert.ok(links.includes(href), href);
      for (const phrase of ["duplicate-marked BAM", "mapped-library denominators", "NaN", "SKIP3", "FAIL2"]) {
        assert.ok(text.includes(phrase), file + " " + phrase);
      }
    }
    assert.deepEqual(errors, []);
    console.log("Verified the P182 dupradar attribution, the command inventory, coverage filters and action notices.");
  } finally {
    await context.close();
  }
}
if (process.argv.length !== 5) throw new Error("Usage: node check_catalog.cjs CHROMIUM ROOT PROFILE");
verify(...process.argv.slice(2)).catch(error => { console.error(error); process.exitCode = 1; });
