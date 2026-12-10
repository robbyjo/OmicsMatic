// Exercise paper attributions and current ggplot2 coverage in the offline site.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright");

async function verify(executablePath, root, profile) {
  const read = async name => JSON.parse(await fs.readFile(path.join(root, name), "utf8"));
  const base = "docs/literature/ggplot2/";
  const roles = await read(base + "STUDY-ROLES.json");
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
    assert.equal(data.papers.flatMap(p => p.tools).length, 3072);
    assert.equal(ledger.length, 3072);
    assert.equal(data.tools.filter(t => t.implementation_status === "missing").length, 175);
    const item = data.tools.find(t => t.id === "ggplot2");
    assert.equal(item.implementation_status, "native-subset-validated");
    assert.deepEqual(item.native_commands, ["ggplot2 render"]);
    assert.deepEqual(item.upstream_commands, ["ggplot2 render-original"]);
    let explicit = 0, broad = 0, packageOnly = 0, excluded = 0;
    for (const source of roles.rows) {
      const paper = data.papers.find(p => p.paper_id === source.paper);
      assert.equal(paper.doi, source.doi);
      const list = await page.locator("#" + source.paper + " tbody tr").evaluateAll(rows =>
        rows.filter(r => r.cells[0]?.firstChild?.textContent.trim() === "ggplot2").map(row => ({
          role: row.cells[1].firstChild.textContent.trim(),
          evidence: row.cells[1].querySelector("details").textContent,
          href: row.cells[1].querySelector("details a")?.href
        })));
      if (source.source_disposition === "another_package_citation_only") {
        assert.equal(source.paper, "P220");
        assert.equal(list.length, 0);
        excluded++;
        continue;
      }
      assert.equal(list.length, 1, source.paper);
      const use = paper.tools.find(t => t.tool_id === "ggplot2");
      const review = ledger.find(t => t.tool_id === "ggplot2" && t.pmcid === paper.pmcid);
      assert.equal(list[0].role, source.plotting_task, source.paper);
      assert.equal(use.use_summary, list[0].role);
      assert.equal(list[0].href, use.evidence_source_url);
      assert.ok(list[0].evidence.includes(source.catalog_evidence_sha256), source.paper);
      assert.equal(review.evidence_paragraph_sha256, source.catalog_evidence_sha256);
      assert.equal(review.implementation_scope_note, use.implementation_scope_note);
      assert.equal(use.implementation_scope_note, item.paper_role_coverage[source.paper]);
      assert.deepEqual(use.source_role_qualification.source_geometry, source.geometry);
      if (source.source_disposition === "package_list_only") packageOnly++;
      else if (source.geometry.length) explicit++;
      else broad++;
    }
    assert.deepEqual([explicit,broad,packageOnly,excluded], [19,18,4,1]);
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("ggplot2");
    const matches = () => page.locator("#results h2").evaluateAll(list =>
      list.filter(h => h.firstChild?.textContent.trim() === "ggplot2").length);
    for (const [status,n] of [["native-subset-validated",1],["missing",0]]) {
      await page.locator("#coverage").selectOption(status);
      assert.equal(await matches(), n);
    }
    for (const file of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(url(file));
      const notice = page.locator("#ggplot2-notice");
      assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"), "ggplot2-notice");
      const text = await notice.innerText();
      for (const term of ["250 papers","600 named tools","404 validated families","154 native","250 upstream",
                          "175 missing labels","37 studies","19","18","Warnings and required actions"]) {
        assert.ok(text.includes(term), file + " " + term);
      }
      const href = "https://github.com/robbyjo/OmicsMatic/blob/main/" + item.current_documentation;
      const links = await notice.getByRole("link").evaluateAll(anchors => anchors.map(a => a.href));
      assert.ok(links.includes(href), href);
    }
    assert.deepEqual(errors, []);
    console.log("Verified 41 ggplot2 attributions, one excluded citation, scope, coverage filters and both notices.");
  } finally {
    await context.close();
  }
}
if (process.argv.length !== 5) throw new Error("Usage: node check_catalog.cjs CHROMIUM ROOT PROFILE");
verify(...process.argv.slice(2)).catch(error => { console.error(error); process.exitCode = 1; });
