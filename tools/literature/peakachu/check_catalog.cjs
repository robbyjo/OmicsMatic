// Exercise paper attributions and Peakachu coverage in the offline site.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright");

async function verify(executablePath, root, profile) {
  const read = async name => JSON.parse(await fs.readFile(path.join(root, name), "utf8"));
  const base = "docs/literature/peakachu/";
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
    assert.equal(data.papers.flatMap(p => p.tools).length, 3072);
    assert.equal(ledger.length, 3072);
    assert.equal(data.tools.filter(t => t.implementation_status === "missing").length, 173);
    const item = data.tools.find(t => t.id === "peakachu");
    assert.equal(item.implementation_status, "native-subset-validated");
    assert.deepEqual([...item.papers].sort(), ["P003"]);
    assert.equal(item.native_commands.length, 3);
    assert.equal(item.upstream_commands.length, 4);
    for (const source of roles.rows) {
      const paper = data.papers.find(p => p.paper_id === source.paper);
      assert.equal(paper.doi,source.doi);
      const uses = paper.tools.filter(t => t.tool_id === item.id);
      assert.equal(source.source_disposition,"named_operation");
      assert.equal(uses.length,1);
      const article = page.locator("#"+source.paper);
      assert.equal(await article.getByRole("link",{name:"Primary full text"}).getAttribute("href"),source.source_url);
      const rows = await article.locator("tbody tr").evaluateAll((nodes,name) =>
        nodes.filter(r => r.cells[0]?.firstChild?.textContent.trim() === name)
             .map(r => r.cells[1].querySelector("details")?.textContent), item.name);
      assert.equal(rows.length,1);
      assert.ok(rows[0].includes(uses[0].evidence_paragraph_sha256));
      assert.equal(uses[0].evidence_paragraph_sha256,source.catalog_evidence_sha256);
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("Peakachu");
    const matches = () => page.locator("#results h2").evaluateAll(list =>
      list.filter(h => h.firstChild?.textContent.trim() === "Peakachu").length);
    for (const [status,n] of [["native-subset-validated",1],["missing",0]]) {
      await page.locator("#coverage").selectOption(status);
      assert.equal(await matches(), n);
    }
    for (const file of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(url(file));
      const notice = page.locator("#peakachu-notice");
      assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"), "peakachu-notice");
      const text = await notice.innerText();
      for (const term of ["250 papers","600 named tools","406 validated families","156 native","250 upstream",
                          "173 missing labels","Warnings and required actions"]) {
        assert.ok(text.includes(term), file + " " + term);
      }
      const href = "https://github.com/robbyjo/OmicsMatic/blob/main/" + item.current_documentation;
      const links = await notice.getByRole("link").evaluateAll(anchors => anchors.map(a => a.href));
      assert.ok(links.includes(href), href);
    }
    assert.deepEqual(errors, []);
    console.log("Verified the P003 Peakachu attribution, the command inventory, coverage filters and action notices.");
  } finally {
    await context.close();
  }
}
if (process.argv.length !== 5) throw new Error("Usage: node check_catalog.cjs CHROMIUM ROOT PROFILE");
verify(...process.argv.slice(2)).catch(error => { console.error(error); process.exitCode = 1; });
