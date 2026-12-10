// Exercise paper attributions and bowtie1 coverage in the offline site.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright");

async function verify(executablePath, root, profile) {
  const read = async name => JSON.parse(await fs.readFile(path.join(root, name), "utf8"));
  const base = "docs/literature/bowtie1/";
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
    assert.deepEqual(Object.keys(roles.papers), ["P001", "P124"]);
    assert.equal(roles.direct_uses, 2);
    assert.equal(data.papers.flatMap(p => p.tools).length, 3075);
    assert.equal(ledger.length, 3075);
    assert.equal(data.tools.filter(t => t.implementation_status === "missing").length, 169);
    const item = data.tools.find(t => t.id === "bowtie1");
    assert.equal(item.implementation_status, "native-subset-validated");
    assert.deepEqual([...item.papers].sort(), ["P001", "P124"]);
    assert.deepEqual(item.native_commands, ["bowtie1 inspect"]);
    assert.deepEqual(item.upstream_commands, ["bowtie1 build-original", "bowtie1 align-original", "bowtie1 inspect-original", "bowtie1 ribo-align"]);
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
    const p124 = data.papers.find(p => p.paper_id === "P124");
    const guides = p124.tools.filter(t => t.tool_id === "bowtie2");
    assert.equal(guides.length, 1);
    assert.equal(guides[0].evidence_paragraph_index, 46);
    assert.equal(guides[0].evidence_paragraph_sha256, "bd3d000148ce9590a715a7b72ed16a55df463ee50e475c3b6de7b5c53519f435");
    const ledgerBowtie = ledger.filter(t => t.tool_id === "bowtie1");
    assert.deepEqual(ledgerBowtie.map(t => t.evidence_paragraph_sha256).sort(),
                     Object.values(roles.papers).map(p => p.primary.sha256).sort());
    assert.deepEqual(scope.newly_reviewed_paper_uses, [["P124", "bowtie1"], ["P050","bowtie2"], ["P102","bowtie2"]]);
    assert.equal(scope.new_bowtie2_family_credit, 0);
    const additional = await read(base + "BOWTIE2-ROLES.json");
    const bowtie2 = data.tools.find(t => t.id === "bowtie2");
    assert.equal(bowtie2.papers.length, 35);
    assert.equal(bowtie2.implementation_status, "upstream-adapter-validated");
    assert.equal(bowtie2.current_qualification, "docs/literature/bowtie2-studies/QUALIFICATION.json");
    assert.deepEqual(Object.keys(additional.papers).sort(), ["P050", "P102"]);
    for (const [id, source] of Object.entries(additional.papers)) {
      const paper = data.papers.find(p => p.paper_id === id);
      assert.ok(bowtie2.papers.includes(id));
      assert.equal(paper.tools.filter(t => t.tool_id === "bowtie1").length, 0);
      const uses = paper.tools.filter(t => t.tool_id === "bowtie2");
      assert.equal(uses.length,1);
      assert.equal(uses[0].evidence_paragraph_sha256, source.primary.sha256);
      const review = ledger.filter(t => t.tool_id === "bowtie2" && t.pmcid === source.pmcid);
      assert.equal(review.length,1);
      assert.equal(review[0].evidence_paragraph_sha256, source.primary.sha256);
      const matching = await page.locator("#"+id+" tbody tr").evaluateAll((rows,name) =>
        rows.filter(r => r.cells[0]?.firstChild?.textContent.trim() === name)
            .map(r => r.cells[1].querySelector("details")?.textContent), bowtie2.name);
      assert.equal(matching.length,1);
      assert.ok(matching[0].includes(source.primary.sha256));
    }
    assert.equal(scope.counts.native, 160);
    assert.equal(scope.counts.upstream, 250);
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("Bowtie 1");
    const matches = () => page.locator("#results h2").evaluateAll(list =>
      list.filter(h => h.firstChild?.textContent.trim() === "Bowtie 1").length);
    for (const [status,n] of [["native-subset-validated",1],["missing",0]]) {
      await page.locator("#coverage").selectOption(status);
      assert.equal(await matches(), n);
    }
    await page.locator("#query").fill("Bowtie 2");
    for (const [status,expected] of [["upstream-adapter-validated",1],["native-subset-validated",0]]) {
      await page.locator("#coverage").selectOption(status);
      const count = await page.locator("#results h2").evaluateAll(rows =>
        rows.filter(h => h.firstChild?.textContent.trim() === "Bowtie 2").length);
      assert.equal(count, expected);
    }
    for (const file of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(url(file));
      const notice = page.locator("#bowtie1-notice");
      assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"), "bowtie1-notice");
      const text = await notice.innerText();
      for (const term of ["250 papers","600 named tools","410 validated families","160 native","250 upstream",
                          "169 missing labels","3,075 reviewed observations","Warnings and required actions"]) {
        assert.ok(text.includes(term), file + " " + term);
      }
      const href = "https://github.com/robbyjo/OmicsMatic/blob/main/" + item.current_documentation;
      const links = await notice.getByRole("link").evaluateAll(anchors => anchors.map(a => a.href));
      assert.ok(links.includes(href), href);
      for (const phrase of ["index basename", "rRNA", "Suppressed multimappers", "SKIP3", "FAIL2"]) {
        assert.ok(text.includes(phrase), file + " " + phrase);
      }
    }
    assert.deepEqual(errors, []);
    console.log("Verified distinct P001 and P124 Bowtie 1 roles and the earlier P124 Bowtie 2 attribution, the command inventory, coverage filters and action notices.");
  } finally {
    await context.close();
  }
}
if (process.argv.length !== 5) throw new Error("Usage: node check_catalog.cjs CHROMIUM ROOT PROFILE");
verify(...process.argv.slice(2)).catch(error => { console.error(error); process.exitCode = 1; });
