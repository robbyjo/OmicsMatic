// Check both study attribution and the edition boundary on the two offline catalog pages.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright");

async function verify(executablePath, root, profile) {
  const read = async name => JSON.parse(await fs.readFile(path.join(root, name), "utf8"));
  const base = "docs/literature/biobambam2/";
  const source = await read(base + "SOURCE-ROLES.json");
  const scope = await read(base + "CATALOG-SCOPE.json");
  const ledger = (await read("tools/literature/reviewed-uses.json")).reviews;
  assert.equal(scope.qualified_family_credit, 1);
  assert.equal(scope.literal_family_credit, 0);
  assert.deepEqual(scope.edition_unresolved, ["P146"]);
  const context = await chromium.launchPersistentContext(profile, {executablePath, headless:true});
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
    assert.equal(await page.locator("#results article").count(),250);
    assert.equal(data.tools.length,601);
    assert.equal(data.papers.flatMap(p => p.tools).length,3077);
    assert.equal(ledger.length,3077);
    assert.equal(source.direct_uses,2);
    assert.equal(source.family_direct_uses,3);
    assert.equal(data.tools.filter(t => t.implementation_status === "missing").length,167);
    const family = data.tools.find(t => t.id === "biobambam2");
    const literal = data.tools.find(t => t.id === "biobambam");
    assert.deepEqual(family.papers,["P056","P082"]);
    assert.deepEqual(family.native_commands,["biobambam2 clip"]);
    assert.deepEqual(family.upstream_commands,["find-original","clip-original","mark-original","reset-original",
                                              "auxmerge-original","capture-pairs"].map(n => "biobambam2 "+n));
    assert.deepEqual(literal.papers,["P146"]);
    assert.equal(literal.implementation_status,"method-overlap");
    assert.deepEqual(literal.public_commands,[]);
    for (const [pid,role] of Object.entries(source.papers)) {
      const item = pid === "P146" ? literal : family;
      const paper = data.papers.find(p => p.paper_id === pid);
      const matches = paper.tools.filter(t => t.tool_id === item.id);
      assert.equal(matches.length,1);
      assert.equal(paper.doi,role.doi);
      assert.equal(matches[0].matched_text,role.primary.matched_text);
      assert.equal(matches[0].evidence_paragraph_sha256,role.primary.sha256);
      const reviewed = ledger.filter(r => r.pmcid === role.pmcid && r.tool_id === item.id);
      assert.equal(reviewed.length,1);
      assert.equal(reviewed[0].evidence_paragraph_sha256,role.primary.sha256);
      const node = page.locator("#"+pid);
      const href = await node.getByRole("link",{name:"Primary full text"}).getAttribute("href");
      assert.ok(href.includes(role.pmcid));
      const rows = await node.locator("tbody tr").evaluateAll((nodes,label) => nodes
          .filter(r => r.cells[0]?.firstChild?.textContent.trim() === label)
          .map(r => r.cells[1].querySelector("details")?.textContent),item.name);
      assert.equal(rows.length,1);
      assert.ok(rows[0].includes(role.primary.sha256));
      if (pid === "P146") {
        assert.equal(paper.tools.filter(t => t.tool_id === family.id).length,0);
        assert.ok(paper.tools.find(t => t.tool_id === "picard").use_summary.includes("duplicate statistics"));
      }
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("biobambam");
    const names = () => page.locator("#results h2").evaluateAll(nodes => nodes
        .map(h => h.firstChild?.textContent.trim()).filter(n => ["biobambam","biobambam2"].includes(n)).sort());
    for (const [status,items] of [["native-subset-validated",["biobambam2"]],["method-overlap",["biobambam"]],["missing",[]]]) {
      await page.locator("#coverage").selectOption(status);
      assert.deepEqual(await names(),items);
    }
    for (const file of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(url(file));
      const notice = page.locator("#biobambam2-notice");
      assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"),"biobambam2-notice");
      const text = await notice.innerText();
      for (const term of ["250 papers","601 named tools","412 validated families","162 native","250 upstream",
                          "3,077 reviewed observations","167 missing labels","Warnings and required actions",
                          "SKIP3","FAIL2","WARNINGS.md","P056","P082","P146","207,024","206,976","60 differed",
                          "446 in duplicate status","MAPQ ≥10","616,826"]) assert.ok(text.includes(term),file+" "+term);
      const href = "https://github.com/robbyjo/OmicsMatic/blob/main/"+family.current_documentation;
      assert.ok((await notice.getByRole("link").evaluateAll(a => a.map(v => v.href))).includes(href));
    }
    assert.deepEqual(errors,[]);
    console.log("Verified the two biobambam2 paper roles, independent unresolved label, commands, filters and notices.");
  } finally { await context.close(); }
}
if (process.argv.length !== 5) throw new Error("Usage: node check_catalog.cjs CHROMIUM ROOT PROFILE");
verify(...process.argv.slice(2)).catch(error => { console.error(error); process.exitCode=1; });
