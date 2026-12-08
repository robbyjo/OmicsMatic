// Verify the filtered catalog, primary article evidence and actions with external requests disabled.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright");

async function check(executablePath, root, profile) {
  const context = await chromium.launchPersistentContext(profile, {executablePath, headless:true});
  try {
    await context.route(/^https?:/, route => route.abort());
    const page = await context.newPage(), errors = [];
    page.on("pageerror", error => errors.push(error.message));
    const site = name => pathToFileURL(path.resolve(root, "site", name)).href;
    const intro=(await fs.readFile(path.resolve(root,"docs/literature/HANDOVER_CURRENT.md"),"utf8")).split(/\r?\n\r?\n/)[1];
    for (const marker of ["**384 tool families**","136 native Java families","248 upstream integrations","190 missing labels","(haproh/REGISTRY.json)"]) assert.ok(intro.includes(marker),"handover headline: "+marker);
    await page.goto(site("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, file] of Object.entries({papers:"papers.json",tools:"tool-inventory.json",summary:"summary.json"}))
      assert.deepEqual(data[key],JSON.parse(await fs.readFile(path.resolve(root,"docs/literature/omics-2023-2026",file),"utf8")));
    assert.equal(await page.locator("#results article").count(),250);
    assert.equal(data.papers.flatMap(p => p.tools).length,3024);
    assert.equal(new Set(data.papers.map(p=>p.doi)).size,250);
    assert.equal(data.tools.length,595);
    const family = data.tools.find(x => x.id==="haproh");
    const read = file => fs.readFile(path.resolve(root, file),"utf8").then(JSON.parse);
    const registry = await read("docs/literature/haproh/REGISTRY.json"), scope=await read("docs/literature/haproh/CATALOG-SCOPE.json");
    const ledger = await read("tools/literature/reviewed-uses.json");
    assert.equal(registry.length,636);
    assert.equal(ledger.reviews.length,3024);
    assert.equal(data.tools.filter(x=>x.implementation_status==="missing").length,190);
    assert.deepEqual(family.papers,["P025","P071"]);
    assert.equal(family.implementation_status,"native-subset-validated");
    assert.deepEqual(family.native_commands,["haproh infer","haproh segments","haproh summarize","haproh population-size"]);
    assert.deepEqual(family.upstream_commands,["haproh original"]);
    assert.equal(scope.qualified_family_credit,1);
    assert.equal(registry.find(r=>r.id==="hapcon").current_coverage,"missing");
    for (const [id,digest] of Object.entries({P025:"937274e8200f1dda5faad8f7828089e03b992e3da0257e1d070179559705106e",P071:"18d461b073d6fe80f86dc71fe7c962f6da721d10b631269845342010812e9fbe"})) {
      const paper=data.papers.find(p=>p.paper_id===id), use=paper.tools.find(r=>r.tool_id==="haproh");
      assert.equal(use.evidence_paragraph_sha256,digest);
      const reviewed=ledger.reviews.find(r=>r.pmcid===paper.pmcid && r.tool_id==="haproh");
      assert.equal(reviewed.use_summary,use.use_summary);
      const row=page.locator("#"+id).locator("xpath=.//tbody/tr[td[1]/text()[1]='hapROH']");
      assert.equal(await row.count(),1);
      assert.ok((await row.locator("details").first().textContent()).includes(digest));
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("Native Java infers autosomal ROH");
    await page.locator("#coverage").selectOption("native-subset-validated");
    assert.equal(await page.locator("#results article").count(),1);
    assert.ok((await page.locator("#results h2").innerText()).startsWith("hapROH"));
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await page.locator("#results article").count(),0);
    await page.locator("#query").fill("hapCon");
    assert.ok((await page.locator("#results h2").allTextContents()).some(x=>x.toLowerCase().startsWith("hapcon")));
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(site(name));
      const notice=page.locator("#haproh-notice"), text=await notice.innerText();
      assert.equal(await page.locator('[id$="-notice"]').filter({hasText:"validated families"}).first().getAttribute("id"),"haproh-notice");
      assert.ok((await notice.locator("p").first().innerText()).includes("384 validated families (136 native, 248 upstream)"));
      for (const marker of ["250 papers","595 named tools","384 validated families","136 native","248 upstream","3,024 of 3,024","190 missing labels",
                            "P025","P071","0.70","748.01","5,284","400,000","SKIP3","FAIL2"])
        assert.ok(text.includes(marker),name+" missing "+marker);
      assert.ok((await notice.getByRole("link",{name:"Command and study roles"}).getAttribute("href")).endsWith("literature/haproh/README.md"));
    }
    assert.deepEqual(errors,[]);
    console.log("PASS. Both offline pages, 250 distinct DOIs, 3,024 uses, 595 tools, 384 validated families, two verified hapROH roles, scope, filters and warnings.");
  } finally {await context.close();}
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog_browser.cjs CHROMIUM ROOT EMPTY_PROFILE_DIRECTORY");
check(...process.argv.slice(2)).catch(error=>{console.error(error);process.exitCode=1;});
