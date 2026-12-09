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
    for (const marker of ["**386 tool families**","138 native Java families","248 upstream integrations","188 missing labels","(angsd/REGISTRY.json)"]) assert.ok(intro.includes(marker),"handover headline: "+marker);
    const handover=await fs.readFile(path.resolve(root,"docs/literature/HANDOVER_CURRENT.md"),"utf8");
    assert.ok(handover.includes("Next native priority is Image Studio band quantification (six papers)"));
    assert.ok(handover.includes("Next genetics-specific priority is ContamMix"));
    const warningMarkers = ["14 of 16 fitted fields", "all eight point estimates", "Method 1 maximum-likelihood jackknife standard errors",
                            "use original ANGSD 0.935", "published participant estimates", "matched all 16 fitted fields", "Above the default depth limit"];
    for (const marker of warningMarkers) assert.ok(handover.includes(marker), "handover study warning: "+marker);
    await page.goto(site("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, file] of Object.entries({papers:"papers.json",tools:"tool-inventory.json",summary:"summary.json"}))
      assert.deepEqual(data[key],JSON.parse(await fs.readFile(path.resolve(root,"docs/literature/omics-2023-2026",file),"utf8")));
    assert.equal(await page.locator("#results article").count(),250);
    assert.equal(data.papers.flatMap(p => p.tools).length,3024);
    assert.equal(new Set(data.papers.map(p=>p.doi)).size,250);
    assert.equal(data.tools.length,595);
    const family = data.tools.find(x => x.id==="angsd");
    const read = file => fs.readFile(path.resolve(root, file),"utf8").then(JSON.parse);
    const registry = await read("docs/literature/angsd/REGISTRY.json"), scope=await read("docs/literature/angsd/CATALOG-SCOPE.json");
    const ledger = await read("tools/literature/reviewed-uses.json");
    assert.equal(registry.length,636);
    assert.equal(ledger.reviews.length,3024);
    assert.equal(data.tools.filter(x=>x.implementation_status==="missing").length,188);
    assert.deepEqual(family.papers,["P002","P071"]);
    assert.equal(family.implementation_status,"native-subset-validated");
    assert.deepEqual(family.native_commands,["angsd counts","angsd estimate"]);
    assert.deepEqual(family.upstream_commands,["angsd original"]);
    assert.equal(scope.qualified_family_credit,1);
    assert.equal(scope.study_addendum.status,"PARTIAL");
    assert.equal(scope.corrected_study.status,"PASS");
    assert.ok(scope.study_addendum.user_action.includes("original ANGSD 0.935"));
    assert.ok(family.paper_role_coverage.P071.includes("14 of 16 fitted fields"));
    assert.equal(scope.counts.missing_labels,188);
    assert.equal(scope.missing_labels_by_paper_count["2"],7);
    assert.equal(registry.find(r=>r.id==="image-studio").current_coverage,"missing");
    assert.deepEqual(data.tools.find(r=>r.id==="image-studio").papers,["P001","P018","P020","P057","P144","P174"]);
    for (const [id,digest] of Object.entries({P002:"99934757bff8c500683f39336ea1cce9502bf5dff7d2f2a4df69f5195d1298f1",P071:"415fc0600af8550496807313ac27c42dfa1be9d561164df9059bda2bef529b04"})) {
      const paper=data.papers.find(p=>p.paper_id===id), use=paper.tools.find(r=>r.tool_id==="angsd");
      assert.equal(use.evidence_paragraph_sha256,digest);
      const reviewed=ledger.reviews.find(r=>r.pmcid===paper.pmcid && r.tool_id==="angsd");
      assert.equal(reviewed.use_summary,use.use_summary);
      if (id==="P071") {
        assert.equal(reviewed.implementation_scope_note,use.implementation_scope_note);
        assert.equal(use.implementation_scope_note,family.paper_role_coverage.P071);
      }
      const row=page.locator("#"+id).locator("xpath=.//tbody/tr[td[1]/text()[1]='ANGSD']");
      assert.equal(await row.count(),1);
      assert.ok((await row.locator("details").first().textContent()).includes(digest));
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("Native Java counts A/C/G/T bases");
    await page.locator("#coverage").selectOption("native-subset-validated");
    assert.equal(await page.locator("#results article").count(),1);
    assert.ok((await page.locator("#results h2").innerText()).startsWith("ANGSD"));
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await page.locator("#results article").count(),0);
    await page.locator("#query").fill("Image Studio");
    assert.ok((await page.locator("#results h2").allTextContents()).some(x=>x.toLowerCase().startsWith("image studio")));
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(site(name));
      const notice=page.locator("#angsd-notice"), text=await notice.innerText();
      assert.equal(await page.locator('[id$="-notice"]').filter({hasText:"validated families"}).first().getAttribute("id"),"angsd-notice");
      assert.ok((await notice.locator("p").first().innerText()).includes("386 validated families (138 native, 248 upstream)"));
      for (const marker of ["250 papers","595 named tools","386 validated families","138 native","248 upstream","3,024 of 3,024","188 missing labels",
                            "P002","P071","0.935","0.944","4,828,022","2,521,728","SKIP3","FAIL2"])
        assert.ok(text.includes(marker),name+" missing "+marker);
      for (const marker of warningMarkers) assert.ok(text.includes(marker),name+" missing study warning: "+marker);
      assert.ok((await notice.getByRole("link",{name:"Command and study roles"}).getAttribute("href")).endsWith("literature/angsd/README.md"));
    }
    assert.deepEqual(errors,[]);
    console.log("PASS. Both offline pages, 250 distinct DOIs, 3,024 uses, 595 tools, 386 validated families, two verified ANGSD roles, scope, filters and warnings.");
  } finally {await context.close();}
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog_browser.cjs CHROMIUM ROOT EMPTY_PROFILE_DIRECTORY");
check(...process.argv.slice(2)).catch(error=>{console.error(error);process.exitCode=1;});
