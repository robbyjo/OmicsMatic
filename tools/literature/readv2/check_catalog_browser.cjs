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
    for (const marker of ["**383 tool families**","135 native Java families","248 upstream integrations","191 missing labels","(readv2/REGISTRY.json)"]) assert.ok(intro.includes(marker),"handover headline: "+marker);
    await page.goto(site("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, file] of Object.entries({papers:"papers.json",tools:"tool-inventory.json",summary:"summary.json"}))
      assert.deepEqual(data[key],JSON.parse(await fs.readFile(path.resolve(root,"docs/literature/omics-2023-2026",file),"utf8")));
    assert.equal(await page.locator("#results article").count(),250);
    assert.equal(data.papers.flatMap(p => p.tools).length,3024);
    assert.equal(new Set(data.papers.map(p=>p.doi)).size,250);
    assert.equal(data.tools.length,595);
    const proof=JSON.parse(await fs.readFile(path.resolve(root,"docs/literature/readv2/ADDITIONAL-ROLES.json"),"utf8"));
    assert.equal(Object.keys(proof.families).length,9);
    const registry=JSON.parse(await fs.readFile(path.resolve(root,"docs/literature/readv2/REGISTRY.json"),"utf8"));
    const ledger=JSON.parse(await fs.readFile(path.resolve(root,"tools/literature/reviewed-uses.json"),"utf8"));
    assert.equal(registry.length,636);
    assert.equal(ledger.reviews.length,3024);
    assert.equal(data.tools.filter(x=>x.implementation_status==="missing").length,191);
    let newUses=0;
    for (const [id,record] of Object.entries(proof.families)) {
      const tool=data.tools.find(t=>t.id===id);
      assert.equal(tool.implementation_status,"missing",id);
      assert.deepEqual(tool.papers,Object.keys(record.papers).sort());
      for (const [pid,source] of Object.entries(record.papers)) {
        const paper=data.papers.find(p=>p.paper_id===pid);
        const use=paper.tools.filter(r=>r.tool_id===id);
        assert.equal(use.length,1);
        assert.equal(use[0].evidence_paragraph_sha256,source.primary.sha256);
        assert.equal(use[0].use_summary,source.use_summary);
        const definition=registry.filter(t=>t.id===id);
        assert.equal(definition.length,1,id);
        assert.equal(definition[0].current_coverage,"missing");
        assert.equal(definition[0].pattern,record.pattern);
        assert.equal(use[0].evidence_locator,source.evidence_locator);
        const reviewed=ledger.reviews.filter(r=>r.pmcid===source.pmcid && r.tool_id===id);
        assert.equal(reviewed.length,1);
        assert.equal(reviewed[0].doi,source.doi);
        assert.equal(reviewed[0].use_summary,source.use_summary);
        assert.equal(reviewed[0].matched_text,source.primary.matched_text);
        assert.equal(reviewed[0].version_reported,source.version);
        const row=page.locator("#"+pid).locator("xpath=.//tbody/tr[td[1]/text()[1]='"+tool.name+"']");
        assert.equal(await row.count(),1,pid+" "+id);
        assert.ok((await row.locator("details").first().textContent()).includes(source.primary.sha256));
        newUses++;
      }
    }
    assert.equal(newUses,13);
    const family=data.tools.find(x=>x.id==="read-kinship");
    assert.deepEqual(family.papers,["P071"]);
    assert.equal(family.implementation_status,"native-subset-validated");
    assert.deepEqual(family.native_commands,["readv2 kinship"]);
    assert.deepEqual(family.upstream_commands,["readv2 original"]);
    const row=page.locator("#P071").locator("xpath=.//tbody/tr[td[1]/text()[1]='READ']");
    assert.equal(await row.count(),1);
    assert.equal(await row.locator("summary").filter({hasText:/^Evidence locator$/}).count(),1);
    assert.ok((await row.locator("details").first().textContent()).includes("0a2ef8e155c0dfaa0b2205ef78253c90bf04be3ff3c68754dccf5d9d0713144a"));
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("Java computes READv2 pairwise mismatch");
    await page.locator("#coverage").selectOption("native-subset-validated");
    assert.equal(await page.locator("#results article").count(),1);
    assert.ok((await page.locator("#results h2").innerText()).startsWith("READ"));
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await page.locator("#results article").count(),0);
    await page.locator("#query").fill("hapROH");
    assert.ok((await page.locator("#results h2").allTextContents()).some(x=>x.startsWith("hapROH")));
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(site(name));
      const notice=page.locator("#readv2-notice"), text=await notice.innerText();
      assert.equal(await page.locator('[id$="-notice"]').filter({hasText:"validated families"}).first().getAttribute("id"),"readv2-notice");
      assert.ok((await notice.locator("p").first().innerText()).includes("383 validated families (135 native, 248 upstream)"));
      for (const marker of ["383 validated families","135 native","248 upstream","3,024 of 3,024","191 missing labels",
                            "P071","2.1.1","4,371","94 people","13 previously missing applications","nine tools","41 siblings","41 parent–offspring","10,000","centered on normalized P0","SKIP3","FAIL2"])
        assert.ok(text.includes(marker),name+" missing "+marker);
      assert.ok((await notice.getByRole("link",{name:"Command and study roles"}).getAttribute("href")).endsWith("literature/readv2/README.md"));
    }
    assert.deepEqual(errors,[]);
    console.log("PASS. Verified both offline pages, 250 distinct articles, 3024 uses, 383 validated families, nine new labels, 13 additional source roles, both READv2 operations, filtering and warnings.");
  } finally {await context.close();}
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog_browser.cjs CHROMIUM ROOT EMPTY_PROFILE_DIRECTORY");
check(...process.argv.slice(2)).catch(error=>{console.error(error);process.exitCode=1;});
