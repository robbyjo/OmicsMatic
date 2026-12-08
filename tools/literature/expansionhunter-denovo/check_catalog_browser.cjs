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
    for (const marker of ["**366 tool families**","126 native Java families","240 upstream integrations","199 missing labels","(expansionhunter-denovo/REGISTRY.json)"]) assert.ok(intro.includes(marker),"handover headline: "+marker);
    await page.goto(site("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, file] of Object.entries({papers:"papers.json",tools:"tool-inventory.json",summary:"summary.json"}))
      assert.deepEqual(data[key],JSON.parse(await fs.readFile(path.resolve(root,"docs/literature/omics-2023-2026",file),"utf8")));
    assert.equal(await page.locator("#results article").count(),250);
    assert.equal(data.papers.flatMap(p => p.tools).length,3010);
    const family = data.tools.find(x => x.id === "expansionhunter-denovo");
    assert.deepEqual(family.papers,["P179"]);
    assert.equal(family.implementation_status,"upstream-adapter-validated");
    assert.deepEqual(family.native_commands,["case-control-locus","case-control-motif","outlier-locus","outlier-motif","intersect-ibd","match-loci"].map(op=>"expansionhunter-denovo "+op));
    assert.deepEqual(family.upstream_commands,["expansionhunter-denovo original-profile","expansionhunter-denovo original-merge"]);
    assert.equal(data.tools.find(x=>x.id==="expansionhunter").implementation_status,"upstream-adapter-validated");
    for (const pid of family.papers) {
      const row=page.locator("#"+pid).locator("xpath=.//tbody/tr[td[1]/text()[1]='ExpansionHunter Denovo']");
      assert.equal(await row.count(),1,pid+" tool row");
      assert.equal(await row.locator("summary").filter({hasText:/^Evidence locator$/}).count(),1,pid+" evidence locator");
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("ExpansionHunter Denovo discovers repeat expansions from short-read alignments");
    await page.locator("#coverage").selectOption("upstream-adapter-validated");
    assert.equal(await page.locator("#results article").count(),1);
    assert.ok((await page.locator("#results h2").innerText()).startsWith("ExpansionHunter Denovo"));
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await page.locator("#results article").count(),0);
    await page.locator("#query").fill("RE2C");
    assert.ok((await page.locator("#results h2").allTextContents()).some(x=>x.startsWith("RE2C")));
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(site(name));
      const notice=page.locator("#expansionhunter-denovo-notice"), text=await notice.innerText();
      assert.equal(await page.locator('[id$="-notice"]').filter({hasText:"validated families"}).first().getAttribute("id"),"expansionhunter-denovo-notice");
      assert.ok((await notice.locator("p").first().innerText()).includes("366 validated families (126 native, 240 upstream)"));
      for (const marker of ["366 validated families","126 native","240 upstream","3,010 of 3,010","199 missing labels",
                            "P179","0.9.0","0.07864","Bonferroni P=1","321","361","45,071","44,158","one synthetic diploid genome","600 bp","FASTA index","30×-normalized","40×","SKIP3","FAIL2"])
        assert.ok(text.includes(marker),name+" missing "+marker);
      assert.ok((await notice.getByRole("link").getAttribute("href")).endsWith("literature/expansionhunter-denovo/README.md"));
      const body=await page.locator("body").textContent();
      assert.ok(!body.includes("Three remain pending: Image Studio/Lite (six papers), metilene"));
      assert.ok(!body.includes("BWA-meth for bisulfite data remains pending."));
    }
    assert.deepEqual(errors,[]);
    console.log("PASS. P179 source evidence, all three embedded catalogs, actions, current filters and both offline pages.");
  } finally {await context.close();}
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog_browser.cjs CHROMIUM ROOT EMPTY_PROFILE_DIRECTORY");
check(...process.argv.slice(2)).catch(error=>{console.error(error);process.exitCode=1;});
