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
    for (const marker of ["**364 tool families**","126 native Java families","238 upstream integrations","201 missing labels","(manta/REGISTRY.json)"]) assert.ok(intro.includes(marker),"handover headline: "+marker);
    await page.goto(site("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, file] of Object.entries({papers:"papers.json",tools:"tool-inventory.json",summary:"summary.json"}))
      assert.deepEqual(data[key],JSON.parse(await fs.readFile(path.resolve(root,"docs/literature/omics-2023-2026",file),"utf8")));
    assert.equal(await page.locator("#results article").count(),250);
    assert.equal(data.papers.flatMap(p => p.tools).length,3010);
    const family = data.tools.find(x => x.id === "manta");
    assert.deepEqual(family.papers,["P089"]);
    assert.equal(family.implementation_status,"upstream-adapter-validated");
    assert.deepEqual(family.native_commands,["manta review-loci","manta review-bedpe","manta read-frequency"]);
    assert.deepEqual(family.upstream_commands,["manta original-call"]);
    for (const pid of family.papers) {
      const row=page.locator("#"+pid).locator("xpath=.//tbody/tr[td[1]/text()[1]='Manta']");
      assert.equal(await row.count(),1,pid+" tool row");
      assert.equal(await row.locator("summary").filter({hasText:/^Evidence locator$/}).count(),1,pid+" evidence locator");
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("Manta detects structural variants from paired-end alignments");
    await page.locator("#coverage").selectOption("upstream-adapter-validated");
    assert.equal(await page.locator("#results article").count(),1);
    assert.ok((await page.locator("#results h2").innerText()).startsWith("Manta"));
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await page.locator("#results article").count(),0);
    await page.locator("#query").fill("MutPred2");
    assert.ok((await page.locator("#results h2").allTextContents()).some(x=>x.startsWith("MutPred2")));
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(site(name));
      const notice=page.locator("#manta-notice"), text=await notice.innerText();
      assert.equal(await page.locator('[id$="-notice"]').filter({hasText:"validated families"}).first().getAttribute("id"),"manta-notice");
      assert.ok((await notice.locator("p").first().innerText()).includes("364 validated families (126 native, 238 upstream)"));
      for (const marker of ["364 validated families","126 native","238 upstream","3,010 of 3,010","201 missing labels",
                            "P089","1.4.0","eight paired cases","18 rows","nine case labels","55","38","13,135","210,160","1,129","archived","IGV","MATEID","eight-column","SKIP3","FAIL2"])
        assert.ok(text.includes(marker),name+" missing "+marker);
      assert.ok((await notice.getByRole("link").getAttribute("href")).endsWith("literature/manta/README.md"));
      const body=await page.locator("body").textContent();
      assert.ok(!body.includes("Three remain pending: Image Studio/Lite (six papers), metilene"));
      assert.ok(!body.includes("BWA-meth for bisulfite data remains pending."));
    }
    assert.deepEqual(errors,[]);
    console.log("PASS. P089 source evidence, all three embedded catalogs, actions, current filters and both offline pages.");
  } finally {await context.close();}
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog_browser.cjs CHROMIUM ROOT EMPTY_PROFILE_DIRECTORY");
check(...process.argv.slice(2)).catch(error=>{console.error(error);process.exitCode=1;});
