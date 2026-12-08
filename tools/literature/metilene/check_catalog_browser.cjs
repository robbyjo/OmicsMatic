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
    for (const marker of ["**362 tool families**","126 native Java families","236 upstream integrations","203 missing labels","(metilene/REGISTRY.json)"]) assert.ok(intro.includes(marker),"handover headline: "+marker);
    await page.goto(site("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, file] of Object.entries({papers:"papers.json",tools:"tool-inventory.json",summary:"summary.json"}))
      assert.deepEqual(data[key],JSON.parse(await fs.readFile(path.resolve(root,"docs/literature/omics-2023-2026",file),"utf8")));
    assert.equal(await page.locator("#results article").count(),250);
    const family = data.tools.find(x => x.id === "metilene");
    assert.deepEqual(family.papers,["P174"]);
    assert.equal(family.implementation_status,"native-subset-validated");
    assert.equal(family.native_commands.length,4);
    assert.deepEqual(family.upstream_commands,["metilene original-discover","metilene original-regions","metilene original-cpg"]);
    for (const pid of family.papers) {
      const row=page.locator("#"+pid).locator("xpath=.//tbody/tr[td[1]/text()[1]='metilene']");
      assert.equal(await row.count(),1,pid+" tool row");
      assert.equal(await row.locator("summary").filter({hasText:/^Evidence locator$/}).count(),1,pid+" evidence locator");
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("metilene tests for differential methylation in two groups");
    await page.locator("#coverage").selectOption("native-subset-validated");
    assert.equal(await page.locator("#results article").count(),1);
    assert.ok((await page.locator("#results h2").innerText()).startsWith("metilene"));
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await page.locator("#results article").count(),0);
    await page.locator("#query").fill("MutPred2");
    assert.ok((await page.locator("#results h2").allTextContents()).some(x=>x.startsWith("MutPred2")));
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(site(name));
      const notice=page.locator("#metilene-notice"), text=await notice.innerText();
      assert.equal(await page.locator('[id$="-notice"]').filter({hasText:"validated families"}).first().getAttribute("id"),"metilene-notice");
      assert.ok((await notice.locator("p").first().innerText()).includes("362 validated families (126 native, 236 upstream)"));
      for (const marker of ["362 validated families","126 native","236 upstream","3,009 of 3,009","203 missing labels",
                            "P174","598","585","13","314","185","0.01","CpGs","drop-site","597 covered","598-target","empty interval","three matched healthy donors","SKIP3","FAIL2"])
        assert.ok(text.includes(marker),name+" missing "+marker);
      assert.ok((await notice.getByRole("link").getAttribute("href")).endsWith("literature/metilene/README.md"));
      const body=await page.locator("body").textContent();
      assert.ok(!body.includes("Three remain pending: Image Studio/Lite (six papers), metilene"));
      assert.ok(!body.includes("BWA-meth for bisulfite data remains pending."));
    }
    assert.deepEqual(errors,[]);
    console.log("PASS. P174 source evidence, all three embedded catalogs, actions, current filters and both offline pages.");
  } finally {await context.close();}
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog_browser.cjs CHROMIUM ROOT EMPTY_PROFILE_DIRECTORY");
check(...process.argv.slice(2)).catch(error=>{console.error(error);process.exitCode=1;});
