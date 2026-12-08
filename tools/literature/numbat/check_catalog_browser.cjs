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
    for (const marker of ["**369 tool families**","127 native Java families","242 upstream integrations","196 missing labels","(numbat/REGISTRY.json)"]) assert.ok(intro.includes(marker),"handover headline: "+marker);
    await page.goto(site("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, file] of Object.entries({papers:"papers.json",tools:"tool-inventory.json",summary:"summary.json"}))
      assert.deepEqual(data[key],JSON.parse(await fs.readFile(path.resolve(root,"docs/literature/omics-2023-2026",file),"utf8")));
    assert.equal(await page.locator("#results article").count(),250);
    assert.equal(data.papers.flatMap(p => p.tools).length,3010);
    const family = data.tools.find(x => x.id === "numbat");
    assert.deepEqual(family.papers,["P117"]);
    assert.equal(family.implementation_status,"upstream-adapter-validated");
    assert.deepEqual(family.native_commands,["allele-bulk","allele-hmm","allele-segment","joint-posterior","clone-posterior","clone-composition","compare-calls"].map(op=>"numbat "+op));
    assert.deepEqual(family.upstream_commands,["numbat original"]);
    assert.equal(data.tools.find(x=>x.id==="expansionhunter-denovo").implementation_status,"upstream-adapter-validated");
    for (const pid of family.papers) {
      const row=page.locator("#"+pid).locator("xpath=.//tbody/tr[td[1]/text()[1]='Numbat']");
      assert.equal(await row.count(),1,pid+" tool row");
      assert.equal(await row.locator("summary").filter({hasText:/^Evidence locator$/}).count(),1,pid+" evidence locator");
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("Numbat infers copy-number changes and clones");
    await page.locator("#coverage").selectOption("upstream-adapter-validated");
    assert.equal(await page.locator("#results article").count(),1);
    assert.ok((await page.locator("#results h2").innerText()).startsWith("Numbat"));
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await page.locator("#results article").count(),0);
    await page.locator("#query").fill("sccomp");
    assert.ok((await page.locator("#results h2").allTextContents()).some(x=>x.startsWith("sccomp")));
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(site(name));
      const notice=page.locator("#numbat-notice"), text=await notice.innerText();
      assert.equal(await page.locator('[id$="-notice"]').filter({hasText:"validated families"}).first().getAttribute("id"),"numbat-notice");
      assert.ok((await notice.locator("p").first().innerText()).includes("369 validated families (127 native, 242 upstream)"));
      for (const marker of ["369 validated families","127 native","242 upstream","3,010 of 3,010","196 missing labels",
                            "P117","1.4.2","2.6","1,193","511","48 printed","24 cluster","1,804","0.93 Mb","no_final_fit","segment 10a","3.223","inclusive","SKIP3","FAIL2"])
        assert.ok(text.includes(marker),name+" missing "+marker);
      assert.ok((await notice.getByRole("link").getAttribute("href")).endsWith("literature/numbat/README.md"));
      const body=await page.locator("body").textContent();
      assert.ok(!body.includes("Three remain pending: Image Studio/Lite (six papers), metilene"));
      assert.ok(!body.includes("BWA-meth for bisulfite data remains pending."));
    }
    assert.deepEqual(errors,[]);
    console.log("PASS. P117 source evidence, all three embedded catalogs, actions, current filters and both offline pages.");
  } finally {await context.close();}
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog_browser.cjs CHROMIUM ROOT EMPTY_PROFILE_DIRECTORY");
check(...process.argv.slice(2)).catch(error=>{console.error(error);process.exitCode=1;});
