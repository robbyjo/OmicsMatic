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
    for (const marker of ["**373 tool families**","129 native Java families","244 upstream integrations","192 missing labels","(tissue/REGISTRY.json)"]) assert.ok(intro.includes(marker),"handover headline: "+marker);
    await page.goto(site("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, file] of Object.entries({papers:"papers.json",tools:"tool-inventory.json",summary:"summary.json"}))
      assert.deepEqual(data[key],JSON.parse(await fs.readFile(path.resolve(root,"docs/literature/omics-2023-2026",file),"utf8")));
    assert.equal(await page.locator("#results article").count(),250);
    assert.equal(data.papers.flatMap(p => p.tools).length,3011);
    const family = data.tools.find(x => x.id === "tissue-sc");
    assert.deepEqual(family.papers,["P009"]);
    assert.equal(family.implementation_status,"native-subset-validated");
    assert.deepEqual(family.native_commands,["graph","predict-spage","intervals","mi-ttest","evaluate","concordant-de"].map(op=>"tissue "+op));
    assert.deepEqual(family.upstream_commands,["tissue original"]);
    assert.equal(data.tools.find(x=>x.id==="expansionhunter-denovo").implementation_status,"upstream-adapter-validated");
    for (const pid of family.papers) {
      const row=page.locator("#"+pid).locator("xpath=.//tbody/tr[td[1]/text()[1]='TISSUE']");
      assert.equal(await row.count(),1,pid+" tool row");
      assert.equal(await row.locator("summary").filter({hasText:/^Evidence locator$/}).count(),1,pid+" evidence locator");
      const ev=await row.locator("details").first().textContent();
      assert.ok(ev.includes("8e05e8a80e96caa95aef168ab1b1abb85fa1cbaa8a7571636b3c7a861237f221"));
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("TISSUE estimates uncertainty in spatial gene predictions");
    await page.locator("#coverage").selectOption("native-subset-validated");
    assert.equal(await page.locator("#results article").count(),1);
    assert.ok((await page.locator("#results h2").innerText()).startsWith("TISSUE"));
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await page.locator("#results article").count(),0);
    await page.locator("#query").fill("LCV");
    assert.ok((await page.locator("#results h2").allTextContents()).some(x=>x.startsWith("LCV")));
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(site(name));
      const notice=page.locator("#tissue-notice"), text=await notice.innerText();
      assert.equal(await page.locator('[id$="-notice"]').filter({hasText:"validated families"}).first().getAttribute("id"),"tissue-notice");
      assert.ok((await notice.locator("p").first().innerText()).includes("373 validated families (129 native, 244 upstream)"));
      for (const marker of ["373 validated families","129 native","244 upstream","3,011 of 3,011","192 missing labels",
                            "P009","286,720","21 mouse","85.15%","87.84%","strict interval endpoints","held-out genes","TISSUE","SKIP3","FAIL2"])
        assert.ok(text.includes(marker),name+" missing "+marker);
      assert.ok((await notice.getByRole("link",{name:"Command and study roles"}).getAttribute("href")).endsWith("literature/tissue/README.md"));
      assert.ok((await notice.getByRole("link",{name:"Published mouse calibration curves"}).getAttribute("href")).endsWith("tissue/REVIEW-PUBLISHED.json"));
      const body=await page.locator("body").textContent();
      assert.ok(!body.includes("Three remain pending: Image Studio/Lite (six papers), metilene"));
      assert.ok(!body.includes("BWA-meth for bisulfite data remains pending."));
    }
    assert.deepEqual(errors,[]);
    console.log("PASS. P009 publication evidence and seven TISSUE commands, all three embedded catalogs, actions, current filters and both offline pages.");
  } finally {await context.close();}
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog_browser.cjs CHROMIUM ROOT EMPTY_PROFILE_DIRECTORY");
check(...process.argv.slice(2)).catch(error=>{console.error(error);process.exitCode=1;});
