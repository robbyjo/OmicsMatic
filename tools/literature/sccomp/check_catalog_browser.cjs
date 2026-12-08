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
    for (const marker of ["**370 tool families**","127 native Java families","243 upstream integrations","195 missing labels","(sccomp/REGISTRY.json)"]) assert.ok(intro.includes(marker),"handover headline: "+marker);
    await page.goto(site("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, file] of Object.entries({papers:"papers.json",tools:"tool-inventory.json",summary:"summary.json"}))
      assert.deepEqual(data[key],JSON.parse(await fs.readFile(path.resolve(root,"docs/literature/omics-2023-2026",file),"utf8")));
    assert.equal(await page.locator("#results article").count(),250);
    assert.equal(data.papers.flatMap(p => p.tools).length,3011);
    const family = data.tools.find(x => x.id === "sccomp");
    assert.deepEqual(family.papers,["P145","P228"]);
    assert.equal(family.implementation_status,"upstream-adapter-validated");
    assert.deepEqual(family.native_commands,["prepare","posterior-test","likelihood","predict"].map(op=>"sccomp "+op));
    assert.deepEqual(family.upstream_commands,["sccomp original"]);
    assert.equal(data.tools.find(x=>x.id==="expansionhunter-denovo").implementation_status,"upstream-adapter-validated");
    for (const pid of family.papers) {
      const row=page.locator("#"+pid).locator("xpath=.//tbody/tr[td[1]/text()[1]='sccomp']");
      assert.equal(await row.count(),1,pid+" tool row");
      assert.equal(await row.locator("summary").filter({hasText:/^Evidence locator$/}).count(),1,pid+" evidence locator");
      if(pid==="P145"){
        const evidence=row.locator("details").first();
        assert.ok((await evidence.textContent()).includes("Main article JATS figure caption"));
        assert.ok((await evidence.textContent()).includes("a3b853c557c35989072f083a1fec42961edae82caccf059d195ec27a88bc1834"));
        assert.ok(!(await evidence.textContent()).includes("undefined"));
        assert.ok((await evidence.locator("a").first().getAttribute("data-link")).endsWith("#Fig6"));
      }
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("sccomp fits Bayesian models for cell-type composition");
    await page.locator("#coverage").selectOption("upstream-adapter-validated");
    assert.equal(await page.locator("#results article").count(),1);
    assert.ok((await page.locator("#results h2").innerText()).startsWith("sccomp"));
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await page.locator("#results article").count(),0);
    await page.locator("#query").fill("popV");
    assert.ok((await page.locator("#results h2").allTextContents()).some(x=>x.startsWith("popV")));
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(site(name));
      const notice=page.locator("#sccomp-notice"), text=await notice.innerText();
      assert.equal(await page.locator('[id$="-notice"]').filter({hasText:"validated families"}).first().getAttribute("id"),"sccomp-notice");
      assert.ok((await notice.locator("p").first().innerText()).includes("370 validated families (127 native, 243 upstream)"));
      for (const marker of ["370 validated families","127 native","243 upstream","3,011 of 3,011","195 missing labels",
                            "P145","P228","2.0.0","1,697","six Tabula Muris mice","Figure 6","per-chain","zero counts","FDR","SKIP3","FAIL2"])
        assert.ok(text.includes(marker),name+" missing "+marker);
      assert.ok((await notice.getByRole("link").getAttribute("href")).endsWith("literature/sccomp/README.md"));
      const body=await page.locator("body").textContent();
      assert.ok(!body.includes("Three remain pending: Image Studio/Lite (six papers), metilene"));
      assert.ok(!body.includes("BWA-meth for bisulfite data remains pending."));
    }
    assert.deepEqual(errors,[]);
    console.log("PASS. P145 figure legend and P228 method source evidence, all three embedded catalogs, actions, current filters and both offline pages.");
  } finally {await context.close();}
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog_browser.cjs CHROMIUM ROOT EMPTY_PROFILE_DIRECTORY");
check(...process.argv.slice(2)).catch(error=>{console.error(error);process.exitCode=1;});
