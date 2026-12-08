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
    for (const marker of ["**381 tool families**","133 native Java families","248 upstream integrations","184 missing labels","(ciri/REGISTRY.json)"]) assert.ok(intro.includes(marker),"handover headline: "+marker);
    await page.goto(site("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, file] of Object.entries({papers:"papers.json",tools:"tool-inventory.json",summary:"summary.json"}))
      assert.deepEqual(data[key],JSON.parse(await fs.readFile(path.resolve(root,"docs/literature/omics-2023-2026",file),"utf8")));
    assert.equal(await page.locator("#results article").count(),250);
    assert.equal(data.papers.flatMap(p => p.tools).length,3011);
    const labels = [
      ["ciri2","CIRI2","The original CIRI2 2.0.6 caller","upstream-adapter-validated",["cortex-candidates"],"detect-original"],
      ["ciriquant","CIRIquant","Java reproduces CIRIquant 1.1.3 junction counting","native-subset-validated",["quantify","matrix","cohort-overlap"],"quantify-original"]
    ];
    for (const [id,label,scope,status,ops,original] of labels) {
      const family=data.tools.find(x=>x.id===id);
      assert.deepEqual(family.papers,["P183"]);
      assert.equal(family.implementation_status,status);
      assert.deepEqual(family.native_commands,ops.map(op=>"ciri "+op));
      assert.deepEqual(family.upstream_commands,["ciri "+original]);
      const row=page.locator("#P183").locator("xpath=.//tbody/tr[td[1]/text()[1]='"+label+"']");
      assert.equal(await row.count(),1,label+" paper role");
      assert.equal(await row.locator("summary").filter({hasText:/^Evidence locator$/}).count(),1,label+" evidence locator");
      assert.ok((await row.locator("details").first().textContent()).includes("e552834017f9f221ca47403d4ba3342f45bc7009d63cd6f698c1f99fd7282b47"));
    }
    await page.locator("#tools-tab").click();
    for (const [id,label,scope,status] of labels) {
      await page.locator("#query").fill(scope);
      await page.locator("#coverage").selectOption(status);
      assert.equal(await page.locator("#results article").count(),1);
      assert.ok((await page.locator("#results h2").innerText()).startsWith(label));
      await page.locator("#coverage").selectOption("missing");
      assert.equal(await page.locator("#results article").count(),0);
    }
    await page.locator("#query").fill("IBDseq");
    assert.ok((await page.locator("#results h2").allTextContents()).some(x=>x.startsWith("IBDseq")));
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(site(name));
      const notice=page.locator("#ciri-notice"), text=await notice.innerText();
      assert.equal(await page.locator('[id$="-notice"]').filter({hasText:"validated families"}).first().getAttribute("id"),"ciri-notice");
      assert.ok((await notice.locator("p").first().innerText()).includes("381 validated families (133 native, 248 upstream)"));
      for (const marker of ["381 validated families","133 native","248 upstream","3,011 of 3,011","184 missing labels",
                            "P183","CIRI2 2.0.6","CIRIquant 1.1.3","134,712","1,500","24,243","18,241","23,548","single-end MSBB","1-based inclusive","prevalence threshold","SKIP3","FAIL2"])
        assert.ok(text.includes(marker),name+" missing "+marker);
      assert.ok((await notice.getByRole("link",{name:"Command and study roles"}).getAttribute("href")).endsWith("literature/ciri/README.md"));
      assert.ok((await notice.getByRole("link",{name:"Cardiac abundance and prevalence filter"}).getAttribute("href")).endsWith("ciri/REVIEW-HEART-PUBLISHED.json"));
      const body=await page.locator("body").textContent();
      assert.ok(!body.includes("Three remain pending: Image Studio/Lite (six papers), metilene"));
      assert.ok(!body.includes("No CIRIquant pseudo-reference or StringTie quantifier is supplied."));
      assert.ok(!body.includes("BWA-meth for bisulfite data remains pending."));
    }
    assert.deepEqual(errors,[]);
    console.log("PASS. P183 source roles, separate CIRI2 and CIRIquant primary credits, six operations, all three embedded catalogs, actions, current filters and both offline pages.");
  } finally {await context.close();}
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog_browser.cjs CHROMIUM ROOT EMPTY_PROFILE_DIRECTORY");
check(...process.argv.slice(2)).catch(error=>{console.error(error);process.exitCode=1;});
