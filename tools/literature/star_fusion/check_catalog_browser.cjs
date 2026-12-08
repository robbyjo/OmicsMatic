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
    for (const marker of ["**379 tool families**","132 native Java families","247 upstream integrations","186 missing labels","(star-fusion/REGISTRY.json)"]) assert.ok(intro.includes(marker),"handover headline: "+marker);
    await page.goto(site("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, file] of Object.entries({papers:"papers.json",tools:"tool-inventory.json",summary:"summary.json"}))
      assert.deepEqual(data[key],JSON.parse(await fs.readFile(path.resolve(root,"docs/literature/omics-2023-2026",file),"utf8")));
    assert.equal(await page.locator("#results article").count(),250);
    assert.equal(data.papers.flatMap(p => p.tools).length,3011);
    const labels = [["star-fusion","STAR-Fusion","STAR-Fusion identifies junctions",["assign","ffpm","filter-ffpm","carriers"]],["fusioninspector","FusionInspector","FusionInspector checks candidate transcripts",[]]];
    for (const [id,label,scope,ops] of labels) {
      const family = data.tools.find(x=>x.id===id);
      assert.deepEqual(family.papers,["P227"]);
      assert.equal(family.implementation_status,"upstream-adapter-validated");
      assert.deepEqual(family.native_commands,ops.map(op=>"star-fusion "+op));
      assert.deepEqual(family.upstream_commands,["star-fusion original"]);
      if (id==="fusioninspector") {
        assert.deepEqual(family.validated_upstream_modes,["--inspector validate","--inspector inspect"]);
        assert.equal(family.bundled_upstream_version,"2.6.0");
        assert.equal(family.study_version,"unreported");
      }
      const row=page.locator("#P227").locator("xpath=.//tbody/tr[td[1]/text()[1]='"+label+"']");
      assert.equal(await row.count(),1,label+" paper role");
      assert.equal(await row.locator("summary").filter({hasText:/^Evidence locator$/}).count(),1,label+" evidence locator");
      assert.ok((await row.locator("details").first().textContent()).includes("67ac42e3b163178c904ebec1792847be6ed81e6f01603f41001234c8427d1133"));
    }
    await page.locator("#tools-tab").click();
    for (const [id,label,scope] of labels) {
      await page.locator("#query").fill(scope);
      await page.locator("#coverage").selectOption("upstream-adapter-validated");
      assert.equal(await page.locator("#results article").count(),1);
      assert.ok((await page.locator("#results h2").innerText()).startsWith(label));
      await page.locator("#coverage").selectOption("missing");
      assert.equal(await page.locator("#results article").count(),0);
    }
    await page.locator("#query").fill("CIRIquant");
    assert.ok((await page.locator("#results h2").allTextContents()).some(x=>x.startsWith("CIRIquant")));
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(site(name));
      const notice=page.locator("#star-fusion-notice"), text=await notice.innerText();
      assert.equal(await page.locator('[id$="-notice"]').filter({hasText:"validated families"}).first().getAttribute("id"),"star-fusion-notice");
      assert.ok((await notice.locator("p").first().innerText()).includes("379 validated families (132 native, 247 upstream)"));
      for (const marker of ["379 validated families","132 native","247 upstream","3,011 of 3,011","186 missing labels",
                            "P227","15 of the 16","40 and 42 of 53","13,128","2,326","FusionInspector 2.6.0","--inspector validate","--inspector inspect","Trinity","igv-reports 1.0.2","actual library fragment count","four experimental breast libraries","assembly","SKIP3","FAIL2"])
        assert.ok(text.includes(marker),name+" missing "+marker);
      assert.ok((await notice.getByRole("link",{name:"Command and study roles"}).getAttribute("href")).endsWith("literature/star-fusion/README.md"));
      assert.ok((await notice.getByRole("link",{name:"Experimentally validated fusions and DNA evidence"}).getAttribute("href")).endsWith("star-fusion/REVIEW-PUBLISHED.json"));
      const body=await page.locator("body").textContent();
      assert.ok(!body.includes("Three remain pending: Image Studio/Lite (six papers), metilene"));
      assert.ok(!body.includes("BWA-meth for bisulfite data remains pending."));
    }
    assert.deepEqual(errors,[]);
    console.log("PASS. P227 evidence for both roles, four native commands and upstream discovery and validation, all three embedded catalogs, actions, current filters and both offline pages.");
  } finally {await context.close();}
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog_browser.cjs CHROMIUM ROOT EMPTY_PROFILE_DIRECTORY");
check(...process.argv.slice(2)).catch(error=>{console.error(error);process.exitCode=1;});
