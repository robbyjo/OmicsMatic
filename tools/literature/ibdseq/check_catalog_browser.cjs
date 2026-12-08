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
    for (const marker of ["**382 tool families**","134 native Java families","248 upstream integrations","183 missing labels","(ibdseq/REGISTRY.json)"]) assert.ok(intro.includes(marker),"handover headline: "+marker);
    await page.goto(site("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, file] of Object.entries({papers:"papers.json",tools:"tool-inventory.json",summary:"summary.json"}))
      assert.deepEqual(data[key],JSON.parse(await fs.readFile(path.resolve(root,"docs/literature/omics-2023-2026",file),"utf8")));
    assert.equal(await page.locator("#results article").count(),250);
    assert.equal(data.papers.flatMap(p => p.tools).length,3011);
    assert.equal(new Set(data.papers.map(p=>p.doi)).size,250);
    const family=data.tools.find(x=>x.id==="ibdseq");
    assert.deepEqual(family.papers,["P078"]);
    assert.equal(family.implementation_status,"native-subset-validated");
    assert.deepEqual(family.native_commands,["ibdseq score","ibdseq prepare-panel"]);
    assert.deepEqual(family.upstream_commands,["ibdseq detect"]);
    const row=page.locator("#P078").locator("xpath=.//tbody/tr[td[1]/text()[1]='IBDseq']");
    assert.equal(await row.count(),1);
    assert.equal(await row.locator("summary").filter({hasText:/^Evidence locator$/}).count(),1);
    assert.ok((await row.locator("details").first().textContent()).includes("c4a21cb4ca4a23fe1f10c328def93321d482ed5148ee552a216390c328f42f8a"));
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("Java computes IBDseq marker LODs");
    await page.locator("#coverage").selectOption("native-subset-validated");
    assert.equal(await page.locator("#results article").count(),1);
    assert.ok((await page.locator("#results h2").innerText()).startsWith("IBDseq"));
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await page.locator("#results article").count(),0);
    await page.locator("#query").fill("READ");
    assert.ok((await page.locator("#results h2").allTextContents()).some(x=>x.startsWith("READ")));
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(site(name));
      const notice=page.locator("#ibdseq-notice"), text=await notice.innerText();
      assert.equal(await page.locator('[id$="-notice"]').filter({hasText:"validated families"}).first().getAttribute("id"),"ibdseq-notice");
      assert.ok((await notice.locator("p").first().innerText()).includes("382 validated families (134 native, 248 upstream)"));
      for (const marker of ["382 validated families","134 native","248 upstream","3,011 of 3,011","183 missing labels",
                            "P078","P041","r1206","22 trios","26 IBD","21 to 31","368 IBD","25 HBD","self-pair","ignores GQ","SKIP3","FAIL2"])
        assert.ok(text.includes(marker),name+" missing "+marker);
      assert.ok((await notice.getByRole("link",{name:"Command and study roles"}).getAttribute("href")).endsWith("literature/ibdseq/README.md"));
    }
    assert.deepEqual(errors,[]);
    console.log("PASS. Verified both offline pages, 250 distinct articles, 3011 uses, 382 validated families, P078 evidence, three IBDseq operations, filtering and warnings.");
  } finally {await context.close();}
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog_browser.cjs CHROMIUM ROOT EMPTY_PROFILE_DIRECTORY");
check(...process.argv.slice(2)).catch(error=>{console.error(error);process.exitCode=1;});
