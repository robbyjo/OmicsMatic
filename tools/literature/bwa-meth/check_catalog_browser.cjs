// Verify the two offline product pages and the expanded primary-paper role census.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright");

async function check(executablePath, root, profile) {
  const context = await chromium.launchPersistentContext(profile, {executablePath, headless: true});
  try {
    await context.route(/^https?:/, route => route.abort());
    const page = await context.newPage();
    const errors = [];
    page.on("pageerror", error => errors.push(error.message));
    const site = name => pathToFileURL(path.resolve(root, "site", name)).href;
    await page.goto(site("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, name] of Object.entries({papers:"papers.json", tools:"tool-inventory.json", summary:"summary.json"})) {
      assert.deepEqual(data[key], JSON.parse(await fs.readFile(path.resolve(root, "docs/literature/omics-2023-2026", name), "utf8")));
    }
    assert.equal(await page.locator("#results article").count(), 250);
    const family = data.tools.find(t => t.id === "bwa-meth");
    assert.deepEqual(family.papers, ["P174"]);
    assert.equal(family.implementation_status, "upstream-adapter-validated");
    assert.deepEqual(family.upstream_commands, ["bwa-meth index","bwa-meth align"]);
    const paper = page.locator("#P174");
    for (const software of ["BWA-meth","MutPred2","VEST4","BayesDel","Image Studio","MethylDackel","metilene","seaborn"]) {
      const row = paper.locator("xpath=.//tbody/tr[td[1]/text()[1]='" + software + "']");
      assert.equal(await row.count(), 1, "P174 row " + software);
      const locator = row.locator("summary").filter({hasText:/^Evidence locator$/});
      assert.equal(await locator.count(), 1, "Source locator " + software);
    }
    assert.equal(await page.locator("#results").locator("xpath=.//tbody/tr[td[1]/text()[1]='seaborn']").count(), 6);
    assert.equal(await page.locator("#results").locator("xpath=.//tbody/tr[td[1]/text()[1]='Image Studio']").count(), 6);
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("BWA-meth aligns bisulfite");
    await page.locator("#coverage").selectOption("upstream-adapter-validated");
    assert.equal(await page.locator("#results article").count(), 1);
    assert.ok((await page.locator("#results h2").innerText()).startsWith("BWA-meth"));
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await page.locator("#results article").count(), 0);
    await page.locator("#query").fill("MethylDackel");
    assert.ok((await page.locator("#results article h2").allTextContents()).some(x=>x.startsWith("MethylDackel")));
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(site(name));
      const notice = page.locator("#bwa-meth-notice");
      const text = await notice.innerText();
      for (const item of ["357 validated families","121 native","236 upstream","3,009 of 3,009","208 missing labels",
                          "P174","19 reported software uses","Seven newly named tools","MethylDackel","388 real alignments","277 of 50,000","original FASTQ","SKIP3","FAIL2"]) {
        assert.ok(text.includes(item), name+" missing "+item);
      }
      assert.ok((await notice.getByRole("link").getAttribute("href")).endsWith("literature/bwa-meth/README.md"));
      assert.ok(!(await page.locator("body").textContent()).includes("BWA-meth for bisulfite data remains pending."));
    }
    assert.deepEqual(errors, []);
    console.log("PASS. Both offline pages, 250 papers, P174 sources, expanded tool roles, filters and warnings.");
  } finally {
    await context.close();
  }
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog_browser.cjs CHROMIUM ROOT EMPTY_PROFILE_DIRECTORY");
check(...process.argv.slice(2)).catch(error=>{console.error(error);process.exitCode=1;});
