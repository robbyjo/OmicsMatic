const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright");

async function check(executablePath, root, profile, extended) {
  const browser = await chromium.launchPersistentContext(profile, {executablePath, headless: true});
  try {
    const page = await browser.newPage();
    const errors = [];
    page.on("pageerror", e => errors.push(e.message));
    await browser.route(/^https?:/, route => route.abort());
    const url = name => pathToFileURL(path.resolve(root, "site", name)).href;
    await page.goto(url("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, name] of Object.entries({papers:"papers.json",tools:"tool-inventory.json",summary:"summary.json"})) {
      assert.deepEqual(data[key],JSON.parse(await fs.readFile(path.resolve(root,"docs/literature/omics-2023-2026",name),"utf8")));
    }
    assert.equal(await page.locator("#results article").count(),250);
    const roles = {finestructure:["fineSTRUCTURE",3,3], chromopainter:["ChromoPainter",0,1], chromocombine:["ChromoCombine",1,1]};
    for (const [id,[name,native,original]] of Object.entries(roles)) {
      const record=data.tools.find(r=>r.id===id);
      assert.deepEqual(record.papers,["P041","P180"]);
      assert.equal(record.native_commands.length,native);
      assert.equal(record.upstream_commands.length,original);
      const selector="xpath=.//tbody/tr[td[1]/text()[1]='"+name+"']";
      assert.deepEqual(await page.locator("#results").locator(selector).evaluateAll(rows=>rows.map(r=>r.closest("article").id)),["P041","P180"]);
      for (const pid of record.papers) {
        const use=data.papers.find(p=>p.paper_id===pid).tools.find(t=>t.tool_id===id);
        const row=page.locator("#"+pid).locator(selector);
        const locator=row.locator("summary").filter({hasText:/^Evidence locator$/});
        assert.equal(await locator.count(),1);
        await locator.click();
        const text=await row.textContent();
        if (id!=="finestructure" && pid==="P041") {
          assert.equal(use.evidence_pdf.page_number,12);
          assert.ok(use.evidence_locator.endsWith("#page=12"));
          assert.ok(text.includes(use.evidence_pdf.source_identity.sha256));
        } else {
          assert.ok(text.includes("paragraph "+use.evidence_paragraph_index));
          assert.ok(text.includes(use.evidence_paragraph_sha256));
        }
      }
    }
    assert.equal(data.tools.find(r=>r.id==="shapeit").paper_count,10);
    await page.locator("#tools-tab").click();
    for (const [id,needle,status] of [["finestructure","posterior co-assignment, relative copying","native-subset-validated"],
           ["chromopainter","phased diploid haplotypes","upstream-adapter-validated"],["chromocombine","correction factor for clustering","native-subset-validated"]]) {
      await page.locator("#query").fill(needle);await page.locator("#coverage").selectOption(status);
      assert.equal(await page.locator("#results article").count(),1);
      assert.ok((await page.locator("#results h2").innerText()).startsWith(roles[id][0]));
      await page.locator("#coverage").selectOption("missing");
      assert.equal(await page.locator("#results article").count(),0);
    }
    for (const file of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(url(file));
      const notice=page.locator("#finestructure-notice");const text=await notice.innerText();
      for (const value of ["337 validated families","102 native","235 upstream","221 missing labels","2,990 of 2,990",
            "P041","P180","36 Armenians","ChromoPainter","ChromoCombine","SKIP3","FAIL2"]) assert.ok(text.includes(value),file+" missing "+value);
      if (extended) {
        for (const value of ["four autosomes", "0.0.2 clustering", "Sasun samples", "4.1.1"]) {
          assert.ok(text.includes(value), file+" missing "+value);
        }
        assert.ok(!text.includes("in progress"));
      }
      assert.ok((await notice.getByRole("link").getAttribute("href")).endsWith("literature/finestructure/README.md"));
    }
    assert.deepEqual(errors,[]);
    console.log("PASS. Two offline catalog pages, three family routes, six paper source locators, status and query filters, counts and required actions.");
  } finally {await browser.close();}
}

if (![5,6].includes(process.argv.length) || (process.argv[5] && process.argv[5] !== "--extended")) {
  throw new Error("Pass CHROMIUM ROOT PROFILE_DIRECTORY [--extended]");
}
check(...process.argv.slice(2)).catch(e=>{console.error(e);process.exitCode=1;});
