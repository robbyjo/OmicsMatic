// Verify the public catalog offline with the generated pages and their committed source records.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const {pathToFileURL} = require("node:url");
const {chromium} = require("playwright");

async function check(executablePath, root, profile) {
  const read = async p => JSON.parse(await fs.readFile(path.join(root, p), "utf8"));
  const roles = (await read("docs/literature/harmony-embeddings/SOURCE-ROLES.json")).imaging;
  const ctx = await chromium.launchPersistentContext(profile, {executablePath, headless:true});
  try {
    await ctx.route(/^https?:/, route => route.abort());
    const page = await ctx.newPage();
    const errors = [];
    page.on("pageerror", error => errors.push(error.message));
    const url = n => pathToFileURL(path.join(root,"site",n)).href;
    await page.goto(url("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, file] of Object.entries({papers:"papers", tools:"tool-inventory", summary:"summary"}))
      assert.deepEqual(data[key], await read("docs/literature/omics-2023-2026/"+file+".json"));
    assert.equal(await page.locator("#results article").count(), 250);
    const census = data.summary.integration_family_counts;
    assert.deepEqual([census.scoped,census.native,census.upstream,data.summary.implementation_status_counts.missing],[434,182,252,145]);
    const tool = data.tools.find(t=>t.id==="harmony-imaging");
    assert.deepEqual(tool.public_commands,["harmony-imaging measure","harmony-imaging export"]);
    for (const [id, role] of Object.entries(roles)) {
      const study = data.papers.find(p=>p.paper_id===id);
      assert.equal(study.doi,role.doi);
      assert.equal(study.tools.find(t=>t.tool_id==="harmony-imaging").reviewed_imaging_edition,role.edition);
      const rows = page.locator("#"+id+" tbody tr");
      const hits = await rows.evaluateAll(rs=>rs.flatMap((r,i)=>r.cells[0]?.firstChild?.textContent.trim()==="Revvity Harmony"?[i]:[]));
      assert.equal(hits.length,1);
      const row=rows.nth(hits[0]), details=row.locator("details").first();
      if (await details.getAttribute("open")===null) await details.locator("summary").click();
      assert.ok((await row.innerText()).includes(role.primary.paragraph_sha256));
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("Revvity Harmony");
    for (const [coverage,visible] of [["native-subset-validated",true],["missing",false]]) {
      await page.locator("#coverage").selectOption(coverage);
      const names=await page.locator("#results h2").evaluateAll(ns=>ns.map(n=>n.firstChild?.textContent.trim()));
      assert.equal(names.includes("Revvity Harmony"),visible);
    }
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(url(name));
      const notice=page.locator("#harmony-imaging-notice");
      assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"),"harmony-imaging-notice");
      const text=await notice.innerText();
      for (const term of ["434 validated families","145 missing labels","skipped","SKIP3","FAIL2","WARNINGS.md"])
        assert.ok(text.includes(term),"Missing notice text: "+term);
    }
    assert.deepEqual(errors,[]);
    console.log("Verified three Revvity Harmony paper rows, coverage filters, both public notices and catalog counts.");
  } finally { await ctx.close(); }
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog.cjs CHROMIUM ROOT PROFILE");
check(...process.argv.slice(2)).catch(error=>{ console.error(error); process.exitCode=1; });
