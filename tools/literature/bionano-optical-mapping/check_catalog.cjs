const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const {pathToFileURL} = require("node:url");
const {chromium} = require("playwright");

async function check(executablePath, root, profile) {
  const read = async p => JSON.parse(await fs.readFile(path.join(root,p),"utf8"));
  const roles = (await read("docs/literature/infercnv/COMPANION-ROLES.json")).roles;
  const ctx = await chromium.launchPersistentContext(profile,{executablePath,headless:true});
  try {
    await ctx.route(/^https?:/,route => route.abort());
    const page = await ctx.newPage(), errors = [];
    page.on("pageerror",error => errors.push(error.message));
    const url = name => pathToFileURL(path.join(root,"site",name)).href;
    await page.goto(url("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key,file] of Object.entries({papers:"papers",tools:"tool-inventory",summary:"summary"}))
      assert.deepEqual(data[key],await read("docs/literature/omics-2023-2026/"+file+".json"));
    assert.equal(await page.locator("#results article").count(),250);
    const c = data.summary.integration_family_counts;
    assert.deepEqual([c.scoped,c.native,c.upstream,data.summary.implementation_status_counts.missing],[436,184,252,143]);
    for (const label of ["bionano-solve","bionano-access"]) {
      const tool = data.tools.find(t=>t.id===label);
      for (const [id,role] of Object.entries(roles[label])) {
        const paper = data.papers.find(p=>p.paper_id===id);
        assert.equal(paper.doi,role.doi);
        const use = paper.tools.find(t=>t.tool_id===label);
        assert.equal(use.version_reported_near_name,role.version_reported);
        const rows = page.locator("#"+id+" tbody tr");
        const hits = await rows.evaluateAll((rs,name)=>rs.flatMap((r,i)=>r.cells[0]?.firstChild?.textContent.trim()===name?[i]:[]),tool.name);
        assert.equal(hits.length,1);
        const row=rows.nth(hits[0]),details=row.locator("details").first();
        if (await details.getAttribute("open")===null) await details.locator("summary").click();
        const content = await row.innerText();
        if (id==="P082") assert.ok(content.includes(role.primary.paragraph_sha256));
        else assert.ok(content.includes("15") && (await row.locator("a").evaluateAll(as=>as.map(a=>a.href))).some(h=>h.includes("mmc1.pdf")));
      }
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("Bionano");
    for (const [coverage,expected] of [["native-subset-validated",true],["missing",false]]) {
      await page.locator("#coverage").selectOption(coverage);
      const names=await page.locator("#results h2").evaluateAll(nodes=>nodes.map(n=>n.firstChild?.textContent.trim()));
      for (const name of ["Bionano Access","Bionano Solve"]) assert.equal(names.includes(name),expected);
    }
    for (const file of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(url(file));
      assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"),"bionano-optical-notice");
      const text = await page.locator("#bionano-optical-notice").innerText();
      for (const term of ["436 validated families","143 missing labels","skipped","SKIP3","FAIL2","original.log"]) assert.ok(text.includes(term),term);
    }
    assert.deepEqual(errors,[]);
    console.log("Verified four Bionano paper rows, both coverage filters and the public warnings.");
  } finally { await ctx.close(); }
}
check(...process.argv.slice(2)).catch(e=>{ console.error(e); process.exitCode=1; });
