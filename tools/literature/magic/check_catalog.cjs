// Verify the paper, tool and warnings views from local files with all network requests blocked.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const {pathToFileURL} = require("node:url");
const {chromium} = require("playwright");

const DOCS = "docs/literature/magic/";
const STATUS = "native-subset-validated";
const PARAGRAPH = "fdf34b81ceb66604bbc42478f2d06eb90c29805d1215bf9ec6862d0afe7f7af9";
const NATIVE = ["magic impute","magic violin"];
const UPSTREAM = ["magic impute-original"];

function auditAttribution(text) {
  for (const pattern of [/magic/i, /3[.]0[.]0/, /violin/i]) {
    assert.match(text, pattern);
  }
}

async function run(executablePath, root, profile) {
  const read = async p => JSON.parse(await fs.readFile(path.join(root,p),"utf8"));
  const [scope, providers, ledger] = await Promise.all([
    read(DOCS+"CATALOG-SCOPE.json"), read(DOCS+"REGISTRY.json"),
    read("tools/literature/reviewed-uses.json")]);
  assert.deepEqual(scope.applied_papers, ["P062"]);
  assert.deepEqual(scope.applied_labels, ["magic"]);
  assert.deepEqual([scope.qualified_family_credit, scope.new_native_family_credit, scope.new_upstream_family_credit], [1,1,0]);
  assert.deepEqual(scope.native_commands, NATIVE);
  assert.deepEqual(scope.upstream_commands, UPSTREAM);
  assert.equal(providers.length, 643);
  assert.equal(providers.find(x=>x.id==="magic").current_coverage, STATUS);
  const context = await chromium.launchPersistentContext(profile,{executablePath,headless:true});
  try {
    await context.route(/^https?:/,route=>route.abort());
    const page = await context.newPage();
    const errors=[];
    page.on("pageerror",e=>errors.push(e.message));
    const url=name=>pathToFileURL(path.join(root,"site",name)).href;
    await page.goto(url("literature-review.html"));
    const embedded=JSON.parse(await page.locator("#review-data").textContent());
    for (const [id,file] of Object.entries({papers:"papers",tools:"tool-inventory",summary:"summary"})) {
      assert.deepEqual(embedded[id],await read("docs/literature/omics-2023-2026/"+file+".json"));
    }
    const {papers,tools,summary}=embedded;
    assert.equal(await page.locator("#results article").count(),250);
    assert.equal(papers.length,250);
    assert.equal(tools.length,602);
    assert.equal(papers.flatMap(p=>p.tools).length,3078);
    assert.equal(ledger.reviews.length,3078);
    const counts=summary.integration_family_counts;
    assert.deepEqual([counts.scoped,counts.native,counts.upstream,summary.implementation_status_counts.missing],[426,175,251,153]);
    assert.equal(summary.current_effective_registry,DOCS+"REGISTRY.json");
    const paper=papers.find(p=>p.paper_id==="P062");
    assert.equal(paper.pmcid,"PMC13668712");
    assert.equal(paper.doi,"10.1038/s41586-026-10964-z");
    const uses=paper.tools.filter(x=>x.tool_id==="magic");
    const reviews=ledger.reviews.filter(x=>x.tool_id==="magic");
    assert.equal(uses.length,1);
    assert.equal(reviews.length,1);
    assert.equal(reviews[0].pmcid,paper.pmcid);
    assert.equal(uses[0].evidence_paragraph_index,43);
    assert.equal(uses[0].evidence_section,"Methods / snRNA-seq analysis");
    for (const record of [uses[0],reviews[0]]) {
      assert.equal(record.evidence_paragraph_sha256,PARAGRAPH);
      assert.equal(record.version_reported,"3.0.0");
      assert.equal(record.version_evidence.paragraph,41);
      auditAttribution(record.use_summary);
    }
    assert.equal(uses[0].version_reported_near_name,null);
    assert.equal(uses[0].use_summary,reviews[0].use_summary);
    const rows=selector=>page.locator(selector).evaluateAll(rs=>rs.filter(r=>
      r.cells[0]?.firstChild?.textContent.trim()==="MAGIC").map(r=>r.innerText));
    const paperRows=page.locator("#P062 tbody tr");
    const matches=await paperRows.evaluateAll(rs=>rs.flatMap((r,i)=>
      r.cells[0]?.firstChild?.textContent.trim()==="MAGIC" ? [i] : []));
    assert.equal(matches.length,1);
    const studyRow=paperRows.nth(matches[0]);
    const evidence=studyRow.locator("details").first();
    if (await evidence.getAttribute("open")===null) await evidence.locator("summary").click();
    const rendered = await rows("#P062 tbody tr");
    assert.equal(rendered.length,1);
    assert.ok(rendered[0].includes(PARAGRAPH));
    auditAttribution(rendered[0]);
    assert.equal((await rows("#results tbody tr")).length,1);

    const tool=tools.find(t=>t.id==="magic");
    assert.deepEqual(tool.papers,["P062"]);
    assert.deepEqual(tool.public_commands,[...NATIVE,...UPSTREAM]);
    assert.deepEqual(tool.native_commands,NATIVE);
    assert.deepEqual(tool.upstream_commands,UPSTREAM);
    assert.equal(tool.implementation_status,STATUS);
    assert.equal(tool.current_qualification,DOCS+"CATALOG-SCOPE.json");
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("MAGIC");
    for (const [coverage,expected] of [[STATUS,true],["missing",false]]) {
      await page.locator("#coverage").selectOption(coverage);
      const headings=await page.locator("#results h2").evaluateAll(ns=>ns.map(h=>h.firstChild?.textContent.trim()));
      assert.equal(headings.includes("MAGIC"),expected);
    }
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(url(name));
      const notice=page.locator("#magic-notice");
      assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"),"magic-notice");
      const visible=await notice.innerText();
      assert.match(visible,/250 papers/);
      assert.match(visible,/602 named tools/);
      assert.match(visible,/426 validated families/);
      assert.match(visible,/175 native, 251 upstream/);
      assert.match(visible,/3,078 reviewed observations/);
      assert.match(visible,/0 pending/);
      assert.match(visible,/153 missing labels/);
      assert.match(visible,/P062/);
      auditAttribution(visible);
      for (const word of ["SKIP3","FAIL2","WARNINGS.md"]) assert.ok(visible.includes(word),name+" lacks "+word);
      assert.match(visible,/install the pinned original runtime/i);
      const links=await notice.getByRole("link").evaluateAll(ls=>ls.map(a=>a.href));
      assert.ok(links.includes("https://github.com/robbyjo/OmicsMatic/blob/main/docs/literature/magic/PAPERS.md"));
    }
    assert.deepEqual(errors,[]);
    console.log("Verified P062 attribution, three public commands, actionable warnings, census 426/175/251/153, and both offline catalog views.");
  } finally {
    await context.close();
  }
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog.cjs CHROMIUM ROOT PROFILE");
run(...process.argv.slice(2)).catch(e=>{console.error(e);process.exitCode=1;});
