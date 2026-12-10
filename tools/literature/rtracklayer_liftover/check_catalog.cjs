// Verify the paper, tool and warnings views from local files with all network requests blocked.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const {pathToFileURL} = require("node:url");
const {chromium} = require("playwright");

const DOCS = "docs/literature/rtracklayer-liftover/";
const STATUS = "native-subset-validated";
const PARAGRAPH = "e9fbe85a71da9f6b4e608bbf694d921fbb71fa1c282c794e81a28f80b435a4bc";
const NATIVE = ["liftover-r ranges"];
const UPSTREAM = ["liftover-r ranges-original","liftover-r catalog-original"];

function auditAttribution(text) {
  for (const pattern of [/liftOver/i, /BLUEPRINT/i, /hg19/i, /hg38/i]) {
    assert.match(text, pattern);
  }
}

async function run(executablePath, root, profile) {
  const read = async p => JSON.parse(await fs.readFile(path.join(root,p),"utf8"));
  const [scope, providers, ledger] = await Promise.all([
    read(DOCS+"CATALOG-SCOPE.json"), read(DOCS+"REGISTRY.json"),
    read("tools/literature/reviewed-uses.json")]);
  assert.deepEqual(scope.applied_papers, ["P201"]);
  assert.deepEqual(scope.applied_labels, ["liftover-r-workflow"]);
  assert.deepEqual([scope.qualified_family_credit, scope.new_native_family_credit, scope.new_upstream_family_credit], [1,1,0]);
  assert.deepEqual(scope.native_commands, NATIVE);
  assert.deepEqual(scope.upstream_commands, UPSTREAM);
  assert.equal(providers.length, 643);
  assert.equal(providers.find(x=>x.id==="liftover-r-workflow").current_coverage, STATUS);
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
    assert.deepEqual([counts.scoped,counts.native,counts.upstream,summary.implementation_status_counts.missing],[429,178,251,150]);
    assert.equal(summary.current_effective_registry,DOCS+"REGISTRY.json");
    const paper=papers.find(p=>p.paper_id==="P201");
    assert.equal(paper.pmcid,"PMC11568790");
    assert.equal(paper.doi,"10.1016/j.ajhg.2024.09.004");
    const uses=paper.tools.filter(x=>x.tool_id==="liftover-r-workflow");
    const reviews=ledger.reviews.filter(x=>x.tool_id==="liftover-r-workflow");
    assert.equal(uses.length,1);
    assert.equal(reviews.length,1);
    assert.equal(reviews[0].pmcid,paper.pmcid);
    assert.equal(uses[0].evidence_paragraph_index,15);
    assert.equal(uses[0].evidence_section,"Subjects, material, and methods / Identifying shared cis-sQTLs and differences in effect sizes");
    for (const record of [uses[0],reviews[0]]) {
      assert.equal(record.evidence_paragraph_sha256,PARAGRAPH);
      auditAttribution(record.use_summary);
    }
    assert.equal(uses[0].version_reported_near_name,"1.26.0");
    assert.equal(uses[0].use_summary,reviews[0].use_summary);
    const rows=selector=>page.locator(selector).evaluateAll(rs=>rs.filter(r=>
      r.cells[0]?.firstChild?.textContent.trim()==="liftOver R workflow (rtracklayer interface)").map(r=>r.innerText));
    const paperRows=page.locator("#P201 tbody tr");
    const matches=await paperRows.evaluateAll(rs=>rs.flatMap((r,i)=>
      r.cells[0]?.firstChild?.textContent.trim()==="liftOver R workflow (rtracklayer interface)" ? [i] : []));
    assert.equal(matches.length,1);
    const studyRow=paperRows.nth(matches[0]);
    const evidence=studyRow.locator("details").first();
    if (await evidence.getAttribute("open")===null) await evidence.locator("summary").click();
    const rendered = await rows("#P201 tbody tr");
    assert.equal(rendered.length,1);
    assert.ok(rendered[0].includes(PARAGRAPH));
    auditAttribution(rendered[0]);
    assert.equal((await rows("#results tbody tr")).length,1);

    const tool=tools.find(t=>t.id==="liftover-r-workflow");
    assert.deepEqual(tool.papers,["P201"]);
    assert.deepEqual(tool.public_commands,[...NATIVE,...UPSTREAM]);
    assert.deepEqual(tool.native_commands,NATIVE);
    assert.deepEqual(tool.upstream_commands,UPSTREAM);
    assert.equal(tool.implementation_status,STATUS);
    assert.equal(tool.current_qualification,DOCS+"CATALOG-SCOPE.json");
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("liftOver R workflow (rtracklayer interface)");
    for (const [coverage,expected] of [[STATUS,true],["missing",false]]) {
      await page.locator("#coverage").selectOption(coverage);
      const headings=await page.locator("#results h2").evaluateAll(ns=>ns.map(h=>h.firstChild?.textContent.trim()));
      assert.equal(headings.includes("liftOver R workflow (rtracklayer interface)"),expected);
    }
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(url(name));
      const notice=page.locator("#liftover-r-notice");
      assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"),"liftover-r-notice");
      const visible=await notice.innerText();
      assert.match(visible,/250 papers/);
      assert.match(visible,/602 named tools/);
      assert.match(visible,/429 validated families/);
      assert.match(visible,/178 native, 251 upstream/);
      assert.match(visible,/3,078 reviewed observations/);
      assert.match(visible,/0 pending/);
      assert.match(visible,/150 missing labels/);
      assert.match(visible,/P201/);
      auditAttribution(visible);
      for (const word of ["SKIP3","FAIL2","WARNINGS.md"]) assert.ok(visible.includes(word),name+" lacks "+word);
      assert.match(visible,/SKIP3 flags an absent R runtime/i);
      assert.match(visible,/FAIL2 includes missing range tables/i);
      assert.match(visible,/restore the named prerequisite or correct the input/i);
      const links=await notice.getByRole("link").evaluateAll(ls=>ls.map(a=>a.href));
      assert.ok(links.includes("https://github.com/robbyjo/OmicsMatic/blob/main/docs/literature/rtracklayer-liftover/PAPERS.md"));
    }
    assert.deepEqual(errors,[]);
    console.log("Verified P201 attribution, three public commands, actionable warnings, census 429/178/251/150, and both offline catalog views.");
  } finally {
    await context.close();
  }
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog.cjs CHROMIUM ROOT PROFILE");
run(...process.argv.slice(2)).catch(e=>{console.error(e);process.exitCode=1;});
