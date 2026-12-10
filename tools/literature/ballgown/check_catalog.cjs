// Verify the paper, tool and warnings views from local files with all network requests blocked.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const {pathToFileURL} = require("node:url");
const {chromium} = require("playwright");

const DOCS = "docs/literature/ballgown/";
const STATUS = "native-subset-validated";
const PARAGRAPH = "4c5b5a51658efb96cabd0943ccfec2ce8e97b73de281161bc3befafcfa197df1";
const NATIVE = ["ballgown expression"];
const UPSTREAM = ["ballgown expression-original", "ballgown stattest-original"];

function auditAttribution(text) {
  for (const pattern of [/HISAT2/i, /StringTie/i, /Ballgown/i, /GRCh38/i,
                         /read counts? to Salmon/i, /differential expression to edgeR/i]) {
    assert.match(text, pattern);
  }
}

async function run(executablePath, root, profile) {
  const read = async p => JSON.parse(await fs.readFile(path.join(root,p),"utf8"));
  const [scope, providers, ledger, roles] = await Promise.all([
    read(DOCS+"CATALOG-SCOPE.json"), read(DOCS+"REGISTRY.json"),
    read("tools/literature/reviewed-uses.json"), read(DOCS+"STUDY-SOURCE-ROLES.json")]);
  assert.deepEqual(scope.applied_papers, ["P223"]);
  assert.deepEqual(scope.applied_labels, ["ballgown"]);
  assert.deepEqual([scope.qualified_family_credit, scope.new_native_family_credit, scope.new_upstream_family_credit], [1,1,0]);
  assert.deepEqual(scope.native_commands, NATIVE);
  assert.deepEqual(scope.upstream_commands, UPSTREAM);
  assert.equal(providers.length, 642);
  assert.equal(providers.find(x=>x.id==="ballgown").current_coverage, STATUS);
  assert.equal(roles.frozen_papers, 250);
  assert.equal(roles.direct_uses, 1);
  assert.equal(roles.papers.P223.primary.sha256, PARAGRAPH);
  assert.equal(roles.citation_only.P102.locator, "Reference CR73");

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
    assert.equal(tools.length,601);
    assert.equal(papers.flatMap(p=>p.tools).length,3077);
    assert.equal(ledger.reviews.length,3077);
    const counts=summary.integration_family_counts;
    assert.deepEqual([counts.scoped,counts.native,counts.upstream,summary.implementation_status_counts.missing],[422,171,251,156]);
    assert.equal(summary.current_effective_registry,DOCS+"REGISTRY.json");
    const paper=papers.find(p=>p.paper_id==="P223");
    assert.equal(paper.pmcid,"PMC11339655");
    assert.equal(paper.doi,"10.1016/j.ajhg.2024.06.018");
    const uses=paper.tools.filter(x=>x.tool_id==="ballgown");
    const reviews=ledger.reviews.filter(x=>x.tool_id==="ballgown");
    assert.equal(uses.length,1);
    assert.equal(reviews.length,1);
    assert.equal(reviews[0].pmcid,paper.pmcid);
    for (const record of [uses[0],reviews[0]]) {
      assert.equal(record.evidence_paragraph_index,10);
      assert.equal(record.evidence_section,"Subjects, material, and methods / Short-read RNA-seq");
      assert.equal(record.evidence_paragraph_sha256,PARAGRAPH);
      auditAttribution(record.use_summary);
    }
    assert.equal(uses[0].version_reported_near_name,null);
    assert.equal(uses[0].use_summary,reviews[0].use_summary);
    const rows=selector=>page.locator(selector).evaluateAll(rs=>rs.filter(r=>
      r.cells[0]?.firstChild?.textContent.trim()==="Ballgown").map(r=>r.innerText));
    const paperRows=page.locator("#P223 tbody tr");
    const matches=await paperRows.evaluateAll(rs=>rs.flatMap((r,i)=>
      r.cells[0]?.firstChild?.textContent.trim()==="Ballgown" ? [i] : []));
    assert.equal(matches.length,1);
    const studyRow=paperRows.nth(matches[0]);
    const evidence=studyRow.locator("details").first();
    if (await evidence.getAttribute("open")===null) await evidence.locator("summary").click();
    const rendered = await rows("#P223 tbody tr");
    assert.equal(rendered.length,1);
    assert.ok(rendered[0].includes(PARAGRAPH));
    auditAttribution(rendered[0]);
    assert.deepEqual(await rows("#P102 tbody tr"),[]);

    const tool=tools.find(t=>t.id==="ballgown");
    assert.deepEqual(tool.papers,["P223"]);
    assert.deepEqual(tool.public_commands,[...NATIVE,...UPSTREAM]);
    assert.deepEqual(tool.native_commands,NATIVE);
    assert.deepEqual(tool.upstream_commands,UPSTREAM);
    assert.equal(tool.implementation_status,STATUS);
    assert.equal(tool.current_qualification,DOCS+"CATALOG-SCOPE.json");
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("Ballgown");
    for (const [coverage,expected] of [[STATUS,true],["missing",false]]) {
      await page.locator("#coverage").selectOption(coverage);
      const headings=await page.locator("#results h2").evaluateAll(ns=>ns.map(h=>h.firstChild?.textContent.trim()));
      assert.equal(headings.includes("Ballgown"),expected);
    }
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(url(name));
      const notice=page.locator("#ballgown-notice");
      assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"),"ballgown-notice");
      const visible=await notice.innerText();
      assert.match(visible,/250 papers/);
      assert.match(visible,/601 named tools/);
      assert.match(visible,/422 validated families/);
      assert.match(visible,/171 native, 251 upstream/);
      assert.match(visible,/3,077 reviewed observations/);
      assert.match(visible,/0 pending/);
      assert.match(visible,/156 missing labels/);
      assert.match(visible,/P223/);
      auditAttribution(visible);
      for (const word of ["SKIP3","FAIL2","WARNINGS.md"]) assert.ok(visible.includes(word),name+" lacks "+word);
      assert.match(visible,/install Ballgown/i);
      const links=await notice.getByRole("link").evaluateAll(ls=>ls.map(a=>a.href));
      assert.ok(links.includes("https://github.com/robbyjo/OmicsMatic/blob/main/docs/literature/ballgown/PAPERS.md"));
    }
    assert.deepEqual(errors,[]);
    console.log("Verified P223 attribution, three public commands, actionable warnings, census 422/171/251/156, and both offline catalog views.");
  } finally {
    await context.close();
  }
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog.cjs CHROMIUM ROOT PROFILE");
run(...process.argv.slice(2)).catch(e=>{console.error(e);process.exitCode=1;});
