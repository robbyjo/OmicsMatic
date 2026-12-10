// Verify the offline paper, tool, warnings and family count after an independently qualified UCSC bigWigMerge admission.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const {pathToFileURL} = require("node:url");
const {chromium} = require("playwright");

async function check(executablePath, root, profile) {
  const json = async file => JSON.parse(await fs.readFile(path.join(root,file),"utf8"));
  const base = "docs/literature/bigwig-merge/";
  const [scope, providers, roles, ledger] = await Promise.all([
    json(base+"CATALOG-SCOPE.json"), json(base+"REGISTRY.json"), json(base+"STUDY-SOURCE-ROLES.json"),
    json("tools/literature/reviewed-uses.json")
  ]);
  assert.equal(scope.status,"PASS");
  assert.equal(scope.qualified_family_credit,1);
  assert.equal(scope.new_native_family_credit,1);
  assert.equal(scope.new_upstream_family_credit,0);
  assert.equal(scope.historical_track_reproduction_verified,false);
  assert.equal(scope.study_series,"GSE262520");
  assert.equal(scope.paper_reported_version,null);
  assert.ok(scope.study_cases>=2);
  assert.ok(scope.original_successes>0 && scope.original_failures>0);
  assert.equal(roles.frozen_papers,250);
  assert.equal(roles.mentions.length,1);
  assert.deepEqual(scope.applied_papers,["P113"]);
  assert.equal(providers.length,642);
  const context = await chromium.launchPersistentContext(profile,{executablePath,headless:true});
  try {
    await context.route(/^https?:/, route => route.abort());
    const page=await context.newPage();
    const errors=[];
    page.on("pageerror",error => errors.push(error.message));
    const url=file=>pathToFileURL(path.join(root,"site",file)).href;
    await page.goto(url("literature-review.html"));
    const data=JSON.parse(await page.locator("#review-data").textContent());
    for (const [k,f] of Object.entries({papers:"papers",tools:"tool-inventory",summary:"summary"})) {
      assert.deepEqual(data[k],await json("docs/literature/omics-2023-2026/"+f+".json"));
    }
    assert.equal(await page.locator("#results article").count(),250);
    assert.equal(data.tools.length,601);
    assert.equal(data.papers.flatMap(p=>p.tools).length,3077);
    assert.equal(ledger.reviews.length,3077);
    assert.equal(data.summary.integration_family_counts.scoped,414);
    assert.equal(data.summary.integration_family_counts.native,164);
    assert.equal(data.summary.integration_family_counts.upstream,250);
    assert.equal(data.summary.implementation_status_counts.missing,164);
    assert.equal(data.summary.current_effective_registry,base+"REGISTRY.json");
    const tool=data.tools.find(t=>t.id==="ucsc-bigwigmerge");
    const provider=providers.find(t=>t.id==="ucsc-bigwigmerge");
    assert.deepEqual(tool.papers,["P113"]);
    assert.equal(tool.implementation_status,"native-subset-validated");
    assert.equal(provider.current_coverage,tool.implementation_status);
    assert.deepEqual(tool.native_commands,["bigwig-merge"]);
    assert.deepEqual(tool.upstream_commands,[]);
    assert.deepEqual(tool.public_commands,[...tool.native_commands,...tool.upstream_commands]);
    const paper=data.papers.find(p=>p.paper_id==="P113");
    const use=paper.tools.find(u=>u.tool_id===tool.id);
    const review=ledger.reviews.find(r=>r.pmcid===paper.pmcid && r.tool_id===tool.id);
    const hash="1e3964ffb9cc57f6ccc712741db98b758d8af2ae8cfd130cf2f0b9799b5e4dab";
    assert.equal(roles.mentions[0].paragraph_sha256,hash);
    assert.equal(use.evidence_paragraph_sha256,hash);
    assert.equal(use.evidence_paragraph_index,79);
    assert.equal(use.version_reported_near_name,null);
    assert.equal(review.evidence_paragraph_sha256,hash);
    assert.equal(use.evidence_section,"Methods / Processing of EU-seq data");
    assert.equal(use.source_role_qualification.scaling_order_reported,false);
    const row=await page.locator("#P113 tbody tr").evaluateAll(rs=>rs.filter(r=>
      r.cells[0]?.firstChild?.textContent.trim()==="UCSC bigWigMerge").map(r=>r.cells[1].textContent));
    assert.equal(row.length,1);
    assert.ok(row[0].includes(hash));
    assert.ok((await page.locator("#P113").getByRole("link",{name:"Primary full text"}).getAttribute("href")).includes(paper.pmcid));
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("UCSC bigWigMerge");
    for (const [status,present] of [["native-subset-validated",true],["missing",false]]) {
      await page.locator("#coverage").selectOption(status);
      const names=await page.locator("#results h2").evaluateAll(nodes=>nodes.map(h=>h.firstChild?.textContent.trim()));
      assert.equal(names.includes("UCSC bigWigMerge"),present);
    }
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(url(name));
      const notice=page.locator("#bigwig-merge-notice");
      assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"),"bigwig-merge-notice");
      const description=await notice.innerText();
      for (const phrase of ["414 validated families","164 native, 250 upstream","164 missing labels","P113","EU-seq","deepTools","bedGraph","strictly greater than zero","binary BigWig","SKIP3","FAIL2"]) {
        assert.ok(description.includes(phrase),name+" lacks "+phrase);
      }
      const href="https://github.com/robbyjo/OmicsMatic/blob/main/"+tool.current_documentation;
      assert.ok((await notice.getByRole("link").evaluateAll(ls=>ls.map(a=>a.href))).includes(href));
    }
    assert.deepEqual(errors,[]);
    console.log("Verified P113 attribution, UCSC output and scaling boundaries, study scope, single native-family credit and both offline warning notices.");
  } finally {await context.close();}
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog.cjs CHROMIUM ROOT PROFILE");
check(...process.argv.slice(2)).catch(e=>{console.error(e);process.exitCode=1;});
