// Verify the offline paper, tool, warnings and family count after an independently qualified kernelshap admission.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const {pathToFileURL} = require("node:url");
const {chromium} = require("playwright");

async function check(executablePath, root, profile) {
  const json = async file => JSON.parse(await fs.readFile(path.join(root,file),"utf8"));
  const base = "docs/literature/kernelshap/";
  const [scope, providers, ledger, roles, notebook] = await Promise.all([
    json(base+"CATALOG-SCOPE.json"), json(base+"REGISTRY.json"),
    json("tools/literature/reviewed-uses.json"), json(base+"STUDY-SOURCE-ROLES.json"), json(base+"STUDY-SOURCE.json")
  ]);
  assert.equal(scope.status,"PASS");
  assert.equal(scope.qualified_family_credit,1);
  assert.equal(scope.new_native_family_credit,1);
  assert.equal(scope.new_upstream_family_credit,0);
  assert.equal(scope.historical_all_of_us_rerun,false);
  assert.equal(scope.notebook_reported_version,"0.9.1");
  assert.deepEqual(scope.applied_papers,["P191"]);
  assert.equal(roles.frozen_papers,250);
  assert.equal(roles.direct_uses,1);
  assert.equal(roles.papers.P191.primary.paragraph,20);
  assert.equal(notebook.session.kernelshap,scope.notebook_reported_version);
  assert.equal(notebook.session.R,"4.5.0");
  assert.equal(notebook.link,"log odds");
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
    assert.equal(data.summary.integration_family_counts.scoped,418);
    assert.equal(data.summary.integration_family_counts.native,168);
    assert.equal(data.summary.integration_family_counts.upstream,250);
    assert.equal(data.summary.implementation_status_counts.missing,160);
    assert.equal(data.summary.current_effective_registry,base+"REGISTRY.json");
    const tool=data.tools.find(t=>t.id==="kernelshap");
    const provider=providers.find(t=>t.id==="kernelshap");
    assert.deepEqual(tool.papers,["P191"]);
    assert.equal(tool.implementation_status,"native-subset-validated");
    assert.equal(provider.current_coverage,tool.implementation_status);
    assert.deepEqual(tool.native_commands,["kernelshap explain","kernelshap summarize"]);
    assert.deepEqual(tool.upstream_commands,["kernelshap explain-original"]);
    assert.deepEqual(tool.public_commands,[...tool.native_commands,...tool.upstream_commands]);
    const paper=data.papers.find(p=>p.paper_id==="P191");
    const use=paper.tools.find(u=>u.tool_id===tool.id);
    const review=ledger.reviews.find(r=>r.pmcid===paper.pmcid && r.tool_id===tool.id);
    const hash="5236e4f599b8363313a88fa49600564c28f6541b4f697b946ecd92a5945c74f0";
    assert.ok(use.supporting_evidence.some(e=>e.paragraph_index===30 && e.paragraph_sha256==="6efcf0cadc385a83d6b2d5d84e5a05ec28b821afa47c324861c14c0d059effea"));
    assert.equal(review.use_summary,use.use_summary);
    assert.equal(review.implementation_scope_note,use.implementation_scope_note);
    assert.ok(use.use_summary.includes("log odds at lambda.min"));
    assert.equal(use.superseded_paper_role.source_role_qualification.native_component_available,false);
    assert.equal(use.source_role_qualification.native_component_available,true);
    assert.deepEqual(tool.paper_role_qualification.P191,use.source_role_qualification);
    assert.equal(use.evidence_paragraph_sha256,hash);
    assert.equal(use.evidence_paragraph_index,20);
    assert.equal(use.version_reported_near_name,null);
    assert.equal(review.evidence_paragraph_sha256,hash);
    assert.equal(use.evidence_section,"Methods / Risk prediction / Shapley Additive Explanations values");
    assert.equal(use.source_role_qualification.historical_all_of_us_rerun,false);
    const row=await page.locator("#P191 tbody tr").evaluateAll(rs=>rs.filter(r=>
      r.cells[0]?.firstChild?.textContent.trim()==="kernelshap").map(r=>r.cells[1].textContent));
    assert.equal(row.length,1);
    assert.ok(row[0].includes(hash));
    assert.ok((await page.locator("#P191").getByRole("link",{name:"Primary full text"}).getAttribute("href")).includes(paper.pmcid));
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("kernelshap");
    for (const [status,present] of [["native-subset-validated",true],["missing",false]]) {
      await page.locator("#coverage").selectOption(status);
      const names=await page.locator("#results h2").evaluateAll(nodes=>nodes.map(h=>h.firstChild?.textContent.trim()));
      assert.equal(names.includes("kernelshap"),present);
    }
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(url(name));
      const notice=page.locator("#kernelshap-notice");
      assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"),"kernelshap-notice");
      const description=await notice.innerText();
      for (const phrase of ["418 validated families","168 native, 250 upstream","160 missing labels","P191","log odds","Table S4","954 coefficient rows","All of Us","training background","SKIP3","FAIL2"]) {
        assert.ok(description.includes(phrase),name+" lacks "+phrase);
      }
      const href="https://github.com/robbyjo/OmicsMatic/blob/main/"+tool.current_documentation;
      assert.ok((await notice.getByRole("link").evaluateAll(ls=>ls.map(a=>a.href))).includes(href));
    }
    assert.deepEqual(errors,[]);
    console.log("Verified the P191 notebook edition, model scale, grouped explanations, source controls and warnings in both offline catalog views.");
  } finally {await context.close();}
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog.cjs CHROMIUM ROOT PROFILE");
check(...process.argv.slice(2)).catch(e=>{console.error(e);process.exitCode=1;});
