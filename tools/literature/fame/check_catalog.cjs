// Verify the offline paper, tool, warnings and family count after an independently qualified FAME admission.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const {pathToFileURL} = require("node:url");
const {chromium} = require("playwright");

async function check(executablePath, root, profile) {
  const json = async file => JSON.parse(await fs.readFile(path.join(root,file),"utf8"));
  const base = "docs/literature/fame/";
  const [scope, providers, roles, ledger] = await Promise.all([
    json(base+"CATALOG-SCOPE.json"), json(base+"REGISTRY.json"), json(base+"STUDY-SOURCE-ROLES.json"),
    json("tools/literature/reviewed-uses.json")
  ]);
  assert.equal(scope.status,"PASS");
  assert.equal(scope.qualified_family_credit,1);
  assert.equal(scope.new_native_family_credit,1);
  assert.equal(scope.new_upstream_family_credit,0);
  assert.equal(scope.historical_ukb_rerun,false);
  assert.equal(scope.paper_reported_commit,"cfdd03f241400ff9dc045370540204013d65fb99");
  assert.ok(scope.study_variant_results>0);
  assert.equal(scope.validated_runtime_versions.length,2);
  assert.equal(roles.frozen_papers,250);
  assert.equal(roles.direct_uses,1);
  assert.deepEqual(scope.applied_papers,["P242"]);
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
    assert.equal(data.summary.integration_family_counts.scoped,417);
    assert.equal(data.summary.integration_family_counts.native,167);
    assert.equal(data.summary.integration_family_counts.upstream,250);
    assert.equal(data.summary.implementation_status_counts.missing,161);
    assert.equal(data.summary.current_effective_registry,base+"REGISTRY.json");
    const tool=data.tools.find(t=>t.id==="fame");
    const provider=providers.find(t=>t.id==="fame");
    assert.deepEqual(tool.papers,["P242"]);
    assert.equal(tool.implementation_status,"native-subset-validated");
    assert.equal(provider.current_coverage,tool.implementation_status);
    assert.deepEqual(tool.native_commands,["fame fit","fame annotations"]);
    assert.deepEqual(tool.upstream_commands,["fame fit-original"]);
    assert.deepEqual(tool.public_commands,[...tool.native_commands,...tool.upstream_commands]);
    const paper=data.papers.find(p=>p.paper_id==="P242");
    const use=paper.tools.find(u=>u.tool_id===tool.id);
    const review=ledger.reviews.find(r=>r.pmcid===paper.pmcid && r.tool_id===tool.id);
    const hash="195ea2dad52727a0bd73f5825f576e1a7352346a52d0bb66c4c3064a54c33021";
    assert.equal(roles.papers.P242.primary.paragraph_sha256,"b42894e05664fc835a6584e0b8927006552bc24e1fe190b8269ef1b3a214c70a");
    assert.ok(roles.papers.P242.mentions.some(row=>row.paragraph_sha256===hash));
    assert.equal(use.evidence_paragraph_sha256,hash);
    assert.equal(use.evidence_paragraph_index,29);
    assert.equal(use.version_reported_near_name,null);
    assert.equal(review.evidence_paragraph_sha256,hash);
    assert.equal(use.evidence_section,"Material and methods / Simulation studies");
    assert.equal(use.source_role_qualification.historical_ukb_rerun,false);
    const row=await page.locator("#P242 tbody tr").evaluateAll(rs=>rs.filter(r=>
      r.cells[0]?.firstChild?.textContent.trim()==="FAME").map(r=>r.cells[1].textContent));
    assert.equal(row.length,1);
    assert.ok(row[0].includes(hash));
    assert.ok((await page.locator("#P242").getByRole("link",{name:"Primary full text"}).getAttribute("href")).includes(paper.pmcid));
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("FAME");
    for (const [status,present] of [["native-subset-validated",true],["missing",false]]) {
      await page.locator("#coverage").selectOption(status);
      const names=await page.locator("#results h2").evaluateAll(nodes=>nodes.map(h=>h.firstChild?.textContent.trim()));
      assert.equal(names.includes("FAME"),present);
    }
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(url(name));
      const notice=page.locator("#fame-notice");
      assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"),"fame-notice");
      const description=await notice.innerText();
      for (const phrase of ["417 validated families","167 native, 250 upstream","161 missing labels","P242","cfdd03f","Table S12","10 finite","UK Biobank","BIM order","SKIP3","FAIL2"]) {
        assert.ok(description.includes(phrase),name+" lacks "+phrase);
      }
      const href="https://github.com/robbyjo/OmicsMatic/blob/main/"+tool.current_documentation;
      assert.ok((await notice.getByRole("link").evaluateAll(ls=>ls.map(a=>a.href))).includes(href));
    }
    assert.deepEqual(errors,[]);
    console.log("Verified P242 attribution, FAME variance components and source-edition provenance, public data and UK Biobank boundaries, single native-family credit and both offline warning notices.");
  } finally {await context.close();}
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog.cjs CHROMIUM ROOT PROFILE");
check(...process.argv.slice(2)).catch(e=>{console.error(e);process.exitCode=1;});
