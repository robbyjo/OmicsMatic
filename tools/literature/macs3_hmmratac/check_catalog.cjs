// Exercise both paper observations and the alias/family filters using only local catalog files.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const {pathToFileURL} = require("node:url");
const {chromium} = require("playwright");

async function verify(executablePath, root, profile) {
  const read = async file => JSON.parse(await fs.readFile(path.join(root,file),"utf8"));
  const base = "docs/literature/macs3-hmmratac/";
  const scope = await read(base+"CATALOG-SCOPE.json");
  const roles = await read(base+"STUDY-SOURCE-ROLES.json");
  const reviews = (await read("tools/literature/reviewed-uses.json")).reviews;
  const definitions = await read(base+"REGISTRY.json");
  assert.equal(scope.qualified_family_credit,0);
  assert.equal(scope.family_alias_of,"macs");
  assert.equal(scope.standalone_java_attribution,false);
  assert.deepEqual(scope.study_reconstruction_at_admission,{RPE1:"pending",Jurkat:"pending"});
  assert.equal(scope.authors_exact_peaks_available,false);
  assert.equal(scope.historical_peak_reproduction_verified,false);
  assert.equal(scope.human_results_family_credit,0);
  assert.deepEqual(scope.human_results_followup,{RPE1:base+"STUDY-RESULTS.json",Jurkat:base+"JURKAT-QUALIFICATION.json"});
  assert.equal(roles.named_HMMRATAC_papers,1);
  const context = await chromium.launchPersistentContext(profile,{executablePath,headless:true});
  try {
    await context.route(/^https?:/,route=>route.abort());
    const page = await context.newPage(), errors=[];
    page.on("pageerror",error=>errors.push(error.message));
    const url = file=>pathToFileURL(path.join(root,"site",file)).href;
    await page.goto(url("literature-review.html"));
    const data=JSON.parse(await page.locator("#review-data").textContent());
    for (const [key,file] of Object.entries({papers:"papers",tools:"tool-inventory",summary:"summary"})) {
      assert.deepEqual(data[key],await read("docs/literature/omics-2023-2026/"+file+".json"));
    }
    assert.equal(await page.locator("#results article").count(),250);
    assert.equal(data.tools.length,601);
    assert.equal(data.papers.flatMap(p=>p.tools).length,3077);
    assert.equal(reviews.length,3077);
    assert.equal(data.summary.integration_family_counts.scoped,412);
    assert.equal(data.summary.implementation_status_counts.missing,166);
    assert.equal(data.summary.integration_family_counts.validated_alias_labels_excluded_from_extra_credit,9);
    const family=data.tools.find(t=>t.id==="macs"), alias=data.tools.find(t=>t.id==="hmmratac");
    assert.equal(family.papers.length,32);
    assert.deepEqual(family.native_commands,["track-peaks","macs3 filterdup","macs3 hmmratac-decode"]);
    assert.deepEqual(family.upstream_commands,["macs3 hmmratac"]);
    assert.deepEqual(alias.public_commands,["macs3 hmmratac","macs3 hmmratac-decode"]);
    assert.deepEqual(alias.papers,["P023"]);
    assert.equal(alias.family_alias_of,"macs");
    assert.equal(alias.new_scoped_integration_credit,0);
    for (const t of [family,alias]) {
      assert.equal(t.implementation_status,definitions.find(r=>r.id===t.id).current_coverage);
      const paper=data.papers.find(p=>p.paper_id==="P023");
      const use=paper.tools.find(u=>u.tool_id===t.id);
      const rev=reviews.find(r=>r.pmcid===paper.pmcid && r.tool_id===t.id);
      assert.equal(use.evidence_paragraph_sha256,roles.papers.P023.primary.sha256);
      assert.equal(use.evidence_paragraph_sha256,rev.evidence_paragraph_sha256);
      assert.equal(use.source_role_qualification.standalone_java_used,false);
      const row=await page.locator("#P023 tbody tr").evaluateAll((items,label)=>items.filter(r=>
        r.cells[0]?.firstChild?.textContent.trim()===label).map(r=>r.cells[1].textContent),t.name);
      assert.equal(row.length,1);
      assert.ok(row[0].includes(roles.papers.P023.primary.sha256));
      assert.ok((await page.locator("#P023").getByRole("link",{name:"Primary full text"}).getAttribute("href")).includes(paper.pmcid));
      if (t.id==="macs") assert.ok(use.use_summary.includes("MACS2"));
    }
    await page.locator("#tools-tab").click();
    for (const [query,status,visible] of [["HMMRATAC","validated-family-alias",true],["HMMRATAC","missing",false],["MACS","native-subset-validated",true]]) {
      await page.locator("#query").fill(query); await page.locator("#coverage").selectOption(status);
      const names=await page.locator("#results h2").evaluateAll(nodes=>nodes.map(h=>h.firstChild?.textContent.trim()));
      assert.equal(names.includes(query),visible);
    }
    for (const file of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(url(file));
      const notice=page.locator("#macs3-hmmratac-notice");
      assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"),"macs3-hmmratac-notice");
      const text=await notice.innerText();
      for (const word of ["250 papers","601 named tools","412 validated families","3,077 reviewed observations","166 missing labels",
                           "P023","both the RPE1 and Jurkat reconstructions are pending","historical peak reproduction is unverified","3.0.3","track-peaks","callpeak","standalone Java","SKIP3","FAIL2","WARNINGS.md"])
        assert.ok(text.includes(word),file+" "+word);
      const href="https://github.com/robbyjo/OmicsMatic/blob/main/"+family.current_documentation;
      assert.ok((await notice.getByRole("link").evaluateAll(items=>items.map(a=>a.href))).includes(href));
    }
    assert.deepEqual(errors,[]);
    console.log("Verified the MACS family, P023 alias, 31 preserved family roles, public commands, filters and both notice pages.");
  } finally {await context.close();}
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog.cjs CHROMIUM ROOT PROFILE");
verify(...process.argv.slice(2)).catch(error=>{console.error(error);process.exitCode=1;});
