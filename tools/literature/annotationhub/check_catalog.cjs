// Exercise the two offline catalog pages and all three sourced P227 roles.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const {pathToFileURL} = require("node:url");
const {chromium} = require("playwright");

async function check(executablePath,root,profile) {
  const read = async name => JSON.parse(await fs.readFile(path.join(root,name),"utf8"));
  const docs="docs/literature/annotationhub/";
  const [scope,providers,ledger] = await Promise.all([
    read(docs+"CATALOG-SCOPE.json"),read(docs+"REGISTRY.json"),read("tools/literature/reviewed-uses.json")]);
  assert.deepEqual([scope.status,scope.qualified_family_credit,scope.new_native_family_credit,scope.new_upstream_family_credit],
    ["PASS",3,2,1]);
  assert.deepEqual(scope.applied_papers,["P227"]);
  assert.equal(scope.historical_interval_rerun,false);
  assert.equal(providers.length,642);
  const context=await chromium.launchPersistentContext(profile,{executablePath,headless:true});
  try {
    await context.route(/^https?:/,route=>route.abort());
    const page=await context.newPage();
    const errors=[];
    page.on("pageerror",e=>errors.push(e.message));
    const url=file=>pathToFileURL(path.join(root,"site",file)).href;
    await page.goto(url("literature-review.html"));
    const data=JSON.parse(await page.locator("#review-data").textContent());
    for (const [key,file] of Object.entries({papers:"papers",tools:"tool-inventory",summary:"summary"})) {
      assert.deepEqual(data[key],await read("docs/literature/omics-2023-2026/"+file+".json"));
    }
    assert.equal(await page.locator("#results article").count(),250);
    assert.equal(data.tools.length,601);
    assert.equal(data.papers.flatMap(p=>p.tools).length,3077);
    assert.equal(ledger.reviews.length,3077);
    assert.equal(data.summary.integration_family_counts.scoped,421);
    assert.equal(data.summary.integration_family_counts.native,170);
    assert.equal(data.summary.integration_family_counts.upstream,251);
    assert.equal(data.summary.implementation_status_counts.missing,157);
    assert.equal(data.summary.current_effective_registry,docs+"REGISTRY.json");
    const expected={
      annotationhub:["AnnotationHub","2.18.0","native-subset-validated",["annotationhub query","annotationhub tx2gene","annotationhub query-original","annotationhub fetch-original"]],
      biocfilecache:["BiocFileCache","1.10.2","native-subset-validated",["biocfilecache list","biocfilecache resolve"]],
      biocgenerics:["BiocGenerics","0.32.0","upstream-adapter-validated",["biocgenerics sort-original","biocgenerics organism-original"]]
    };
    const p=data.papers.find(p=>p.paper_id==="P227");
    assert.equal(p.pmcid,"PMC11339615");
    const hash="5edcfe8eec5fcb38e5224333f829665c7103e341c89da28087211eba73de5ef8";
    for (const [id,[name,edition,status,commands]] of Object.entries(expected)) {
      const t=data.tools.find(x=>x.id===id);
      assert.deepEqual(t.papers,["P227"]);
      assert.equal(t.implementation_status,status);
      assert.equal(providers.find(x=>x.id===id).current_coverage,status);
      assert.deepEqual(t.public_commands,commands);
      const use=p.tools.find(x=>x.tool_id===id);
      const review=ledger.reviews.find(x=>x.tool_id===id && x.pmcid===p.pmcid);
      assert.equal(use.evidence_paragraph_index,35);
      assert.equal(use.evidence_paragraph_sha256,hash);
      assert.equal(use.version_reported_near_name,edition);
      assert.equal(use.use_summary,review.use_summary);
      assert.equal(use.source_role_qualification.direct_invocation_in_released_script,id==="annotationhub");
      const row=await page.locator("#P227 tbody tr").evaluateAll((rs,name)=>rs.filter(r=>
        r.cells[0]?.firstChild?.textContent.trim()===name).map(r=>r.cells[1].textContent),name);
      assert.equal(row.length,1);
      assert.ok(row[0].includes(hash));
    }
    await page.locator("#tools-tab").click();
    for (const [name,,status] of Object.values(expected)) {
      await page.locator("#query").fill(name);
      for (const [value,present] of [[status,true],["missing",false]]) {
        await page.locator("#coverage").selectOption(value);
        const found=await page.locator("#results h2").evaluateAll(ns=>ns.map(h=>h.firstChild?.textContent.trim()));
        assert.equal(found.includes(name),present);
      }
    }
    for (const name of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(url(name));
      const notice=page.locator("#annotationhub-notice");
      assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"),"annotationhub-notice");
      const description=await notice.innerText();
      for (const claim of ["421 validated families","170 native, 251 upstream","157 missing labels","P227","AH78783",
               "250,641","67,998","4,329,657","INTERVAL","BiocGenerics","SKIP3","FAIL2"])
        assert.ok(description.includes(claim),name+" lacks "+claim);
      assert.ok((await notice.getByRole("link").evaluateAll(ls=>ls.map(a=>a.href))).includes(
        "https://github.com/robbyjo/OmicsMatic/blob/main/docs/literature/annotationhub/PAPERS.md"));
    }
    assert.deepEqual(errors,[]);
    console.log("Verified all three P227 roles, original versions, public commands, counts, source locators and warning links in both offline catalog views.");
  } finally {await context.close();}
}
if (process.argv.length!==5) throw new Error("Usage: node check_catalog.cjs CHROMIUM ROOT PROFILE");
check(...process.argv.slice(2)).catch(e=>{console.error(e);process.exitCode=1;});
