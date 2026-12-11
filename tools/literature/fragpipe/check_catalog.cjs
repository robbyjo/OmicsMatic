// Check both catalog pages and their offline interactive search using the committed data.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const {pathToFileURL} = require("node:url");
const {chromium} = require("playwright");

const base = "docs/literature/fragpipe/";
const papers = {
  P027: ["PMC12779559", 49, "18.0", "37665a75df2e8b9ddc641b1d610fcc57e31dc0f2cc46912098cbeddfa491ccba", "2,041"],
  P133: ["PMC12695660", 29, null, "977b932e4463c915150cdc272809613c2bc2899b16941a8dc9ae62d46e8a0f01", "3,857"]
};

async function run(executablePath, root, profile) {
  const read = async name => JSON.parse(await fs.readFile(path.join(root, name), "utf8"));
  const scope = await read(base + "CATALOG-SCOPE.json");
  const ledger = (await read("tools/literature/reviewed-uses.json")).reviews;
  assert.deepEqual(scope.applied_papers, Object.keys(papers));
  assert.deepEqual(scope.applied_labels, ["fragpipe"]);
  assert.equal(scope.historical_searches_qualified, false);
  assert.deepEqual([scope.qualified_family_credit, scope.new_native_family_credit, scope.new_upstream_family_credit], [1,1,0]);
  const browser = await chromium.launchPersistentContext(profile, {executablePath, headless:true});
  try {
    await browser.route(/^https?:/, route => route.abort());
    const page = await browser.newPage();
    const pageErrors = [];
    page.on("pageerror", error => pageErrors.push(error.message));
    const url = file => pathToFileURL(path.join(root, "site", file)).href;
    await page.goto(url("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key,file] of Object.entries({papers:"papers",tools:"tool-inventory",summary:"summary"}))
      assert.deepEqual(data[key], await read("docs/literature/omics-2023-2026/" + file + ".json"));
    assert.equal(await page.locator("#results article").count(), 250);
    assert.equal(data.tools.length, 602);
    assert.equal(data.papers.flatMap(p => p.tools).length, 3078);
    assert.equal(ledger.length, 3078);
    const census = data.summary.integration_family_counts;
    assert.deepEqual([census.scoped,census.native,census.upstream,data.summary.implementation_status_counts.missing], [431,180,251,148]);
    assert.equal(data.summary.current_effective_registry, base + "REGISTRY.json");
    const tool = data.tools.find(t => t.id === "fragpipe");
    assert.deepEqual(tool.native_commands, ["fragpipe protein-matrix","fragpipe reprint"]);
    assert.deepEqual(tool.upstream_commands, ["fragpipe check-centroid-original","fragpipe run-original","fragpipe dry-run-original"]);
    assert.equal(tool.raw_search_execution, "skipped");
    assert.equal(tool.full_study_workflows_reproduced, false);
    for (const [pid, [pmcid, index, version, digest, count]] of Object.entries(papers)) {
      const study = data.papers.find(p => p.paper_id === pid);
      const use = study.tools.filter(r => r.tool_id === "fragpipe");
      const review = ledger.filter(r => r.pmcid === pmcid && r.tool_id === "fragpipe");
      assert.equal(study.pmcid, pmcid);
      assert.equal(use.length, 1);
      assert.equal(review.length, 1);
      for (const row of [use[0],review[0]]) {
        assert.equal(row.evidence_paragraph_index, index);
        assert.equal(row.version_reported_near_name, version);
        assert.equal(row.evidence_paragraph_sha256, digest);
        assert.ok(row.use_summary.includes(count));
      }
      const rows = page.locator("#" + pid + " tbody tr");
      const matches = await rows.evaluateAll(rs => rs.flatMap((r,i) => r.cells[0]?.firstChild?.textContent.trim() === "FragPipe" ? [i] : []));
      assert.equal(matches.length, 1);
      const row = rows.nth(matches[0]), detail = row.locator("details").first();
      if (await detail.getAttribute("open") === null) await detail.locator("summary").click();
      assert.ok((await row.innerText()).includes(digest));
      assert.ok((await row.innerText()).includes(count));
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("FragPipe");
    for (const [coverage, expected] of [["native-subset-validated",true],["missing",false]]) {
      await page.locator("#coverage").selectOption(coverage);
      const headings = await page.locator("#results h2").evaluateAll(ns => ns.map(h => h.firstChild?.textContent.trim()));
      assert.equal(headings.includes("FragPipe"), expected);
    }
    for (const file of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(url(file));
      assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"), "fragpipe-notice");
      const notice = page.locator("#fragpipe-notice");
      const text = await notice.innerText();
      for (const term of ["431 validated families","180 native, 251 upstream","148 missing labels","115,710",
                          "6,118","5,816","skipped","SKIP3","FAIL2","FASTA","original.log"])
        assert.ok(text.includes(term), "Missing visible notice text: " + term);
      assert.equal(await notice.getByRole("link").getAttribute("href"),
                   "https://github.com/robbyjo/OmicsMatic/blob/main/docs/literature/fragpipe/PAPERS.md");
    }
    assert.deepEqual(pageErrors, []);
    console.log("Verified both FragPipe paper rows, tool filtering, five public commands, the skipped searches and census 431/180/251/148.");
  } finally { await browser.close(); }
}
if (process.argv.length !== 5) throw new Error("Usage: node check_catalog.cjs CHROMIUM ROOT PROFILE");
run(...process.argv.slice(2)).catch(error => { console.error(error); process.exitCode = 1; });
