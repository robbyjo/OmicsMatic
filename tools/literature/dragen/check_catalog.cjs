// Check both catalog pages and their offline interactive search using the committed data.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const {pathToFileURL} = require("node:url");
const {chromium} = require("playwright");

const base = "docs/literature/dragen/";
const papers = {
  "P029": [
    "PMC7618714",
    57,
    null,
    "6527f1221c6fd9e67102fe96e4da938dd9c02b027bdbf3beb309a1f0b9ec5c43",
    "R64-1-1"
  ],
  "P073": [
    "PMC11631754",
    35,
    "3.8.4",
    "6c5a15c7768c481e5a275ef4be3b2c912c16b389c4b9382f102a505518cdc8db",
    "pooled 10x"
  ],
  "P208": [
    "PMC12808955",
    7,
    "3.7.5",
    "6103659f4f118272e1a91bacd3e2eacefb927d77d4357388dbb1d532644fd26f",
    "1,101"
  ],
  "P222": [
    "PMC12510259",
    7,
    "3.7.5",
    "fbde1bc0391ca79a0cfc15852fe25be0e2a3667b6b3e321e5ff6b60c54f7091e",
    "73 published"
  ]
};

async function run(executablePath, root, profile) {
  const read = async name => JSON.parse(await fs.readFile(path.join(root, name), "utf8"));
  const scope = await read(base + "CATALOG-SCOPE.json");
  const ledger = (await read("tools/literature/reviewed-uses.json")).reviews;
  assert.deepEqual(scope.applied_papers, Object.keys(papers));
  assert.deepEqual(scope.applied_labels, ["dragen"]);
  assert.equal(scope.historical_vendor_workflows_qualified, false);
  assert.deepEqual([scope.qualified_family_credit, scope.new_native_family_credit, scope.new_upstream_family_credit], [1,0,1]);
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
    assert.deepEqual([census.scoped,census.native,census.upstream,data.summary.implementation_status_counts.missing], [432,180,252,147]);
    assert.equal(data.summary.current_effective_registry, base + "REGISTRY.json");
    const tool = data.tools.find(t => t.id === "dragen");
    assert.deepEqual(tool.native_commands, ["dragen trio-candidates", "dragen released-variants"]);
    assert.deepEqual(tool.upstream_commands, ["dragen dragmap-index", "dragen dragmap-align", "dragen align-call-original", "dragen joint-trio-original"]);
    assert.equal(tool.licensed_germline_execution, "skipped");
    assert.equal(tool.full_study_workflows_reproduced, false);
    for (const [pid, [pmcid, index, version, digest, count]] of Object.entries(papers)) {
      const study = data.papers.find(p => p.paper_id === pid);
      const use = study.tools.filter(r => r.tool_id === "dragen");
      const review = ledger.filter(r => r.pmcid === pmcid && r.tool_id === "dragen");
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
      const matches = await rows.evaluateAll(rs => rs.flatMap((r,i) => r.cells[0]?.firstChild?.textContent.trim() === "DRAGEN" ? [i] : []));
      assert.equal(matches.length, 1);
      const row = rows.nth(matches[0]), detail = row.locator("details").first();
      if (await detail.getAttribute("open") === null) await detail.locator("summary").click();
      assert.ok((await row.innerText()).includes(digest));
      assert.ok((await row.innerText()).includes(count));
    }
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("DRAGEN");
    for (const [coverage, expected] of [["upstream-adapter-validated",true],["missing",false]]) {
      await page.locator("#coverage").selectOption(coverage);
      const headings = await page.locator("#results h2").evaluateAll(ns => ns.map(h => h.firstChild?.textContent.trim()));
      assert.equal(headings.includes("DRAGEN"), expected);
    }
    for (const file of ["literature-review.html","literature-warnings.html"]) {
      await page.goto(url(file));
      assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"), "dragen-notice");
      const notice = page.locator("#dragen-notice");
      const text = await notice.innerText();
      for (const term of ["432 validated families","180 native, 252 upstream","147 missing labels","1,238","272","1,101","73","skipped","SKIP3","FAIL2","DRAGMAP","WARNINGS.md"])
        assert.ok(text.includes(term), "Missing visible notice text: " + term);
      assert.equal(await notice.getByRole("link").getAttribute("href"),
                   "https://github.com/robbyjo/OmicsMatic/blob/main/docs/literature/dragen/PAPERS.md");
    }
    assert.deepEqual(pageErrors, []);
    console.log("Verified four DRAGEN paper rows, six public commands, coverage filters, licensed skips and census 432/180/252/147.");
  } finally { await browser.close(); }
}
if (process.argv.length !== 5) throw new Error("Usage: node check_catalog.cjs CHROMIUM ROOT PROFILE");
run(...process.argv.slice(2)).catch(error => { console.error(error); process.exitCode = 1; });
