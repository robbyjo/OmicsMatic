const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const {pathToFileURL} = require("node:url");
const {chromium} = require("playwright");

async function check(executablePath, root, profile) {
  const read = async file => JSON.parse(await fs.readFile(path.join(root, file), "utf8"));
  const role = (await read("docs/literature/bwa-pairing/SOURCE-ROLES.json")).papers.P011;
  const browser = await chromium.launchPersistentContext(profile, {executablePath, headless:true});
  try {
    await browser.route(/^https?:/, route => route.abort());
    const page = await browser.newPage();
    const errors = [];
    page.on("pageerror", error => errors.push(error.message));
    const url = file => pathToFileURL(path.join(root, "site", file)).href;
    await page.goto(url("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, file] of Object.entries({papers:"papers", tools:"tool-inventory", summary:"summary"})) {
      assert.deepEqual(data[key], await read("docs/literature/omics-2023-2026/" + file + ".json"));
    }
    assert.equal(await page.locator("#results article").count(), 250);
    const counts = data.summary.integration_family_counts;
    assert.deepEqual([counts.scoped, counts.native, counts.upstream, data.summary.implementation_status_counts.missing],
                     [437, 184, 253, 142]);
    const tool = data.tools.find(entry => entry.id === "destruct");
    assert.deepEqual(tool.papers, ["P011"]);
    assert.deepEqual(tool.upstream_commands, ["destruct call"]);
    assert.deepEqual(tool.native_commands, ["destruct review", "destruct region-summary"]);
    const paper = data.papers.find(item => item.paper_id === "P011");
    const source = paper.released_code_source;
    const direct = (await read(source.path)).direct_tools;
    assert.deepEqual(paper.released_code_tools, direct);
    assert.equal(require("node:crypto").createHash("sha256").update(await fs.readFile(path.join(root,source.path))).digest("hex"),source.sha256);
    assert.deepEqual(direct.map(r => r.id),["pandas","numpy","pyranges","statannotations","seaborn","matplotlib"]);
    const ext = data.summary.released_code_extension;
    assert.deepEqual([ext.article_named_tools,ext.added_named_tools,ext.combined_distinct_tools,
                      ext.article_text_uses,ext.released_code_uses,ext.combined_documented_observations,ext.new_family_credits],
                     [602,5,607,3078,6,3084,0]);
    assert.deepEqual(ext.released_code_only_names, ["matplotlib","numpy","pandas","pyranges","statannotations"]);
    const card = page.locator("#P011 .released-code-tools");
    for (const item of direct) assert.ok((await card.innerText()).includes(item.name));
    assert.equal(await card.locator("a").getAttribute("href"),source.table_url);
    assert.ok(source.table_url.includes("/" + source.commit + "/"));
    const use = paper.tools.find(item => item.tool_id === "destruct");
    assert.equal(paper.doi, role.doi);
    assert.equal(use.version_reported_near_name, null);
    assert.equal(use.evidence_paragraph_sha256, role.primary.paragraph_sha256);
    const rows = page.locator("#P011 tbody tr");
    const hits = await rows.evaluateAll(rs => rs.flatMap((r,i) =>
      r.cells[0]?.firstChild?.textContent.trim() === "DeStruct" ? [i] : []));
    assert.equal(hits.length, 1);
    const row = rows.nth(hits[0]), details = row.locator("details").first();
    if (await details.getAttribute("open") === null) await details.locator("summary").click();
    const content = await row.innerText();
    assert.ok(content.includes(role.primary.paragraph_sha256));
    assert.ok(content.includes(use.use_summary));
    await page.locator("#tools-tab").click();
    await page.locator("#query").fill("DeStruct");
    for (const [coverage, expected] of [["upstream-adapter-validated",true],["missing",false]]) {
      await page.locator("#coverage").selectOption(coverage);
      const names = await page.locator("#results h2").evaluateAll(ns => ns.map(n => n.firstChild?.textContent.trim()));
      assert.equal(names.includes(tool.name), expected);
    }
    for (const file of ["literature-review.html", "literature-warnings.html"]) {
      await page.goto(url(file));
      assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"), "destruct-notice");
      const notice = page.locator("#destruct-notice");
      const text = await notice.innerText();
      for (const term of ["437 validated families","142 missing article-text labels","five release-only names","607 distinct tools","3,084 documented observations","skipped","public BAMs",
                          "one-sided","two-sided","article-text uses","six linked P011 released-code observations","SKIP3","FAIL2","WARNINGS.md"]) assert.ok(text.includes(term),term);
      assert.equal(await notice.locator("[data-p011-code-tools]").getAttribute("href"), source.table_url);
      assert.ok((await notice.locator("a").first().getAttribute("href")).endsWith("/docs/literature/destruct/README.md"));
    }
    assert.deepEqual(errors, []);
    console.log("Verified the DeStruct P011 source row, caller coverage filter and public warnings.");
  } finally {
    await browser.close();
  }
}
check(...process.argv.slice(2)).catch(error => { console.error(error); process.exitCode = 1; });
