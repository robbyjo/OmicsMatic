// Read the source-audited, pending TEMR companion entries in the offline catalog.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright");

async function verify(executablePath, root, profile) {
  const json = async name => JSON.parse(await fs.readFile(path.join(root, name), "utf8"));
  const dir = "docs/literature/temr/";
  const catalog = "docs/literature/omics-2023-2026/";
  const scope = await json(dir + "COMPANION-CATALOG-SCOPE.json");
  const source = await json(dir + "COMPANION-TOOLS.json");
  const ledger = (await json("tools/literature/reviewed-uses.json")).reviews;
  const omitted = new Set(["resource_listing_only", "another_package_citation_only"]);
  const counts = scope.counts;
  assert.deepEqual([counts.papers, counts.named_labels, counts.reviewed_uses, counts.scoped_families,
    counts.native, counts.upstream, counts.missing_labels], [250, 600, 3072, 403, 153, 250, 176]);
  assert.equal(scope.validated_families_added, 0);
  const context = await chromium.launchPersistentContext(profile, {executablePath, headless: true});
  try {
    await context.route(/^https?:/, route => route.abort());
    const page = await context.newPage();
    const errors = [];
    page.on("pageerror", error => errors.push(error.message));
    const site = name => pathToFileURL(path.resolve(root, "site", name)).href;
    await page.goto(site("literature-review.html"));
    const data = JSON.parse(await page.locator("#review-data").textContent());
    for (const [key, file] of Object.entries({papers: "papers", tools: "tool-inventory", summary: "summary"})) {
      assert.deepEqual(data[key], await json(catalog + file + ".json"), key);
    }
    assert.equal(data.tools.length, 600);
    assert.equal(ledger.length, 3072);
    assert.equal(data.papers.flatMap(p => p.tools).length, 3072);
    assert.equal(data.tools.filter(tool => tool.implementation_status === "missing").length, 176);
    assert.equal(await page.locator("#results article").count(), 250);
    let operations = 0, unassigned = 0, excluded = 0;
    for (const [name, candidates] of Object.entries(source.tools)) {
      const item = data.tools.find(tool => tool.name === name);
      assert.ok(item, name);
      assert.equal(item.implementation_status, "missing");
      assert.equal(item.new_scoped_integration_credit, 0);
      const expected = Object.keys(candidates).filter(id => !omitted.has(candidates[id].disposition)).sort();
      assert.deepEqual(item.papers, expected, name);
      for (const [id, role] of Object.entries(candidates)) {
        const paper = data.papers.find(record => record.paper_id === id);
        const rows = await page.locator("#" + id + " tbody tr").evaluateAll(
          (rows, name) => rows.filter(r => r.cells[0]?.firstChild?.textContent.trim() === name).map(r => ({
            role: r.cells[1].firstChild.textContent.trim(),
            evidence: r.cells[1].querySelector("details").textContent,
            href: r.cells[1].querySelector("details a")?.href,
            coverage: r.cells[2].firstChild.textContent.trim()
          })), name);
        if (omitted.has(role.disposition)) {
          assert.equal(rows.length, 0, name + " " + id);
          excluded++;
          continue;
        }
        assert.equal(rows.length, 1, name + " " + id);
        const use = paper.tools.find(tool => tool.tool_id === item.id);
        const reviewed = ledger.find(tool => tool.tool_id === item.id && tool.pmcid === paper.pmcid);
        const visible = rows[0];
        assert.equal(visible.role, role.role);
        assert.equal(visible.coverage, "missing");
        assert.equal(visible.href, use.evidence_source_url);
        assert.equal(await page.locator("#" + id).getByRole("link", {name: "DOI", exact: true}).getAttribute("href"), paper.publisher_url);
        assert.match(use.evidence_paragraph_sha256, /^[a-f0-9]{64}$/);
        assert.ok(visible.evidence.includes(use.evidence_paragraph_sha256), id);
        assert.equal(reviewed.evidence_paragraph_sha256, use.evidence_paragraph_sha256);
        assert.equal(reviewed.use_summary, role.role);
        const assigned = role.disposition !== "package_list_only";
        assert.equal(use.source_role_qualification.specific_study_operation_identified, assigned);
        if (assigned) operations++;
        else {
          assert.equal(use.usage_context, "software-inventory-attribution");
          assert.ok(visible.evidence.includes(use.usage_context), name + " " + id);
          unassigned++;
        }
      }
    }
    assert.deepEqual([operations, unassigned, excluded], [40, 6, 2]);
    await page.locator("#tools-tab").click();
    await page.locator("#coverage").selectOption("missing");
    assert.equal(await page.locator("#results article").count(), 176);
    for (const name of Object.keys(source.tools)) {
      await page.locator("#query").fill(name);
      const actual = await page.locator("#results article").evaluateAll((cards, name) =>
        cards.filter(card => card.querySelector("h2")?.firstChild?.textContent.trim() === name)
          .map(card => ({status: card.querySelector("strong")?.textContent,
                        papers: card.querySelector("details:last-child")?.textContent})), name);
      assert.equal(actual.length, 1, name);
      assert.equal(actual[0].status, "missing");
      for (const id of data.tools.find(tool => tool.name === name).papers) {
        assert.ok(actual[0].papers.includes(id), name + " " + id);
      }
    }
    const link = "https://github.com/robbyjo/OmicsMatic/blob/main/" + dir + "COMPANION-TOOLS.md";
    for (const file of ["literature-review.html", "literature-warnings.html"]) {
      await page.goto(site(file));
      const notice = page.locator("body > aside").first();
      assert.equal(await notice.getAttribute("id"), "temr-companions-notice");
      const text = await notice.innerText();
      for (const marker of ["250 papers", "600 named tools", "3,072 reviewed observations", "403 validated families",
        "176 missing labels", "40 identifiable operations and six declared package uses", "37 identified plotting roles"]) {
        assert.ok(text.includes(marker), file + " " + marker);
      }
      assert.equal(await notice.getByRole("link").getAttribute("href"), link);
    }
    assert.deepEqual(errors, []);
    console.log("Verified 46 companion attributions, six unassigned package uses, two exclusions, all four missing cards, source links and both offline notices.");
  } finally {
    await context.close();
  }
}
if (process.argv.length !== 5) throw new Error("Usage: node check_companions.cjs CHROMIUM ROOT PROFILE");
verify(...process.argv.slice(2)).catch(error => { console.error(error); process.exitCode = 1; });
