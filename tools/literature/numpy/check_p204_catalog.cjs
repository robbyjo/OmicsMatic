const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const {pathToFileURL} = require("node:url");
const {chromium} = require("playwright");

async function check(browserPath, root) {
    const read = async name => JSON.parse(await fs.readFile(path.join(root, name), "utf8"));
    const scope = await read("docs/literature/numpy-p204/CATALOG-SCOPE.json");
    const old = await read("docs/literature/numpy/CATALOG-SCOPE.json");
    const browser = await chromium.launch({executablePath:browserPath, headless:true});
    try {
        const context = await browser.newContext();
        await context.route(/^https?:/, route => route.abort());
        const page = await context.newPage();
        const errors = [];
        page.on("pageerror", error => errors.push(error.message));
        const open = name => page.goto(pathToFileURL(path.join(root, "site", name)).href);
        await open("literature-review.html");
        const db = JSON.parse(await page.locator("#review-data").textContent());
        for (const [key, file] of Object.entries({papers:"papers", tools:"tool-inventory", summary:"summary"})) {
            assert.deepEqual(db[key], await read("docs/literature/omics-2023-2026/" + file + ".json"));
        }
        assert.equal(await page.locator("#results article").count(), 250);
        assert.deepEqual(scope.counts, scope.prior_counts);
        assert.equal(scope.counts.scoped_families, 449);
        assert.equal(scope.counts.native, 189);
        assert.equal(scope.counts.upstream, 260);
        assert.equal(scope.counts.missing_labels, 136);
        assert.equal(scope.counts.reviewed_uses, 3138);
        const family = db.tools.find(row => row.id === "numpy");
        assert.equal(family.paper_count, 10);
        assert.equal(family.unvalidated_paper_package_roles.length, 7);
        assert.deepEqual(family.paper_roles_with_tested_operation, ["P007","P009","P204"]);
        assert.deepEqual(family.public_commands, ["numpy polyfit", "numpy gene-ld"]);
        assert.equal(family.new_scoped_integration_credit, 0);
        for (const [id, role] of Object.entries(family.paper_role_coverage)) {
            const rows = page.locator("#"+id+" tbody tr");
            const idx = await rows.evaluateAll(rs => rs.flatMap((r,i) =>
                r.cells[0]?.firstChild?.textContent.trim() === "NumPy" ? [i] : []));
            assert.equal(idx.length, 1, id);
            const shown = await rows.nth(idx[0]).innerText();
            assert.ok(shown.includes(role), id);
            const use = db.papers.find(p => p.paper_id === id).tools.find(t => t.tool_id === "numpy");
            if (id === "P204") {
                assert.ok(shown.includes(scope.evidence.study_note));
                assert.deepEqual(use.reported_package_versions, ["1.23.5"]);
                assert.equal(use.numpy_qualification.uk_biobank_participant_refit, false);
            } else if (id === "P007" || id === "P009") {
                assert.equal(use.implementation_scope_note, old.evidence.study_notes[id]);
                assert.equal(use.numpy_qualification.record, "docs/literature/numpy/CATALOG-SCOPE.json");
            }
        }
        await page.locator("#tools-tab").click();
        await page.locator("#query").fill("NumPy");
        await page.locator("#coverage").selectOption(family.implementation_status);
        const heading = page.locator("#results").getByRole("heading", {name:"NumPy (10 papers)", exact:true});
        assert.equal(await heading.count(), 1);
        await page.locator("#coverage").selectOption("missing");
        assert.equal(await heading.count(), 0);
        for (const file of ["literature-review.html", "literature-warnings.html"]) {
            await open(file);
            const notice = page.locator("#numpy-p204-notice");
            const text = await notice.innerText();
            for (const expected of ["449 validated families", "136 missing", "390,865", "SKIP3", "FAIL2",
                                    "--python", scope.evidence.headline]) {
                assert.ok(text.includes(expected), expected);
            }
            assert.ok((await notice.locator("a").getAttribute("href")).endsWith("/docs/literature/numpy/P204.md"));
            assert.ok((await page.locator("#statsmodels-regression-notice").textContent()).includes("33,543"));
            assert.ok((await page.locator("#numpy-polyfit-notice").textContent()).includes("0.024 years"));
        }
        assert.deepEqual(errors, []);
        console.log("Verified 250 paper entries, ten NumPy roles, preserved age fits, P204 scope and both warning views.");
    } finally {
        await browser.close();
    }
}

check(...process.argv.slice(2)).catch(error => {console.error(error); process.exitCode = 1;});
