const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const {pathToFileURL} = require("node:url");
const {chromium} = require("playwright");

async function check(browserPath, root) {
    const read = async p => JSON.parse(await fs.readFile(path.join(root,p),"utf8"));
    const scope = await read("docs/literature/numpy/CATALOG-SCOPE.json");
    const browser = await chromium.launch({executablePath:browserPath, headless:true});
    try {
        const context = await browser.newContext();
        await context.route(/^https?:/, route => route.abort());
        const page = await context.newPage();
        const errors = [];
        page.on("pageerror", error => errors.push(error.message));
        const open = name => page.goto(pathToFileURL(path.join(root,"site",name)).href);
        await open("literature-review.html");
        const db = JSON.parse(await page.locator("#review-data").textContent());
        for (const [key, name] of Object.entries({papers:"papers",tools:"tool-inventory",summary:"summary"})) {
            assert.deepEqual(db[key],await read("docs/literature/omics-2023-2026/"+name+".json"));
        }
        assert.equal(await page.locator("#results article").count(),250);
        const family = db.tools.find(t => t.id === "numpy");
        assert.deepEqual(family.paper_roles_with_tested_operation,["P007","P009"]);
        assert.equal(family.paper_count,10);
        for (const [id,sourceRole] of Object.entries(family.paper_role_coverage)) {
            const rows = page.locator("#"+id+" tbody tr");
            const indices = await rows.evaluateAll(rs => rs.flatMap((r,i) =>
                r.cells[0]?.firstChild?.textContent.trim() === "NumPy" ? [i] : []));
            assert.equal(indices.length,1,id);
            assert.ok((await rows.nth(indices[0]).innerText()).includes(sourceRole),id);
        }
        await page.locator("#tools-tab").click();
        await page.locator("#query").fill("NumPy");
        await page.locator("#coverage").selectOption(family.implementation_status);
        const heading = page.locator("#results").getByRole("heading",{name:"NumPy (10 papers)",exact:true});
        assert.equal(await heading.count(),1);
        await page.locator("#coverage").selectOption("missing");
        assert.equal(await heading.count(),0);
        for (const name of ["literature-review.html","literature-warnings.html"]) {
            await open(name);
            const notice = await page.locator("#numpy-polyfit-notice").textContent();
            for (const expected of [scope.counts.scoped_families+" validated families",
                      scope.counts.missing_labels+" missing","--python","0.024 years","0.000738 months"]) {
                assert.ok(notice.includes(expected),expected);
            }
        }
        assert.deepEqual(errors,[]);
        console.log("Verified 250 paper rows, ten NumPy source roles, both coverage filters and both notice views.");
    } finally {
        await browser.close();
    }
}
check(...process.argv.slice(2)).catch(error => { console.error(error); process.exitCode = 1; });
