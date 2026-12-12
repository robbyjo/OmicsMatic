const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const {pathToFileURL} = require("node:url");
const {chromium} = require("playwright");

async function check(executablePath, root) {
    const read = async f => JSON.parse(await fs.readFile(path.join(root, f), "utf8"));
    const web = await chromium.launch({executablePath, headless:true});
    try {
        const context = await web.newContext();
        await context.route(/^https?:/, r => r.abort());
        const page = await context.newPage();
        const errors = [];
        page.on("pageerror", e => errors.push(e.message));
        const open = f => page.goto(pathToFileURL(path.join(root,"site",f)).href);
        await open("literature-review.html");
        const db = JSON.parse(await page.locator("#review-data").textContent());
        for (const [key,name] of Object.entries({papers:"papers",tools:"tool-inventory",summary:"summary"}))
            assert.deepEqual(db[key],await read("docs/literature/omics-2023-2026/"+name+".json"));
        assert.equal(await page.locator("#results article").count(),250);
        const paper = db.papers.find(p => p.paper_id === "P046");
        const use = paper.tools.find(t => t.tool_id === "hprep");
        const tool = db.tools.find(t => t.id === "hprep");
        const admitted = (await read("docs/literature/hprep/CATALOG-SCOPE.json")).counts;
        assert.equal(use.version_reported_near_name,null);
        const source = await read("docs/literature/hprep/P046-FIGURE.json");
        assert.equal(use.evidence_paragraph_sha256,source.methods_sha256);
        const rows = page.locator("#P046 tbody tr");
        const indices = await rows.evaluateAll(rs => rs.flatMap((r,i) =>
            r.cells[0]?.firstChild?.textContent.trim() === "HPRep" ? [i] : []));
        assert.equal(indices.length,1);
        const row = rows.nth(indices[0]);
        await row.locator("details").first().locator("summary").click();
        assert.ok((await row.innerText()).includes(source.methods_sha256));
        assert.ok((await row.innerText()).includes("ten million usable reads"));
        await page.locator("#tools-tab").click();
        await page.locator("#query").fill("HPRep");
        await page.locator("#coverage").selectOption(tool.implementation_status);
        const family = page.locator("#results").getByRole("heading", {name:"HPRep (1 paper)", exact:true});
        assert.equal(await family.count(),1);
        await page.locator("#coverage").selectOption("missing");
        assert.equal(await family.count(),0);
        for (const file of ["literature-review.html","literature-warnings.html"]) {
            await open(file);
            assert.equal(await page.locator("#hprep-notice").count(),1);
            const notice = await page.locator("#hprep-notice").textContent();
            for (const word of [admitted.scoped_families+" validated families",admitted.missing_labels+" missing","chromosome 1","HPRep R","SKIP3","FAIL2"])
                assert.ok(notice.includes(word),word);
        }
        assert.deepEqual(errors,[]);
        console.log("Verified HPRep paper evidence, tool search, both warning views and 250 paper rows.");
    } finally {
        await web.close();
    }
}
check(...process.argv.slice(2)).catch(e => { console.error(e); process.exitCode=1; });
