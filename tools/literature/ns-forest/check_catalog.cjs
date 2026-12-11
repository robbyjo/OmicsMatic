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
        const paper = db.papers.find(p => p.paper_id === "P096");
        const use = paper.tools.find(t => t.tool_id === "ns-forest");
        const tool = db.tools.find(t => t.id === "ns-forest");
        assert.equal(use.version_reported_near_name,"2.0");
        const source = await read("docs/literature/ns-forest/ARTICLE-SOURCE.json");
        assert.equal(use.evidence_paragraph_sha256,source.methods.sha256);
        const rows = page.locator("#P096 tbody tr");
        const indices = await rows.evaluateAll(rs => rs.flatMap((r,i) =>
            r.cells[0]?.firstChild?.textContent.trim() === "NS-Forest" ? [i] : []));
        assert.equal(indices.length,1);
        const row = rows.nth(indices[0]);
        await row.locator("details").first().locator("summary").click();
        assert.ok((await row.innerText()).includes(source.methods.sha256));
        assert.ok((await row.innerText()).includes("pediatric and adult"));
        await page.locator("#tools-tab").click();
        await page.locator("#query").fill("NS-Forest");
        await page.locator("#coverage").selectOption(tool.implementation_status);
        const family = page.locator("#results").getByRole("heading", {name:"NS-Forest (1 paper)", exact:true});
        assert.equal(await family.count(),1);
        await page.locator("#coverage").selectOption("missing");
        assert.equal(await family.count(),0);
        for (const file of ["literature-review.html","literature-warnings.html"]) {
            await open(file);
            assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"),"nsforest-notice");
            const notice = await page.locator("#nsforest-notice").innerText();
            for (const word of ["441 validated families","138 missing","4,865","4,671","SKIP3","FAIL2"])
                assert.ok(notice.includes(word),word);
        }
        assert.deepEqual(errors,[]);
        console.log("Verified NS-Forest paper evidence, tool search, both warning views and 250 paper rows.");
    } finally {
        await web.close();
    }
}
check(...process.argv.slice(2)).catch(e => { console.error(e); process.exitCode=1; });
