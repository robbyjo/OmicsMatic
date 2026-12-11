const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const {pathToFileURL} = require("node:url");
const {chromium} = require("playwright");

async function check(executablePath, root) {
    const read = async f => JSON.parse(await fs.readFile(path.join(root, f), "utf8"));
    const browser = await chromium.launch({executablePath, headless:true});
    try {
        const context = await browser.newContext();
        await context.route(/^https?:/, route => route.abort());
        const page = await context.newPage();
        const jsErrors = [];
        page.on("pageerror", error => jsErrors.push(error.message));
        const url = f => pathToFileURL(path.join(root,"site",f)).href;
        await page.goto(url("literature-review.html"));
        const data = JSON.parse(await page.locator("#review-data").textContent());
        for (const [key,file] of Object.entries({papers:"papers",tools:"tool-inventory",summary:"summary"}))
            assert.deepEqual(data[key],await read("docs/literature/omics-2023-2026/"+file+".json"));
        assert.equal(await page.locator("#results article").count(),250);
        for (const id of ["P011","P040"])
            assert.equal(await page.locator("#"+id+" .released-code-tools a").count(),1);
        const paper = data.papers.find(p => p.paper_id === "P120");
        const tool = data.tools.find(t => t.id === "mendelvar");
        const use = paper.tools.find(t => t.tool_id === "mendelvar");
        const source = await read("docs/literature/mendelvar/ARTICLE-SOURCE.json");
        assert.equal(use.evidence_paragraph_sha256,source.method.paragraph_sha256);
        const rows = page.locator("#P120 tbody tr");
        const indices = await rows.evaluateAll(rs => rs.flatMap((r,i) =>
            r.cells[0]?.firstChild?.textContent.trim() === "MendelVar" ? [i] : []));
        assert.equal(indices.length,1);
        const row = rows.nth(indices[0]);
        await row.locator("details").first().locator("summary").click();
        assert.ok((await row.innerText()).includes(source.method.paragraph_sha256));
        assert.ok((await row.innerText()).includes("immuno"));
        assert.equal(tool.implementation_status,"upstream-adapter-validated");
        await page.locator("#tools-tab").click();
        await page.locator("#query").fill("MendelVar");
        await page.locator("#coverage").selectOption(tool.implementation_status);
        assert.equal(await page.locator("#results h2").count(),1);
        await page.locator("#coverage").selectOption("missing");
        assert.equal(await page.locator("#results h2").count(),0);
        for (const file of ["literature-review.html","literature-warnings.html"]) {
            await page.goto(url(file));
            assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"),"mendelvar-notice");
            const notice = await page.locator("#mendelvar-notice").innerText();
            for (const word of ["440 validated families","139 missing","GRCh37","GRCh38","OMIM","SKIP3","FAIL2"])
                assert.ok(notice.includes(word), word);
        }
        assert.deepEqual(jsErrors,[]);
        console.log("Verified the P120 paper row, MendelVar filters, original evidence, two earlier code extensions and warning views.");
    } finally {
        await browser.close();
    }
}
check(...process.argv.slice(2)).catch(e => { console.error(e); process.exitCode=1; });
