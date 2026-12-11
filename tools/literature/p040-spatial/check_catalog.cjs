const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const {pathToFileURL} = require("node:url");
const {chromium} = require("playwright");

async function check(executablePath, root, profile = "") {
    const read = async file => JSON.parse(await fs.readFile(path.join(root, file), "utf8"));
    const browser = await chromium.launchPersistentContext(profile, {executablePath, headless:true});
    try {
        await browser.route(/^https?:/, route => route.abort());
        const page = await browser.newPage();
        const errors = [];
        page.on("pageerror", e => errors.push(e.message));
        const url = file => pathToFileURL(path.join(root,"site",file)).href;
        await page.goto(url("literature-review.html"));
        const data = JSON.parse(await page.locator("#review-data").textContent());
        for (const [key, file] of Object.entries({papers:"papers",tools:"tool-inventory",summary:"summary"}))
            assert.deepEqual(data[key],await read("docs/literature/omics-2023-2026/"+file+".json"));
        assert.equal(await page.locator("#results article").count(),250);
        const extension = data.summary.released_code_extension;
        assert.deepEqual([extension.combined_distinct_tools,extension.combined_documented_observations],[615,3092]);
        assert.equal(await page.locator("#P011 .released-code-tools a").count(),1);
        assert.equal(await page.locator("#P040 .released-code-tools a").count(),1);
        const counts = data.summary.integration_family_counts;
        assert.deepEqual([counts.native,counts.upstream,counts.scoped,data.summary.implementation_status_counts.missing],[184,255,439,140]);
        const paper = data.papers.find(p => p.paper_id === "P040");
        const scope = await read("docs/literature/p040-spatial/CATALOG-SCOPE.json");
        if (scope.complete_image_series_in_this_commit) {
            assert.ok(scope.qualified_scopes.cytomapper.includes("417"));
            assert.ok((await page.locator("#p040-spatial-notice").innerText()).includes("All 417 original image panels matched"));
        }
        const source = await read("docs/literature/p040-spatial/STUDY-SOURCES.json");
        for (const id of ["imcrtools","cytomapper"]) {
            const use = paper.tools.find(u => u.tool_id===id);
            const tool = data.tools.find(t => t.id===id);
            const anchor = source.paper_editions.catalog.methods.find(m => m.index===use.evidence_paragraph_index);
            assert.equal(use.evidence_paragraph_sha256,anchor.text_sha256);
            const rows=page.locator("#P040 tbody tr");
            const hits=await rows.evaluateAll((rs,name)=>rs.flatMap((r,i)=>r.cells[0]?.firstChild?.textContent.trim()===name?[i]:[]),tool.name);
            assert.equal(hits.length,1);
            const row=rows.nth(hits[0]), detail=row.locator("details").first();
            if (await detail.getAttribute("open")===null) await detail.locator("summary").click();
            assert.ok((await row.innerText()).includes(anchor.text_sha256));
        }
        await page.locator("#tools-tab").click();
        for (const id of ["imcrtools","cytomapper"]) {
            const tool=data.tools.find(t=>t.id===id);
            await page.locator("#query").fill(tool.name);
            for (const [coverage,expected] of [["upstream-adapter-validated",true],["missing",false]]) {
                await page.locator("#coverage").selectOption(coverage);
                const names=await page.locator("#results h2").evaluateAll(ns=>ns.map(n=>n.firstChild?.textContent.trim()));
                assert.equal(names.includes(tool.name),expected);
            }
        }
        for (const file of ["literature-review.html","literature-warnings.html"]) {
            await page.goto(url(file));
            assert.equal(await page.locator('[id$="-notice"]').first().getAttribute("id"),"p040-spatial-notice");
            const notice=await page.locator("#p040-spatial-notice").innerText();
            for (const word of ["439 validated families","140 missing article-text labels","352 ROIs","372","0.1.8","SKIP3","FAIL2"])
                assert.ok(notice.includes(word),word);
        }
        assert.deepEqual(errors,[]);
        console.log("Verified both P040 paper rows, both coverage filters, source-code extension and public warnings.");
    } finally {
        await browser.close();
    }
}
check(...process.argv.slice(2)).catch(e => {console.error(e);process.exitCode=1;});
