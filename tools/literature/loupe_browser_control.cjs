/* Compare actual browser exports with the Java selection engine on a public microscope preview. */
const fs = require('node:fs');
const path = require('node:path');
const {pathToFileURL} = require('node:url');
const {chromium} = require(process.env.PLAYWRIGHT_MODULE || 'playwright');

async function main() {
    const root = path.resolve(process.argv[2]), sample = process.argv[3];
    const editor = path.join(root, sample + '-edit', 'results', 'editor.html');
    const browser = await chromium.launch({executablePath: process.env.CHROMIUM_BINARY || undefined, headless: true});
    try {
        const page = await browser.newPage({viewport:{width:1280,height:850}, acceptDownloads:true});
        const errors = [];
        page.on('pageerror', err => errors.push(err.message));
        await page.goto(pathToFileURL(editor).href);
        await page.waitForFunction(() => ready && canvas.clientHeight > 0);
        await page.screenshot({path:path.join(root,sample+'-editor.png')});
        const data = await page.locator('#slide-data').evaluate(e=>JSON.parse(e.textContent));
        const visible = data.spots.filter(p=>p[4] && p[1]*data.scale>50 && p[2]*data.scale>50 &&
            p[1]*data.scale<data.width-50 && p[2]*data.scale<data.height-50);
        if (!visible.length) throw new Error('No on-image tissue spot');
        const center = visible.reduce((a,b)=>Math.hypot(a[1]*data.scale-data.width/2,a[2]*data.scale-data.height/2) <
                                              Math.hypot(b[1]*data.scale-data.width/2,b[2]*data.scale-data.height/2) ? a : b);
        const r = center[3]*3;
        async function click(x,y) {
            const pos = await page.evaluate(([x,y])=>{
                const p=screen(x,y),rect=canvas.getBoundingClientRect();return [p[0]+rect.left,p[1]+rect.top];
            }, [x,y]);
            await page.mouse.click(pos[0],pos[1]);
        }
        async function download(button,name) {
            const pending=page.waitForEvent('download'); await page.locator(button).click();
            await (await pending).saveAs(path.join(root,sample+'-'+name));
        }
        await page.locator('#op').selectOption('region'); await page.locator('#region').fill('Core, A');
        await page.locator('#shape').selectOption('circle'); await click(center[1],center[2]);await click(center[1]+r,center[2]);
        await page.locator('#region').fill('Core B'); await page.locator('#shape').selectOption('polygon');
        for (const [x,y] of [[0,-1.4],[1.8,-1.25],[1.7,1.25]]) await click(center[1]+x*r,center[2]+y*r);
        await page.locator('#finish').click();
        await page.locator('#shape').selectOption('spots'); await page.locator('#op').selectOption('exclude');
        await click(center[1],center[2]); await page.locator('#undo').click(); await click(center[1],center[2]);
        await page.locator('#zoomIn').click(); await page.locator('#fit').click();
        await download('#save','edits.json'); await download('#csv','regions.csv');
        const state = await page.evaluate(()=>({total:pts.length,in_tissue:tissue.filter(Boolean).length,regions:regions.filter(Boolean).length,actions:actions.length}));
        if (state.actions!==3 || state.regions<=0 || state.in_tissue!==data.spots.filter(p=>p[4]).length-1) throw new Error(JSON.stringify(state));
        if (data.fiducials.length) {
            await page.locator('#shape').selectOption('landmark');
            const candidates=data.fiducials.filter(f=>f[2]*data.scale>10 && f[3]*data.scale>10 &&
                f[2]*data.scale<data.width-10 && f[3]*data.scale<data.height-10);
            for (const i of [0,Math.floor(candidates.length/2),candidates.length-1]) {
                const f=candidates[i];await click(f[2],f[3]); await click(f[2],f[3]);
            }
            await download('#land','landmarks.tsv');
        }
        if(errors.length) throw new Error(errors.join('\n'));
        fs.writeFileSync(path.join(root,sample+'-browser.json'),JSON.stringify(state)+'\n');
    } finally { await browser.close(); }
}
main().catch(err=>{console.error(err);process.exitCode=1;});
