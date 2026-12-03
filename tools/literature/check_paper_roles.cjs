// node check_paper_roles.cjs NODE_MODULES BROWSER_EXECUTABLE TOOL_ID ROLES_JSON
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const http = require('node:http');
const [modules, executablePath, toolId, sourcePath] = process.argv.slice(2);
const { chromium } = require(path.join(modules, 'playwright'));
const site = path.resolve(__dirname, '../../site');
const data = path.resolve(__dirname, '../../docs/literature/omics-2023-2026');
const inventory = JSON.parse(fs.readFileSync(path.join(data,'tool-inventory.json')));
const summary = JSON.parse(fs.readFileSync(path.join(data,'summary.json')));
const tool = inventory.find(row => row.id===toolId);
const roles = JSON.parse(fs.readFileSync(sourcePath)).papers;

async function check() {
  const server = http.createServer((req,res) => {
    const uri = new URL(req.url,'http://localhost').pathname;
    if (uri==='/favicon.ico') return res.writeHead(204).end();
    const f=path.resolve(site,'.'+uri);
    if (!f.startsWith(site+path.sep) || !fs.existsSync(f) || !fs.statSync(f).isFile()) return res.writeHead(404).end();
    const types={'.js':'text/javascript','.css':'text/css','.html':'text/html; charset=utf-8'};
    res.writeHead(200,{'content-type':types[path.extname(f)]||'application/octet-stream'});
    fs.createReadStream(f).pipe(res);
  });
  await new Promise(resolve=>server.listen(0,'127.0.0.1',resolve));
  let browser;
  try {
    browser=await chromium.launch({executablePath,headless:true});
    const page=await browser.newPage();
    const errors=[];
    page.on('pageerror',e=>errors.push(e.message));
    page.on('console',e=>{if(e.type()==='error')errors.push(e.text());});
    const base='http://127.0.0.1:'+server.address().port;
    await page.goto(base+'/literature-review.html');
    const cards=page.locator('#results article');
    await page.waitForFunction(n=>document.querySelector('#count')?.textContent===n+' of '+n+' papers',summary.papers);
    await page.locator('#tools-tab').click();
    for (const key of ['native-subset-validated','upstream-adapter-validated','missing']) {
      await page.locator('#coverage').selectOption(key);
      assert.equal(await cards.count(),summary.implementation_status_counts[key],key);
    }
    await page.locator('#coverage').selectOption(tool.implementation_status);
    await page.locator('#query').fill(tool.name);
    const roleCount = tool.paper_count;
    const heading = tool.name+' ('+roleCount+(roleCount===1?' paper)':' papers)');
    assert.equal(await cards.getByRole('heading',{name:heading,exact:true}).count(),1);
    await page.locator('#coverage').selectOption('');
    await page.locator('#papers-tab').click();
    for(const record of Object.values(roles)) {
      await page.locator('#query').fill(record.doi);
      assert.equal(await cards.count(),1,record.doi);
      const row=cards.locator('tr').filter({has:page.locator('td:first-child').filter({hasText:record.role})}).filter({has:page.locator('td:first-child').filter({hasText:tool.name})});
      assert.equal(await row.locator('td:first-child').innerText(),tool.name+'\n'+record.role+'\nReported edition: '+(record.edition??'unreported'),record.doi);
      const cells=row.locator('td');
      assert.ok((await cells.nth(1).innerText()).includes(record.use_summary),record.doi);
      assert.ok((await cells.nth(2).innerText()).includes(record.scope),record.doi);
    }
    await page.setViewportSize({width:390,height:844});
    await page.goto(base+'/literature-warnings.html');
    assert.ok((await page.locator('body > aside [data-current-actions]').innerText()).includes('WARNINGS.md'));
    assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1));
    assert.deepEqual(errors,[]);
    console.log('Passed paper and tool filters, '+Object.keys(roles).length+' '+tool.name+' records and mobile warnings in '+await browser.version());
  } finally {
    try {if(browser)await browser.close();} finally {await new Promise(resolve=>server.close(resolve));}
  }
}
check().catch(e=>{console.error(e);process.exitCode=1;});
