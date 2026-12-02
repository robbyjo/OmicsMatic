// Usage: node check_catalog_ui.cjs NODE_MODULES BROWSER_EXECUTABLE
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const http = require('node:http');
const { chromium } = require(path.join(process.argv[2], 'playwright'));
const site = path.resolve(__dirname, '../../../site');
const roles = require('../../../docs/literature/prism-columns/SOURCE-ROLES.json').papers;

async function check() {
  const server = http.createServer((req, res) => {
    const pathname = new URL(req.url, 'http://localhost').pathname;
    if (pathname === '/favicon.ico') return res.writeHead(204).end();
    const f = path.resolve(site, '.' + pathname);
    if (!f.startsWith(site + path.sep) || !fs.existsSync(f) || !fs.statSync(f).isFile()) return res.writeHead(404).end();
    const mime = {'.js':'text/javascript', '.css':'text/css', '.html':'text/html; charset=utf-8'};
    res.writeHead(200, {'content-type':mime[path.extname(f)] || 'application/octet-stream'});
    fs.createReadStream(f).pipe(res);
  });
  await new Promise(resolve => server.listen(0,'127.0.0.1',resolve));
  let browser;
  try {
    browser = await chromium.launch({executablePath:process.argv[3],headless:true});
    const page = await browser.newPage();
    const errors = [];
    page.on('pageerror', e => errors.push(e.message));
    page.on('console', e => { if (e.type()==='error') errors.push(e.text()); });
    const base = 'http://127.0.0.1:' + server.address().port;
    await page.goto(base+'/literature-review.html');
    await page.waitForFunction(() => document.querySelector('#count')?.textContent==='250 of 250 papers');
    assert.match(await page.locator('body > aside').innerText(), /213 validated tool families/);
    const cards = page.locator('#results article');
    await page.locator('#tools-tab').click();
    for (const [status,size] of [['native-subset-validated',40],['upstream-adapter-validated',173],['missing',224]]) {
      await page.locator('#coverage').selectOption(status);
      assert.equal(await cards.count(),size);
    }
    await page.locator('#coverage').selectOption('native-subset-validated');
    await page.locator('#query').fill('GraphPad Prism');
    assert.equal(await cards.getByRole('heading',{name:'GraphPad Prism (47 papers)'}).count(),1);
    await page.locator('#coverage').selectOption('');
    await page.locator('#papers-tab').click();
    for (const record of Object.values(roles)) {
      await page.locator('#query').fill(record.doi);
      assert.equal(await cards.count(),1);
      const row = cards.locator('tr').filter({has:page.locator('td:first-child').filter({hasText:/^GraphPad Prism/})});
      assert.equal(await row.locator('td:first-child').innerText(), 'GraphPad Prism\n'+record.role+'\nReported edition: '+(record.edition||'unreported'));
      assert.ok((await row.innerText()).includes(record.scope));
    }
    await page.locator('#query').fill('10.1038/s41588-026-02756-y');
    assert.match(await cards.first().innerText(), /atlas mapping and Euclidean uncertainty/);
    await page.setViewportSize({width:390,height:844});
    await page.goto(base+'/literature-warnings.html');
    assert.match(await page.locator('body > aside [data-current-actions]').innerText(), /greater-than sign/);
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth+1));
    assert.deepEqual(errors,[]);
    console.log('Passed 250 papers, three status filters, 47 Prism roles and mobile warnings in browser '+await browser.version());
  } finally {
    try { if (browser) await browser.close(); } finally { await new Promise(resolve => server.close(resolve)); }
  }
}
check().catch(e => { console.error(e); process.exitCode=1; });
