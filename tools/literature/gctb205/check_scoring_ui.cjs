// Usage: node check_scoring_ui.cjs <node_modules> <browser-executable> <new-output-directory>
const assert = require('node:assert/strict');
const fs = require('node:fs');
const http = require('node:http');
const path = require('node:path');
const { chromium } = require(path.join(process.argv[2], 'playwright'));
const site = path.resolve(__dirname, '../../../site');
const output = path.resolve(process.argv[4]);

async function run() {
  fs.mkdirSync(output);
  const server = http.createServer((req, res) => {
    const name = new URL(req.url, 'http://localhost').pathname;
    if (name === '/favicon.ico') return res.writeHead(204).end();
    const file = path.resolve(site, '.' + name);
    if (!file.startsWith(site + path.sep) || !fs.existsSync(file) || !fs.statSync(file).isFile())
      return res.writeHead(404).end();
    const mime = {'.html':'text/html; charset=utf-8', '.css':'text/css', '.js':'text/javascript', '.svg':'image/svg+xml'};
    res.writeHead(200, {'Content-Type':mime[path.extname(file)] || 'application/octet-stream'});
    fs.createReadStream(file).pipe(res);
  });
  await new Promise(resolve => server.listen(0, '127.0.0.1', resolve));
  let browser;
  try {
    browser = await chromium.launch({executablePath:process.argv[3], headless:true});
    const page = await browser.newPage({viewport:{width:1440,height:1000}});
    const errors = [];
    page.on('pageerror', e => errors.push(e.message));
    page.on('console', msg => { if (msg.type()==='error') errors.push(msg.text()); });
    const base = 'http://127.0.0.1:' + server.address().port;
    await page.goto(base + '/literature-review.html');
    const cards = page.locator('#results article');
    await page.waitForFunction(() => document.querySelector('#count')?.textContent==='250 of 250 papers');
    assert.equal(await cards.count(), 250);
    const notice = page.locator('body > aside').first();
    assert.match(await notice.innerText(), /210 scoped tool families/);
    assert.equal(await page.locator('#gctb-history').evaluate(n => n.open), false);
    await page.locator('#tools-tab').click();
    for (const [filter,count] of [['upstream-adapter-validated',172],['native-subset-validated',38],['missing',227]]) {
      await page.locator('#coverage').selectOption(filter);
      assert.equal(await cards.count(), count);
    }
    await page.locator('#coverage').selectOption('upstream-adapter-validated');
    await page.locator('#query').fill('SBayesR');
    assert.equal(await cards.filter({has:page.getByRole('heading',{name:'SBayesR (3 papers)'})}).count(), 1);
    await page.locator('#coverage').selectOption('');
    await page.locator('#papers-tab').click();
    for (const [id,doi,model,reported,available] of [
      ['P140','10.1038/s41588-025-02391-z','SBayesR','2.05beta_Linux','2.05beta'],
      ['P141','10.1038/s41588-026-02705-9','SBayesRC','unreported','2.5.5'],
      ['P240','10.1016/j.ajhg.2026.02.011','SBayesR','unreported','2.05beta']]) {
      await page.locator('#query').fill(doi);
      assert.equal(await cards.count(),1);
      const row = page.locator('#'+id+' tr').filter({hasText:'Reported GCTB edition'});
      assert.equal(await row.count(),1);
      assert.equal(await row.locator('td').first().innerText(),[model,'Reported GCTB edition: '+reported,'Available runtime: '+available].join('\n'));
      assert.match(await row.innerText(), /upstream-adapter-validated/);
      await row.locator('summary').first().click();
      assert.match(await row.innerText(), /methods/i);
    }
    await page.screenshot({path:path.join(output,'catalog.png')});
    await page.setViewportSize({width:390,height:844});
    await page.emulateMedia({colorScheme:'dark'});
    await page.goto(base+'/literature-warnings.html');
    assert.equal(await page.locator('body > aside').first().getAttribute('id'),'gctb-scoring-notice');
    const actions = page.locator('#gctb-scoring-notice [data-current-actions]');
    const text = await actions.innerText();
    for (const expected of [/Exit 3/,/Exit 2/,/mixture-count/,/undefined annotation SD/,/weights-only/]) assert.match(text, expected);
    assert.ok(await actions.isVisible());
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth+1));
    await page.screenshot({path:path.join(output,'warnings.png')});
    assert.deepEqual(errors,[]);
    console.log('Passed browser checks on 250 papers, family filters, three GCTB paper editions and mobile warnings with '+await browser.version());
  } finally {
    try { if (browser) await browser.close(); }
    finally { await new Promise(resolve => server.close(resolve)); }
  }
}
run().catch(err => { console.error(err); process.exitCode=1; });
