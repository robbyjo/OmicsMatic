// Render the current catalog, inspect SHAP/provider roles and exercise filters.
const assert = require('assert/strict');
const fs = require('fs');
const http = require('http');
const path = require('path');
const crypto = require('crypto');
const { chromium } = require(path.join(process.argv[2], 'playwright'));
const root = path.resolve(__dirname, '../../..');
const site = path.join(root, 'site');
const out = path.resolve(process.argv[4]);
fs.mkdirSync(out, { recursive: false });
const pin = file => ({ bytes: fs.statSync(file).size, sha256: crypto.createHash('sha256').update(fs.readFileSync(file)).digest('hex') });
const server = http.createServer((req, res) => {
  let target;
  try { target = path.resolve(site, '.' + decodeURIComponent(new URL(req.url, 'http://localhost').pathname)); }
  catch { res.writeHead(400).end(); return; }
  if (!target.startsWith(site + path.sep) || !fs.existsSync(target) || !fs.statSync(target).isFile()) { res.writeHead(404).end(); return; }
  const type = { '.html': 'text/html; charset=utf-8', '.js': 'text/javascript; charset=utf-8', '.css': 'text/css' }[path.extname(target)] || 'application/octet-stream';
  res.writeHead(200, { 'Content-Type': type }); fs.createReadStream(target).pipe(res);
});

(async () => {
  await new Promise(resolve => server.listen(0, '127.0.0.1', resolve));
  const url = `http://127.0.0.1:${server.address().port}`;
  let browser;
  const checks = [], errors = [], screenshots = [];
  try {
    browser = await chromium.launch({ executablePath: process.argv[3], headless: true });
    const page = await browser.newPage({ viewport: { width: 1440, height: 1000 } });
    page.on('pageerror', e => errors.push(e.message));
    await page.goto(url + '/literature-review.html');
    await page.waitForFunction(() => document.querySelector('#count')?.textContent === '250 of 250 papers');
    assert.equal(await page.locator('#results article').count(), 250);
    assert.match(await page.locator('#overview').innerText(), /456 named tools.*2751 tool observations/);
    const notice = page.locator('#shap-workflow-notice');
    assert.match(await notice.innerText(), /204 scoped families \(38 native,166 upstream\)/);
    assert.match(await notice.innerText(), /SKIP3\/exit3/); assert.match(await notice.innerText(), /FAIL2\/exit2/);
    checks.push('All250 papers, current overview, scoped family counts and prominent failure actions render');
    await page.screenshot({ path: path.join(out, 'catalog-desktop.png') }); screenshots.push('catalog-desktop.png');
    await page.locator('#tools-tab').click();
    await page.locator('#coverage').selectOption('native-subset-validated');
    assert.equal(await page.locator('#results article').count(), 38);
    await page.locator('#query').fill('SHAP');
    const shap = page.locator('#results article').filter({ has: page.getByRole('heading', { name: /^SHAP \(7 papers\)$/ }) });
    assert.equal(await shap.count(), 1); assert.match(await shap.innerText(), /tree-path-dependent/);
    assert.match(await shap.innerText(), /29172/); assert.match(await shap.innerText(), /require Java only/);
    checks.push('Native filter shows38 families and the seven-paper SHAP label exposes its exact qualified component');
    await page.locator('#coverage').selectOption('missing');
    for (const name of ['SHAPMAT', 'kernelshap', 'shap-hypetune']) {
      await page.locator('#query').fill(name);
      const card = page.locator('#results article').filter({ has: page.getByRole('heading', { name: new RegExp('^' + name + ' \\(1 paper\\)$') }) });
      assert.equal(await card.count(), 1, name); assert.match(await card.innerText(), /missing/);
    }
    checks.push('All three separately named packages remain visible under the missing-workflow filter');
    await page.locator('#coverage').selectOption(''); await page.locator('#papers-tab').click();
    for (const [doi, patterns] of [
      ['10.1016/j.ajhg.2026.05.014', [/R kernelshap/, /500/, /250/, /mean model-predicted risk/]],
      ['10.1038/s41588-026-02692-x', [/SHAPMAT/, /sklearn1.2.2/, /data=X/, /background/]],
      ['10.1038/s41586-023-06905-9', [/DeepExplainer/, /100 dinucleotide-shuffled/, /ten cross-validation/]],
      ['10.1016/j.ajhg.2026.02.011', [/TreeExplainer/, /not specified/, /explicit source profile/]]
    ]) {
      await page.locator('#query').fill(doi); assert.equal(await page.locator('#results article').count(), 1);
      const text = await page.locator('#results').innerText();
      for (const pattern of patterns) assert.match(text, pattern);
    }
    checks.push('R, background-wrapper, genomic-fork and explicit native-profile roles render without provider substitution');
    await page.setViewportSize({ width: 390, height: 844 }); await page.emulateMedia({ colorScheme: 'dark' });
    await page.evaluate(() => window.scrollTo(0, 0));
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth + 1), 'Mobile page overflows');
    assert.ok(await notice.isVisible());
    await page.screenshot({ path: path.join(out, 'catalog-mobile-dark.png') }); screenshots.push('catalog-mobile-dark.png');
    await page.goto(url + '/literature-warnings.html');
    const warnings = await page.locator('#shap-workflow-notice').innerText();
    assert.match(warnings, /SKIP3\/exit3/); assert.match(warnings, /FAIL2\/exit2/); assert.match(warnings, /appropriate upstream operation/);
    await page.screenshot({ path: path.join(out, 'warnings-mobile-dark.png') }); screenshots.push('warnings-mobile-dark.png');
    checks.push('Mobile dark rendering and warning page retain recovery actions');
    assert.deepEqual(errors, []);
    const names = ['site/literature-review.html', 'site/literature-warnings.html', 'tools/literature/shap/check_catalog_ui.cjs'];
    const record = { status: 'PASS_RENDERED_SHAP_CATALOG_AND_PROVIDER_FILTERS', browser: await browser.version(), checks,
      screenshots, console_errors: errors, source_files: Object.fromEntries(names.map(name => [name, pin(path.join(root, name))])),
      original_runtime_reexecuted: false, whole_goal_complete: false };
    fs.writeFileSync(path.join(out, 'UI-VALIDATION.json'), JSON.stringify(record, null, 2) + '\n');
    console.log(JSON.stringify(record));
  } finally {
    if (browser) await browser.close();
    await new Promise(resolve => server.close(resolve));
  }
})().catch(error => { console.error(error); process.exitCode = 1; });
