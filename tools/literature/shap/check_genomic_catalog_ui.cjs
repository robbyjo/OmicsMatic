// Exercise current role availability, preserved historical notes and catalog filters.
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
    page.on('pageerror', error => errors.push(error.message));
    await page.goto(url + '/literature-review.html');
    await page.waitForFunction(() => document.querySelector('#count')?.textContent === '250 of 250 papers');
    assert.equal(await page.locator('#results article').count(), 250);
    assert.match(await page.locator('#overview').innerText(), /456 named tools.*2751 tool observations/);
    const notice = page.locator('#genomic-shap-workflow-notice');
    const noticeText = await notice.textContent();
    for (const pattern of [/204 scoped families \(38 native,166 upstream\)/, /No family, observation or review count increases/, /SKIP3\/exit3/, /FAIL2\/exit2/, /P065 backgrounds of 250 genomic regions/, /Earlier notices below are retained history/]) assert.match(noticeText, pattern);
    assert.equal(await page.locator('body > aside').first().getAttribute('id'), 'genomic-shap-workflow-notice');
    const history = page.locator('#genomic-shap-history');
    assert.equal(await history.evaluate(node => node.open), false);
    await history.locator(':scope > summary').click();
    assert.ok(await page.locator('#shap-workflow-notice').isVisible());
    await history.locator(':scope > summary').click();
    checks.push('All250 papers, current overview and unchanged family counts render; genomic warning/actions are the first notice');
    await page.screenshot({ path: path.join(out, 'catalog-desktop.png') }); screenshots.push('catalog-desktop.png');
    await page.locator('#tools-tab').click();
    await page.locator('#coverage').selectOption('native-subset-validated');
    assert.equal(await page.locator('#results article').count(), 38);
    await page.locator('#query').fill('SHAP');
    const shap = page.locator('#results article').filter({ has: page.getByRole('heading', { name: /^SHAP \(7 papers\)$/ }) });
    assert.equal(await shap.count(), 1);
    const toolText = await shap.innerText();
    for (const pattern of [/tree-path-dependent/, /Original AvantiShri genomic/, /578544/, /241872/, /no new family credit/]) assert.match(toolText, pattern);
    checks.push('The single seven-paper SHAP family exposes both operations while the native-family filter remains38');
    await page.locator('#coverage').selectOption('missing');
    for (const name of ['SHAPMAT', 'kernelshap', 'shap-hypetune']) {
      await page.locator('#query').fill(name);
      const card = page.locator('#results article').filter({ has: page.getByRole('heading', { name: new RegExp('^' + name + ' \\(1 paper\\)$') }) });
      assert.equal(await card.count(), 1); assert.match(await card.innerText(), /missing/);
    }
    checks.push('Background-wrapper, R and feature-selection packages remain pending under the missing filter');
    await page.locator('#coverage').selectOption(''); await page.locator('#papers-tab').click();
    for (const [doi, count] of [['10.1038/s41586-023-06905-9', 'ten'], ['10.1038/s41588-026-02729-1', 'six']]) {
      await page.locator('#query').fill(doi); assert.equal(await page.locator('#results article').count(), 1);
      const row = page.locator('#results tbody tr').filter({ has: page.locator('td:first-child').filter({ hasText: /^SHAP$/ }) });
      assert.equal(await row.count(), 1);
      const text = await row.innerText();
      assert.match(text, /Current selected workflow:/); assert.match(text, /Original genomic fork workflow available/);
      assert.match(text, new RegExp('all ' + count)); assert.match(text, /explicit/);
      assert.equal(await row.locator('details.source-review-history').count(), 1);
      await row.locator('details.source-review-history > summary').click();
      assert.match(await row.innerText(), /Historical source-review implementation note \(retained\)/);
      await row.locator('details.source-review-history > summary').click();
    }
    checks.push('P067/P138 show available full ten/six-result workflows and explicit choices; original review notes stay accessible as history');
    await page.locator('#query').fill('10.1038/s41586-023-06936-2');
    assert.equal(await page.locator('#results article').count(), 1);
    const pending = page.locator('#results tbody tr').filter({ has: page.locator('td:first-child').filter({ hasText: /^SHAP$/ }) });
    assert.match(await pending.innerText(), /250/); assert.equal(await pending.locator('details.source-review-history').count(), 0);
    assert.doesNotMatch(await pending.innerText(), /Original genomic fork workflow available/);
    checks.push('P065 retains its distinct250-region background and receives no substituted genomic-shuffle availability');
    await page.setViewportSize({ width: 390, height: 844 }); await page.emulateMedia({ colorScheme: 'dark' });
    await page.evaluate(() => window.scrollTo(0, 0));
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth + 1), 'Mobile overflow');
    assert.ok(await notice.isVisible());
    const actions = await notice.locator('[data-current-actions]').boundingBox();
    assert.ok(actions && actions.y >= 0 && actions.y + actions.height < 844, 'Required actions are not visible in the first mobile viewport');
    await page.screenshot({ path: path.join(out, 'catalog-mobile-dark.png') }); screenshots.push('catalog-mobile-dark.png');
    await page.goto(url + '/literature-warnings.html');
    const warningText = await page.locator('#genomic-shap-workflow-notice').textContent();
    for (const pattern of [/SKIP3\/exit3/, /FAIL2\/exit2/, /--replay-original/, /analysis never downloads or installs/]) assert.match(warningText, pattern);
    await page.screenshot({ path: path.join(out, 'warnings-mobile-dark.png') }); screenshots.push('warnings-mobile-dark.png');
    checks.push('Mobile dark layout has no horizontal overflow; warning page exposes original-runtime remedies and replay semantics');
    assert.deepEqual(errors, []);
    const names = ['site/literature-review.html', 'site/literature-warnings.html', 'tools/literature/shap/check_genomic_catalog_ui.cjs'];
    const record = { status: 'PASS_RENDERED_GENOMIC_SHAP_CATALOG_AND_CURRENT_ROLE_COVERAGE', browser: await browser.version(), checks,
      screenshots, console_errors: errors, source_files: Object.fromEntries(names.map(name => [name, pin(path.join(root, name))])),
      original_runtime_reexecuted: false, new_family_credit: 0, whole_goal_complete: false };
    fs.writeFileSync(path.join(out, 'UI-VALIDATION.json'), JSON.stringify(record, null, 2) + '\n');
    console.log(JSON.stringify(record));
  } finally {
    if (browser) await browser.close();
    await new Promise(resolve => server.close(resolve));
  }
})().catch(error => { console.error(error); process.exitCode = 1; });
