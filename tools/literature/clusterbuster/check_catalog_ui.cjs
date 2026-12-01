// Exercise live catalog filtering, primary roles, historical notes and visible remedies.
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
    const notice = page.locator('#clusterbuster-workflow-notice');
    for (const pattern of [/205 scoped families \(38 native,167 upstream\)/, /2091 reviewed uses and 660 pending/, /230 missing labels/, /SKIP3\/exit3/, /FAIL2\/exit2/, /all 2089 earlier reviews/]) assert.match(await notice.textContent(), pattern);
    assert.equal(await page.locator('body > aside').first().getAttribute('id'), 'clusterbuster-workflow-notice');
    const history = page.locator('#clusterbuster-history');
    assert.equal(await history.evaluate(node => node.open), false);
    await history.locator(':scope > summary').click();
    assert.ok(await page.locator('#genomic-shap-workflow-notice').isVisible());
    await history.locator(':scope > summary').click();
    checks.push('All250 papers and current205-family totals render; Cluster-Buster remedies appear before collapsed history');
    await page.screenshot({ path: path.join(out, 'catalog-desktop.png') }); screenshots.push('catalog-desktop.png');
    await page.locator('#tools-tab').click();
    await page.locator('#coverage').selectOption('upstream-adapter-validated');
    assert.equal(await page.locator('#results article').count(), 167);
    await page.locator('#query').fill('Cluster-Buster');
    const tool = page.locator('#results article').filter({ has: page.getByRole('heading', { name: /^Cluster-Buster \(3 papers\)$/ }) });
    assert.equal(await tool.count(), 1);
    for (const pattern of [/grouped-PWM HMM/, /three-significant-digit/, /64-group\/512-matrix\/128-sequence/, /no extra family credit/i]) assert.match(await tool.innerText(), pattern);
    await page.locator('#query').fill(''); await page.locator('#coverage').selectOption('missing');
    assert.equal(await page.locator('#results article').count(), 230);
    await page.locator('#query').fill('Cluster-Buster'); assert.equal(await page.locator('#results article').count(), 0);
    checks.push('Cluster-Buster is one three-paper upstream family;167 upstream and230 missing filters agree with the whole inventory');
    await page.locator('#coverage').selectOption(''); await page.locator('#papers-tab').click();
    const papers = [['10.1038/s41586-023-06823-w', /49,504 PWMs in 8,045 groups/],
      ['10.1038/s41586-023-06805-y', /NES > 3 is an enrichment rule, not a Cluster-Buster score cutoff/],
      ['10.1038/s41586-023-06936-2', /reported -c 0 -m 3/]];
    for (const [doi, scope] of papers) {
      await page.locator('#query').fill(doi); assert.equal(await page.locator('#results article').count(), 1);
      const row = page.locator('#results tbody tr').filter({ has: page.locator('td:first-child').filter({ hasText: /^Cluster-Buster$/ }) });
      assert.equal(await row.count(), 1);
      const text = await row.innerText();
      assert.match(text, /Current selected workflow:/); assert.match(text, /upstream-adapter-validated/);
      assert.match(text, scope); assert.match(text, /edition.*unreported/);
      assert.equal(await row.locator('details.source-review-history').count(), 1);
      await row.locator('details.source-review-history > summary').click();
      assert.match(await row.innerText(), /Historical source-review implementation note \(retained\)/);
      if (doi.endsWith('06805-y')) assert.match(await row.innerText(), /bundled scanner and motif references require dedicated integration/);
      await row.locator('details.source-review-history > summary').click();
      await row.locator('td:nth-child(2) > details > summary').click();
      assert.match(await row.innerText(), /Methods/);
    }
    checks.push('All three paper rows expose current original-scanner availability, reported settings, remaining dependencies and intact evidence/history');
    const neural = page.locator('#results tbody tr').filter({ has: page.locator('td:first-child').filter({ hasText: /^SHAP$/ }) });
    assert.match(await neural.innerText(), /250/); assert.doesNotMatch(await neural.innerText(), /Original genomic fork workflow available/);
    assert.equal(await neural.locator('details.source-review-history').count(), 0);
    checks.push('P065 neural-background SHAP remains pending independently of its now-available Cluster-Buster scan');
    await page.locator('#tools-tab').click(); await page.locator('#query').fill('');
    await page.locator('#coverage').selectOption('native-subset-validated');
    assert.equal(await page.locator('#results article').count(), 38);
    await page.locator('#query').fill('SHAP');
    const shap = page.locator('#results article').filter({ has: page.getByRole('heading', { name: /^SHAP \(7 papers\)$/ }) });
    assert.equal(await shap.count(), 1); assert.match(await shap.innerText(), /Original AvantiShri genomic/);
    for (const [doi, count] of [['10.1038/s41586-023-06905-9', 'ten'], ['10.1038/s41588-026-02729-1', 'six']]) {
      await page.locator('#coverage').selectOption(''); await page.locator('#papers-tab').click(); await page.locator('#query').fill(doi);
      const row = page.locator('#results tbody tr').filter({ has: page.locator('td:first-child').filter({ hasText: /^SHAP$/ }) });
      assert.match(await row.innerText(), /Original genomic fork workflow available/); assert.match(await row.innerText(), new RegExp('all ' + count));
    }
    checks.push('All38 native families and both existing complete ten/six-result genomic SHAP paper workflows remain available');
    await page.setViewportSize({ width: 390, height: 844 }); await page.emulateMedia({ colorScheme: 'dark' });
    await page.evaluate(() => window.scrollTo(0, 0));
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth + 1), 'Mobile overflow');
    assert.ok(await notice.isVisible());
    const actions = await notice.locator('[data-current-actions]').boundingBox();
    assert.ok(actions && actions.y >= 0 && actions.y + actions.height < 844, 'Required actions must be visible in the first mobile viewport');
    await page.screenshot({ path: path.join(out, 'catalog-mobile-dark.png') }); screenshots.push('catalog-mobile-dark.png');
    await page.goto(url + '/literature-warnings.html');
    const warning = page.locator('#clusterbuster-workflow-notice');
    for (const pattern of [/SKIP3\/exit3/, /FAIL2\/exit2/, /--replay-original/, /Analysis never downloads or installs/, /WARNINGS.md/, /FAILURE.json/]) assert.match(await warning.textContent(), pattern);
    assert.equal(await page.locator('#clusterbuster-history').evaluate(node => node.open), false);
    const warningActions = await warning.locator('[data-current-actions]').boundingBox();
    assert.ok(warningActions && warningActions.y + warningActions.height < 844);
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth + 1));
    await page.screenshot({ path: path.join(out, 'warnings-mobile-dark.png') }); screenshots.push('warnings-mobile-dark.png');
    checks.push('Mobile dark catalog/warnings have no horizontal overflow; required refusal remedies are visible before collapsed history');
    assert.deepEqual(errors, []);
    const names = ['site/literature-review.html', 'site/literature-warnings.html', 'tools/literature/clusterbuster/check_catalog_ui.cjs'];
    const record = { status: 'PASS_RENDERED_CLUSTERBUSTER_CATALOG_PRIMARY_ROLES_AND_CURRENT_REMEDIES', browser: await browser.version(), checks,
      screenshots, console_errors: errors, source_files: Object.fromEntries(names.map(name => [name, pin(path.join(root, name))])),
      original_runtime_reexecuted: false, new_family_credit: 0, whole_goal_complete: false };
    fs.writeFileSync(path.join(out, 'UI-VALIDATION.json'), JSON.stringify(record, null, 2) + '\n');
    console.log(JSON.stringify(record));
  } finally {
    if (browser) await browser.close();
    await new Promise(resolve => server.close(resolve));
  }
})().catch(error => { console.error(error); process.exitCode = 1; });
