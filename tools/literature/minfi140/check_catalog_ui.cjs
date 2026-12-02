// Render complete catalog populations, distinct minfi paper roles and remedies.
const assert=require('assert/strict'),fs=require('fs'),http=require('http'),path=require('path'),crypto=require('crypto');
const {chromium}=require(path.join(process.argv[2],'playwright'));
const root=path.resolve(__dirname,'../../..'),site=path.join(root,'site'),out=path.resolve(process.argv[4]);
fs.mkdirSync(out,{recursive:false});
const pin=file=>({bytes:fs.statSync(file).size,sha256:crypto.createHash('sha256').update(fs.readFileSync(file)).digest('hex')});
const server=http.createServer((req,res)=>{
 if(req.url==='/favicon.ico'){res.writeHead(204).end();return;}
 let target;try{target=path.resolve(site,'.'+decodeURIComponent(new URL(req.url,'http://localhost').pathname));}catch{res.writeHead(400).end();return;}
 if(!target.startsWith(site+path.sep)||!fs.existsSync(target)||!fs.statSync(target).isFile()){res.writeHead(404).end();return;}
 res.writeHead(200,{'Content-Type':({'.html':'text/html; charset=utf-8','.js':'text/javascript; charset=utf-8','.css':'text/css','.svg':'image/svg+xml'})[path.extname(target)]||'application/octet-stream'});fs.createReadStream(target).pipe(res);
});
(async()=>{
 await new Promise(resolve=>server.listen(0,'127.0.0.1',resolve));let browser;
 const checks=[],errors=[],screenshots=[],paperToolLabels={};
 try{
  browser=await chromium.launch({executablePath:process.argv[3],headless:true});const page=await browser.newPage({viewport:{width:1440,height:1000}});
  page.on('pageerror',e=>errors.push(e.message));page.on('console',m=>{if(m.type()==='error')errors.push(m.text());});
  const url=`http://127.0.0.1:${server.address().port}`;
  await page.goto(url+'/literature-review.html');await page.waitForFunction(()=>document.querySelector('#count')?.textContent==='250 of 250 papers');
  assert.equal(await page.locator('#results article').count(),250);assert.match(await page.locator('#overview').innerText(),/456 named tools.*2751 tool observations/);
  const notice=page.locator('#minfi-workflow-notice');
  for(const pattern of [/208 scoped families \(38 native,170 upstream\)/,/2100 reviewed uses and651 pending/,/229 missing labels/,/SKIP3\/exit3/,/FAIL2\/exit2/,/all2097 earlier reviews/])assert.match(await notice.textContent(),pattern);
  assert.equal(await page.locator('body > aside').first().getAttribute('id'),'minfi-workflow-notice');
  const history=page.locator('#minfi-history');assert.equal(await history.evaluate(n=>n.open),false);await history.locator(':scope > summary').click();assert.ok(await page.locator('#bolt-lmm-workflow-notice').isVisible());await history.locator(':scope > summary').click();
  checks.push('All250 papers and current208-family counts render; minfi remedies precede collapsed intact catalog history');
  await page.screenshot({path:path.join(out,'catalog-desktop.png')});screenshots.push('catalog-desktop.png');
  await page.locator('#tools-tab').click();await page.locator('#coverage').selectOption('upstream-adapter-validated');assert.equal(await page.locator('#results article').count(),170);await page.locator('#query').fill('minfi');
  const tool=page.locator('#results article').filter({has:page.getByRole('heading',{name:/^minfi \(3 papers\)$/})});assert.equal(await tool.count(),1);
  for(const pattern of [/24 original production\/replay jobs/,/all available source accessors/,/does not independently refit/,/maintainer-supported serial/,/add no helper\/native family credit/])assert.match(await tool.innerText(),pattern);
  await page.locator('#query').fill('');await page.locator('#coverage').selectOption('method-overlap');assert.equal(await page.locator('#results article').count(),6);await page.locator('#query').fill('minfi');assert.equal(await page.locator('#results article').filter({has:page.getByRole('heading',{name:/^minfi /})}).count(),0);
  await page.locator('#query').fill('');await page.locator('#coverage').selectOption('missing');assert.equal(await page.locator('#results article').count(),229);
  checks.push('minfi is one upstream family;170 upstream,6 remaining method overlaps and229 missing labels match complete inventory');
  await page.locator('#coverage').selectOption('');await page.locator('#papers-tab').click();
  for(const [doi,edition,patterns] of [
   ['10.1038/s41588-025-02419-4','1.40.0',[/Noob/,/quantile function.*unreported/,/not an inferred author function chain/]],
   ['10.1016/j.ajhg.2024.11.012',null,[/whole-cohort/,/p<0.02/,/call rates<95%/,/edition.*unreported/]],
   ['10.1016/j.ajhg.2024.10.017',null,[/functional normalization/,/p<0.001/,/without reversing/,/71 samples\/678267/]]]){
   await page.locator('#query').fill(doi);assert.equal(await page.locator('#results article').count(),1);
   const row=page.locator('#results tbody tr').filter({has:page.locator('td:first-child').filter({hasText:/^minfi/})});assert.equal(await row.count(),1);
   paperToolLabels[doi]=await row.locator('td:first-child').innerText();assert.match(paperToolLabels[doi],edition?/^minfi\s+reported 1\.40\.0$/:/^minfi$/);
   for(const pattern of [/Current selected workflow:/,/upstream-adapter-validated/,...patterns])assert.match(await row.innerText(),pattern);
   assert.equal(await row.locator('details.source-review-history').count(),1);await row.locator('details.source-review-history > summary').click();assert.match(await row.innerText(),/Historical source-review implementation note \(retained\)/);await row.locator('details.source-review-history > summary').click();
   await row.locator('td:nth-child(2) > details > summary').click();assert.match(await row.innerText(),/Methods/);
  }
  checks.push('Three distinct minfi roles preserve reported/unreported editions, full supporting methods and literal QC directions');
  await page.locator('#tools-tab').click();await page.locator('#query').fill('');await page.locator('#coverage').selectOption('native-subset-validated');assert.equal(await page.locator('#results article').count(),38);
  await page.locator('#coverage').selectOption('upstream-adapter-validated');await page.locator('#query').fill('BOLT-LMM');const previous=page.locator('#results article').filter({has:page.getByRole('heading',{name:/^BOLT-LMM \(3 papers\)$/})});assert.equal(await previous.count(),1);assert.match(await previous.innerText(),/P132 edition and exact flags remain unreported/);
  checks.push('All38 native families and the preceding BOLT-LMM family and its unreported-edition limitation remain available');
  await page.setViewportSize({width:390,height:844});await page.emulateMedia({colorScheme:'dark'});await page.evaluate(()=>scrollTo(0,0));assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),'Catalog mobile overflow');
  const themeLabel=await page.locator('site-header label > span.skip-link').boundingBox();assert.ok(themeLabel&&themeLabel.width<=1&&themeLabel.height<=1,'Accessible theme label must not overlay catalog history');
  const actions=await notice.locator('[data-current-actions]').boundingBox();assert.ok(actions&&actions.y>=0&&actions.y+actions.height<844,'Current required actions must appear in the first mobile viewport');
  await page.screenshot({path:path.join(out,'catalog-mobile-dark.png')});screenshots.push('catalog-mobile-dark.png');checks.push('Mobile dark catalog has no horizontal overflow and displays exact-runtime, skip and failure remedies first');
  await page.goto(url+'/literature-warnings.html');const warning=page.locator('#minfi-workflow-notice');for(const pattern of [/SKIP3\/exit3/,/FAIL2\/exit2/,/supported serial/,/--replay-original/,/Analysis never downloads or installs/,/WARNINGS.md/,/FAILURE.json/,/No silent edition\/provider fallback/])assert.match(await warning.textContent(),pattern);
  assert.equal(await page.locator('#minfi-history').evaluate(n=>n.open),false);const box=await warning.locator('[data-current-actions]').boundingBox();assert.ok(box&&box.y>=0&&box.y+box.height<844,'Warning remedies must appear in the first mobile viewport');assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),'Warnings mobile overflow');
  await page.screenshot({path:path.join(out,'warnings-mobile-dark.png')});screenshots.push('warnings-mobile-dark.png');checks.push('Mobile warnings show actionable SKIP3/FAIL2 and explicit serial-provider remedies before collapsed history');
  assert.deepEqual(errors,[]);const names=['site/literature-review.html','site/literature-warnings.html','tools/literature/minfi140/check_catalog_ui.cjs'];
  const report={status:'PASS_RENDERED_MINFI_CATALOG_PRIMARY_ROLES_AND_CURRENT_REMEDIES',browser:await browser.version(),checks,screenshots,paper_tool_labels:paperToolLabels,console_errors:errors,source_files:Object.fromEntries(names.map(n=>[n,pin(path.join(root,n))])),original_runtime_reexecuted:false,new_family_credit:0,whole_goal_complete:false};
  fs.writeFileSync(path.join(out,'UI-VALIDATION.json'),JSON.stringify(report,null,2)+'\n');console.log(JSON.stringify(report));
 }finally{if(browser)await browser.close();await new Promise(resolve=>server.close(resolve));}
})().catch(error=>{console.error(error);process.exitCode=1;});
