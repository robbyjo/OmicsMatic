// Render complete catalog populations, distinct Azimuth paper roles and remedies.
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
  browser=await chromium.launch({executablePath:process.argv[3],headless:true,args:['--disable-gpu']});const page=await browser.newPage({viewport:{width:1440,height:1000}});
  page.on('pageerror',e=>errors.push(e.message));page.on('console',m=>{if(m.type()==='error')errors.push(m.text());});
  const url=`http://127.0.0.1:${server.address().port}`;
  await page.goto(url+'/literature-review.html');await page.waitForFunction(()=>document.querySelector('#count')?.textContent==='250 of 250 papers');
  assert.equal(await page.locator('#results article').count(),250);assert.match(await page.locator('#overview').innerText(),/456 named tools.*2751 tool observations/);
  const notice=page.locator('#azimuth-workflow-notice');
  for(const pattern of [/209 scoped families \(38 native,171 upstream\)/,/2100 reviewed uses and651 pending/,/228 missing labels/,/SKIP3\/exit3/,/FAIL2\/exit2/,/all2100 existing reviews remain byte-identical/])assert.match(await notice.textContent(),pattern);
  assert.equal(await page.locator('body > aside').first().getAttribute('id'),'azimuth-workflow-notice');
  const history=page.locator('#azimuth-history');assert.equal(await history.evaluate(n=>n.open),false);await history.locator(':scope > summary').click();assert.ok(await page.locator('#minfi-workflow-notice').isVisible());await history.locator(':scope > summary').click();
  checks.push('All250 papers and current209-family counts render; Azimuth remedies precede collapsed intact catalog history');
  await page.screenshot({path:path.join(out,'catalog-desktop.png')});screenshots.push('catalog-desktop.png');
  await page.locator('#tools-tab').click();await page.locator('#coverage').selectOption('upstream-adapter-validated');assert.equal(await page.locator('#results article').count(),171);await page.locator('#query').fill('Azimuth');
  const tool=page.locator('#results article').filter({has:page.getByRole('heading',{name:/^Azimuth \(3 papers\)$/})});assert.equal(await tool.count(),1);
  for(const pattern of [/Six original whole-query jobs/,/all669818 query-cell instances/,/do not independently fit/,/1246 ranked rows/,/no native\/helper or primary-review credit/])assert.match(await tool.innerText(),pattern);
  await page.locator('#query').fill('');await page.locator('#coverage').selectOption('method-overlap');assert.equal(await page.locator('#results article').count(),6);await page.locator('#query').fill('Azimuth');assert.equal(await page.locator('#results article').filter({has:page.getByRole('heading',{name:/^Azimuth /})}).count(),0);
  await page.locator('#query').fill('');await page.locator('#coverage').selectOption('missing');assert.equal(await page.locator('#results article').count(),228);
  checks.push('Azimuth is one upstream family;171 upstream,6 remaining method overlaps and228 missing labels match complete inventory');
  await page.locator('#coverage').selectOption('');await page.locator('#papers-tab').click();
  for(const [doi,patterns] of [
   ['10.1038/s41588-026-02741-5',[/Manual major\/fine annotation/,/edition.*unreported/,/Harmony/]],
   ['10.1016/j.ajhg.2025.11.009',[/liver1.0.0/,/272867-cell pre-QC software control/,/decontamination/]],
   ['10.1016/j.ajhg.2026.04.003',[/300 ranked rows\/215 unique genes/,/Seurat4.4.0 is adjacent/,/enrichment/]]]){
   await page.locator('#query').fill(doi);assert.equal(await page.locator('#results article').count(),1);
   const row=page.locator('#results tbody tr').filter({has:page.locator('td:first-child').filter({hasText:/^Azimuth/})});assert.equal(await row.count(),1);
   paperToolLabels[doi]=await row.locator('td:first-child').innerText();assert.match(paperToolLabels[doi],/^Azimuth$/);
   for(const pattern of [/Current selected workflow:/,/upstream-adapter-validated/,...patterns])assert.match(await row.innerText(),pattern);
   assert.equal(await row.locator('details.source-review-history').count(),1);await row.locator('details.source-review-history > summary').click();assert.match(await row.innerText(),/Historical source-review implementation note \(retained\)/);await row.locator('details.source-review-history > summary').click();
   await row.locator('td:nth-child(2) > details > summary').click();assert.match(await row.innerText(),/methods/i);
  }
  checks.push('Three distinct Azimuth roles preserve unreported editions and raw notes; adjacent Seurat edition remains separate');
  await page.locator('#tools-tab').click();await page.locator('#query').fill('');await page.locator('#coverage').selectOption('native-subset-validated');assert.equal(await page.locator('#results article').count(),38);
  await page.locator('#coverage').selectOption('upstream-adapter-validated');await page.locator('#query').fill('BOLT-LMM');const previous=page.locator('#results article').filter({has:page.getByRole('heading',{name:/^BOLT-LMM \(3 papers\)$/})});assert.equal(await previous.count(),1);assert.match(await previous.innerText(),/P132 edition and exact flags remain unreported/);
  checks.push('All38 native families and the preceding BOLT-LMM family and its unreported-edition limitation remain available');
  await page.setViewportSize({width:390,height:844});await page.emulateMedia({colorScheme:'dark'});await page.evaluate(()=>scrollTo(0,0));assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),'Catalog mobile overflow');
  const themeLabel=await page.locator('site-header label > span.skip-link').boundingBox();assert.ok(themeLabel&&themeLabel.width<=1&&themeLabel.height<=1,'Accessible theme label must not overlay catalog history');
  const actions=await notice.locator('[data-current-actions]').boundingBox();assert.ok(actions&&actions.y>=0&&actions.y+actions.height<844,'Current required actions must appear in the first mobile viewport');
  await page.screenshot({path:path.join(out,'catalog-mobile-dark.png')});screenshots.push('catalog-mobile-dark.png');checks.push('Mobile dark catalog has no horizontal overflow and displays exact-runtime/network, skip and failure remedies first');
  await page.goto(url+'/literature-warnings.html');const warning=page.locator('#azimuth-workflow-notice');for(const pattern of [/SKIP3\/exit3/,/FAIL2\/exit2/,/allow_reference_network:true/,/--replay-original/,/Analysis never installs software/,/WARNINGS.md\/FAILURE.json/,/No custom gene repair/,/Keep local WSL disabled/])assert.match(await warning.textContent(),pattern);
  assert.equal(await page.locator('#azimuth-history').evaluate(n=>n.open),false);const box=await warning.locator('[data-current-actions]').boundingBox();assert.ok(box&&box.y>=0&&box.y+box.height<844,'Warning remedies must appear in the first mobile viewport');assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),'Warnings mobile overflow');
  await page.screenshot({path:path.join(out,'warnings-mobile-dark.png')});screenshots.push('warnings-mobile-dark.png');checks.push('Mobile warnings show actionable SKIP3/FAIL2 and explicit provider/network remedies before collapsed history');
  assert.deepEqual(errors,[]);const names=['site/literature-review.html','site/literature-warnings.html','tools/literature/azimuth051/check_catalog_ui.cjs'];
  const report={status:'PASS_RENDERED_AZIMUTH_CATALOG_PRIMARY_ROLES_AND_CURRENT_REMEDIES',browser:await browser.version(),checks,screenshots,paper_tool_labels:paperToolLabels,console_errors:errors,source_files:Object.fromEntries(names.map(n=>[n,pin(path.join(root,n))])),original_runtime_reexecuted:false,new_family_credit:0,whole_goal_complete:false};
  fs.writeFileSync(path.join(out,'UI-VALIDATION.json'),JSON.stringify(report,null,2)+'\n');console.log(JSON.stringify(report));
 }finally{if(browser)await browser.close();await new Promise(resolve=>server.close(resolve));}
})().catch(error=>{console.error(error);process.exitCode=1;});
