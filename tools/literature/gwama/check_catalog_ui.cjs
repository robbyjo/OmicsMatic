// Render current GWAMA roles, complete counts and prominent version/refusal remedies.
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
  const notice=page.locator('#gwama-workflow-notice');
  for(const pattern of [/206 scoped families \(38 native,168 upstream\)/,/2094 reviewed uses and657 pending/,/230 missing labels/,/SKIP3\/exit3/,/FAIL2\/exit2/,/all2091 earlier reviews/])assert.match(await notice.textContent(),pattern);
  assert.equal(await page.locator('body > aside').first().getAttribute('id'),'gwama-workflow-notice');
  const history=page.locator('#gwama-history');assert.equal(await history.evaluate(n=>n.open),false);await history.locator(':scope > summary').click();assert.ok(await page.locator('#clusterbuster-workflow-notice').isVisible());await history.locator(':scope > summary').click();
  checks.push('All250 papers and current206-family counts render; GWAMA remedies precede collapsed intact catalog history');
  await page.screenshot({path:path.join(out,'catalog-desktop.png')});screenshots.push('catalog-desktop.png');
  await page.locator('#tools-tab').click();await page.locator('#coverage').selectOption('upstream-adapter-validated');assert.equal(await page.locator('#results article').count(),168);await page.locator('#query').fill('GWAMA');
  const tool=page.locator('#results article').filter({has:page.getByRole('heading',{name:/^GWAMA \(3 papers\)$/})});assert.equal(await tool.count(),1);
  for(const pattern of [/8836 input rows,12685 numeric cells/,/P128 explicitly reports2\.1/,/no extra family credit/i,/28 refusal checks/])assert.match(await tool.innerText(),pattern);
  await page.locator('#query').fill('');await page.locator('#coverage').selectOption('method-overlap');assert.equal(await page.locator('#results article').count(),7);await page.locator('#query').fill('GWAMA');assert.equal(await page.locator('#results article').filter({has:page.getByRole('heading',{name:/^GWAMA /})}).count(),0);
  await page.locator('#query').fill('');await page.locator('#coverage').selectOption('missing');assert.equal(await page.locator('#results article').count(),230);
  checks.push('GWAMA is one upstream family;168 upstream,7 remaining method overlaps and230 missing labels match complete inventory');
  await page.locator('#coverage').selectOption('');await page.locator('#papers-tab').click();
  for(const [doi,patterns] of [
   ['10.1038/s41588-025-02417-6',[/Selected2\.2\.2 matches/,/LDSC/,/0\.05\/261/,/MAF/]],
   ['10.1038/s41588-023-01569-7',[/without edition/,/METAL/,/at least two/]],
   ['10.1038/s41588-026-02722-8',[/SKIP3 for the reported historical GWAMA2\.1/,/Never infer2\.1 from current2\.2\.2/,/PRS/]]]){
   await page.locator('#query').fill(doi);assert.equal(await page.locator('#results article').count(),1);
   const row=page.locator('#results tbody tr').filter({has:page.locator('td:first-child').filter({hasText:/^GWAMA/})});assert.equal(await row.count(),1);paperToolLabels[doi]=await row.locator('td:first-child').innerText();
   for(const pattern of [/Current selected workflow:/,/upstream-adapter-validated/,...patterns])assert.match(await row.innerText(),pattern);
   assert.equal(await row.locator('details.source-review-history').count(),1);await row.locator('details.source-review-history > summary').click();assert.match(await row.innerText(),/Historical source-review implementation note \(retained\)/);await row.locator('details.source-review-history > summary').click();
   await row.locator('td:nth-child(2) > details > summary').click();assert.match(await row.innerText(),/Methods/);
  }
  checks.push('All three primary paper rows expose distinct roles, raw evidence, retained review notes and explicit P128 historical2.1 skip');
  await page.locator('#tools-tab').click();await page.locator('#query').fill('');await page.locator('#coverage').selectOption('native-subset-validated');assert.equal(await page.locator('#results article').count(),38);
  await page.locator('#coverage').selectOption('upstream-adapter-validated');await page.locator('#query').fill('Cluster-Buster');const scanner=page.locator('#results article').filter({has:page.getByRole('heading',{name:/^Cluster-Buster \(3 papers\)$/})});assert.equal(await scanner.count(),1);assert.match(await scanner.innerText(),/grouped-PWM HMM/);
  checks.push('All38 native families and previously qualified Cluster-Buster workflow remain available');
  await page.setViewportSize({width:390,height:844});await page.emulateMedia({colorScheme:'dark'});await page.evaluate(()=>scrollTo(0,0));assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),'Catalog mobile overflow');
  const actions=await notice.locator('[data-current-actions]').boundingBox();assert.ok(actions&&actions.y>=0&&actions.y+actions.height<844,'Current required actions must appear in the first mobile viewport');
  await page.screenshot({path:path.join(out,'catalog-mobile-dark.png')});screenshots.push('catalog-mobile-dark.png');checks.push('Mobile dark catalog has no horizontal overflow and displays historical-version and failure remedies first');
  await page.goto(url+'/literature-warnings.html');const warning=page.locator('#gwama-workflow-notice');for(const pattern of [/SKIP3\/exit3/,/FAIL2\/exit2/,/P128/,/--replay-original/,/Analysis never installs or downloads/,/WARNINGS.md/,/FAILURE.json/])assert.match(await warning.textContent(),pattern);
  assert.equal(await page.locator('#gwama-history').evaluate(n=>n.open),false);const box=await warning.locator('[data-current-actions]').boundingBox();assert.ok(box&&box.y>=0&&box.y+box.height<844,'Warning remedies must appear in the first mobile viewport');assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),'Warnings mobile overflow');
  await page.screenshot({path:path.join(out,'warnings-mobile-dark.png')});screenshots.push('warnings-mobile-dark.png');checks.push('Mobile warnings show actionable SKIP3/FAIL2 and P128 remedies before collapsed history');
  assert.deepEqual(errors,[]);const names=['site/literature-review.html','site/literature-warnings.html','tools/literature/gwama/check_catalog_ui.cjs'];
  const report={status:'PASS_RENDERED_GWAMA_CATALOG_PRIMARY_ROLES_AND_CURRENT_REMEDIES',browser:await browser.version(),checks,screenshots,paper_tool_labels:paperToolLabels,console_errors:errors,source_files:Object.fromEntries(names.map(n=>[n,pin(path.join(root,n))])),original_runtime_reexecuted:false,new_family_credit:0,whole_goal_complete:false};
  fs.writeFileSync(path.join(out,'UI-VALIDATION.json'),JSON.stringify(report,null,2)+'\n');console.log(JSON.stringify(report));
 }finally{if(browser)await browser.close();await new Promise(resolve=>server.close(resolve));}
})().catch(error=>{console.error(error);process.exitCode=1;});
