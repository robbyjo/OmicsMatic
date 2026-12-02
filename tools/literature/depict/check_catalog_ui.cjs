// Run on the repository's statically served site using Playwright and a local browser.
const assert=require('node:assert/strict');
const path=require('node:path');
const fs=require('node:fs');
const http=require('node:http');
const {chromium}=require(path.join(process.argv[2],'playwright'));
const site=path.resolve(__dirname,'../../../site');
async function check(){
  const server=http.createServer((req,res)=>{
    const name=new URL(req.url,'http://localhost').pathname;
    if(name==='/favicon.ico') return res.writeHead(204).end();
    const file=path.resolve(site,'.'+name);
    if(!file.startsWith(site+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()) return res.writeHead(404).end();
    const mime={'.html':'text/html; charset=utf-8','.css':'text/css','.js':'text/javascript','.svg':'image/svg+xml'};
    res.writeHead(200,{'Content-Type':mime[path.extname(file)]||'application/octet-stream'});
    fs.createReadStream(file).pipe(res);
  });
  await new Promise(resolve=>server.listen(0,'127.0.0.1',resolve));
  let browser;
  try{
    browser=await chromium.launch({executablePath:process.argv[3],headless:true});
    const page=await browser.newPage();
    const errors=[];
    page.on('pageerror',e=>errors.push(e.message));
    page.on('console',e=>{if(e.type()==='error')errors.push(e.text());});
    const base='http://127.0.0.1:'+server.address().port;
    await page.goto(base+'/literature-review.html');
    await page.waitForFunction(()=>document.querySelector('#count')?.textContent==='250 of 250 papers');
    const cards=page.locator('#results article');
    assert.equal(await cards.count(),250);
    assert.match(await page.locator('body > aside').innerText(),/211 validated tool families/);
    assert.equal(await page.locator('#depict-history').evaluate(n=>n.open),false);
    await page.locator('#tools-tab').click();
    for(const [status,size] of [['upstream-adapter-validated',173],['native-subset-validated',38],['missing',226]]){
      await page.locator('#coverage').selectOption(status);
      assert.equal(await cards.count(),size);
    }
    await page.locator('#coverage').selectOption('upstream-adapter-validated');
    await page.locator('#query').fill('DEPICT');
    assert.equal(await cards.filter({has:page.getByRole('heading',{name:'DEPICT (3 papers)'})}).count(),1);
    await page.locator('#coverage').selectOption('');
    await page.locator('#papers-tab').click();
    for(const [doi,label,scope] of [
      ['10.1038/s41586-025-09820-3','DEPICT\nannotation reuse\nReported edition: unreported',/stratified Genomic SEM/i],
      ['10.1038/s41588-025-02417-6','DEPICT\ngene-set enrichment\nReported edition: v1',/10,968 gene sets/],
      ['10.1038/s41588-026-02704-w','DEPICT\ntissue and cell-type enrichment\nReported edition: v1 rel194',/209 MeSH/]]){
      await page.locator('#query').fill(doi);
      assert.equal(await cards.count(),1);
      const row=cards.locator('tr').filter({has:page.locator('td:first-child').filter({hasText:/^DEPICT/})});
      assert.equal(await row.locator('td:first-child').innerText(),label);
      assert.match(await row.innerText(),scope);
    }
    await page.locator('#query').fill('10.1038/s41588-026-02705-9');
    assert.match(await cards.first().innerText(),/Reported GCTB edition: unreported\s+Available runtime: 2.5.5/);
    await page.setViewportSize({width:390,height:844});
    await page.goto(base+'/literature-warnings.html');
    const warnings=page.locator('body > aside [data-current-actions]');
    for(const pattern of [/Exit 3/,/exit 2/i,/FAILURE.json/,/Unseeded/]) assert.match(await warnings.innerText(),pattern);
    assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1));
    assert.deepEqual(errors,[]);
    console.log('Passed DEPICT catalog, preceding GCTB role, filters and mobile warnings in browser '+await browser.version());
  }finally{
    try{if(browser)await browser.close();}finally{await new Promise(resolve=>server.close(resolve));}
  }
}
check().catch(e=>{console.error(e);process.exitCode=1;});
