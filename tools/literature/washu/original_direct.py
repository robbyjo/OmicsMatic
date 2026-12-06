"""Independent direct invocation of the upstream full browser against a saved session or local hub."""
import argparse
import csv
import importlib.util
import json
import os
from pathlib import Path
import time
from urllib.parse import quote, urlencode, unquote, urlsplit
from playwright.sync_api import sync_playwright

DIRECT = """() => {
 const root=document.querySelector('#root')._reactRootContainer;
 if(!root) return null;
 const stack=[root._internalRoot.current];
 while(stack.length) {
    const f=stack.pop(); if(f.child)stack.push(f.child);if(f.sibling)stack.push(f.sibling);
    const p=f.memoizedProps;if(!p||!p.trackData||!Array.isArray(p.tracks)||!p.viewRegion||!p.viewRegion.getGenomeIntervals)continue;
    const records=p.tracks.map(t=>{
      const value=p.trackData[t.getId()];
      if(!value||value.isLoading||value.error)return null;
      const locs=(value.alignment ? value.alignment.queryRegion : p.viewRegion).getGenomeIntervals();
      const inside=(a)=>a&&locs.some(b=>a.chr===b.chr&&a.start<b.end&&a.end>b.start);
      const d=Array.isArray(value.data)?value.data:null;
      const align=value.alignment;
      return {name:t.name,type:t.type,source:d?d.length:null,visible:d?d.filter(x=>x.locus1?inside(x.locus1)&&inside(x.locus2):(x.getLocus&&inside(x.getLocus()))).length:null,
       resolution:value.meta?.resolution??null, normalization:value.meta?.normalization??null,
       query:align?align.queryRegion.getGenomeIntervals().map(x=>[x.chr,x.start,x.end]):null,
       placed:align?align.drawData.length:null};
    });
    if(records.some(x=>!x))continue;
    const rects=Array.from(document.querySelectorAll('.Track'),e=>{const z=e.getBoundingClientRect();return [z.width,z.height,z.top,z.bottom]});
    const texts=Array.from(document.querySelectorAll('.Track svg text, .Track .TrackLegend-label'),e=>e.textContent);
    return {genome:p.genome, loci:p.viewRegion.getGenomeIntervals().map(x=>[x.chr,x.start,x.end]),
     nav:p.viewRegion.getContextCoordinates().serialize(),records,rects,track_text:texts};
 }
 return null;
}"""

def observe(job, adapter, dest):
    conf=job["options"]
    runtime=Path(conf["runtime-dir"])
    spec=importlib.util.spec_from_file_location("transport",adapter)
    transport=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(transport)
    src=Path(conf.get("hub") or conf["session"])
    raw=json.loads(src.read_text())
    saved=isinstance(raw,dict)
    base=Path(conf.get("track-root",src.parent))
    names={}
    if conf.get("url-map"):
        with Path(conf["url-map"]).open() as inp:
            names={v["url"]:base/v["path"] for v in csv.DictReader(inp,delimiter="\t")}
    tracks=raw["tracks"] if saved else raw
    if conf.get("select-tracks"):
        with Path(conf["select-tracks"]).open() as inp:
            selected={int(row["track_index"]) for row in csv.DictReader(inp,delimiter="\t")}
        tracks=[t for ix,t in enumerate(tracks,1) if ix in selected]
    elif not saved:
        tracks=[t for t in tracks if t.get("showOnHubLoad",True)]
        if not any(t["type"]=="ruler" for t in tracks):
            tracks=[{"type":"ruler","name":"Ruler"},*tracks]
    view=dict(raw) if saved else {"genomeName":conf["genome"],"displayRegion":conf["region"],"isShowingNavigator":True}
    local=[]
    files={}
    for ix,t in enumerate(tracks):
        row=dict(t)
        if row.get("url"):
            url=row["url"]
            source=names.get(url,base/url)
            loc="/_track/{}/{}".format(ix,quote(source.name,safe=""))
            files[unquote(loc)]=source
            row["url"]=loc
            side=names.get(t.get("indexUrl") or url+".tbi",Path(str(source)+".tbi"))
            if side.is_file():
                files[unquote(loc)+".tbi"]=side
                row["indexUrl"]=loc+".tbi"
        local.append(row)
    view["tracks"]=local
    transfers=[]
    server=transport.serve((runtime/"site").resolve(),view,files,transfers)
    os.environ["PLAYWRIGHT_BROWSERS_PATH"]=str(runtime/"browsers")
    dest.mkdir(parents=True,exist_ok=False)
    try:
        with sync_playwright() as pw:
            b=pw.chromium.launch(args=["--disable-background-networking","--host-resolver-rules=MAP * ~NOTFOUND, EXCLUDE 127.0.0.1"])
            width,height=int(conf.get("width",1400)),int(conf.get("height",850))
            ctx=b.new_context(viewport={"width":width,"height":height},device_scale_factor=1,service_workers="block")
            def offline(route):
                uri=route.request.url
                if uri.startswith((server.origin+"/","data:","blob:")):
                    route.continue_()
                elif uri.startswith("https://t5dvc6kn3f.execute-api.us-east-1.amazonaws.com/dev/nvi/"):
                    route.fulfill(status=404,body="",headers={"Access-Control-Allow-Origin":"*"})
                elif uri in names:
                    route.fulfill(path=names[uri],content_type="application/json",headers={"Access-Control-Allow-Origin":"*"})
                else:
                    route.abort()
            ctx.route("**/*",offline)
            page=ctx.new_page()
            params={"genome":view["genomeName"],"sessionFile":server.origin+"/_session.json"}
            if "region" in conf:params["position"]=conf["region"]
            page.goto(server.origin+"/browser/?"+urlencode(params),wait_until="domcontentloaded")
            desired=[r["name"] for r in local]
            stop=time.monotonic()+180
            while time.monotonic()<stop:
                orig=page.evaluate(DIRECT)
                if orig and [r["name"] for r in orig["records"]]==desired and len(orig["rects"])==len(desired):break
                page.wait_for_timeout(300)
            else:raise ValueError("Direct source application did not produce every requested track")
            last=max(z[3] for z in orig["rects"])
            if last>height:
                page.set_viewport_size({"width":width,"height":int(last+32)})
                page.wait_for_timeout(300)
                orig=page.evaluate(DIRECT)
            page.evaluate("document.fonts.ready")
            page.evaluate("new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(resolve)))")
            page.screenshot(path=dest/"browser.png",full_page=True,animations="disabled")
            (dest/"source-state.json").write_text(json.dumps(orig,indent=2)+"\n")
            b.close()
    finally:
        server.shutdown()
        server.server_close()

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    for name in ("job","adapter","out"):
        cli.add_argument("--"+name,type=Path,required=True)
    opt=cli.parse_args()
    observe(json.loads(opt.job.read_text()),opt.adapter,opt.out)
