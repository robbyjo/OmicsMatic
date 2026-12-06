"""Render an actual, locally installed Washington University browser with local original track data."""
import argparse
import csv
import hashlib
import http.server
import json
import mimetypes
import os
from pathlib import Path
import re
import sys
import threading
import time
from urllib.parse import quote, unquote, urlencode, urlsplit


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(4 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def identity(path):
    st = path.stat()
    return st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns


TRACK_TYPES = {"ruler","hic","bigwig","bigbed","bed","bedgraph","categorical","longrange","refbed","qbed","bedcolor","methylc","genomealign","bigchain","geneannotation"}


def file_in_root(root, name, required=True):
    if not isinstance(name,str) or not name or urlsplit(name).scheme or urlsplit(name).netloc:
        raise ValueError("Supply locally restored track URLs relative to --track-root")
    f = (root / name).resolve()
    if not f.is_relative_to(root):
        raise ValueError("Track or index is outside --track-root: "+name)
    if required and (not f.is_file() or f.stat().st_size==0):
        raise FileNotFoundError("Restore the local track or its index: "+str(f))
    return f


def session(options):
    """Stage local byte streams while preserving the saved view, track order, and original options."""
    saved = "session" in options
    source = Path(options["session" if saved else "hub"]).resolve()
    root = Path(options.get("track-root", source.parent)).resolve()
    if not root.is_dir():
        raise FileNotFoundError("Restore --track-root before rendering")
    raw = json.loads(source.read_text(encoding="utf-8-sig"))
    if saved:
        if not isinstance(raw, dict) or not raw.get("genomeName") or not isinstance(raw.get("tracks"), list):
            raise ValueError("Supply an original WashU saved session with genomeName and tracks")
        if options.get("genome", raw["genomeName"]) != raw["genomeName"]:
            raise ValueError("Requested genome differs from the original saved session assembly")
        state = dict(raw)
        visible = state["tracks"]
    else:
        if not isinstance(raw, list) or not all(isinstance(t, dict) for t in raw):
            raise ValueError("Supply an original WashU JSON datahub array")
        visible = [t for t in raw if t.get("showOnHubLoad", True)]
        if not any(t.get("type", "").lower() == "ruler" for t in visible):
            visible = [{"type":"ruler", "name":"Ruler"}, *visible]
        state = {"genomeName":options["genome"], "displayRegion":options["region"],
                 "isShowingNavigator":True}
    if not visible or not all(isinstance(t, dict) for t in visible):
        raise ValueError("No track objects in the selected hub or session")
    omitted = []
    if "select-tracks" in options:
        original = raw["tracks"] if saved else raw
        with Path(options["select-tracks"]).open(encoding="utf-8-sig", newline="") as fh:
            entries=csv.DictReader(fh,delimiter="\t")
            if entries.fieldnames != ["track_index"]:
                raise ValueError("--select-tracks requires one column named track_index")
            selected=[int(row["track_index"]) for row in entries]
        if not selected or len(selected)!=len(set(selected)) or any(i<1 or i>len(original) for i in selected):
            raise ValueError("Choose unique original track indices between 1 and the full track count")
        visible=[t for i,t in enumerate(original,1) if i in selected]
        omitted=[{"track_index":i,"name":t.get("name"),"reason":"outside explicit selection"}
                 for i,t in enumerate(original,1) if i not in selected]
    if state["genomeName"] not in {"hg19", "hg38"}:
        raise ValueError("Supported primary assemblies are hg19 and hg38")
    aliases = {}
    if "url-map" in options:
        with Path(options["url-map"]).open(encoding="utf-8-sig", newline="") as handle:
            entries = csv.DictReader(handle, delimiter="\t")
            if entries.fieldnames != ["url", "path"]:
                raise ValueError("--url-map must have two columns named url and path")
            for entry in entries:
                url = entry["url"]
                if url in aliases or urlsplit(url).scheme not in {"http","https"}:
                    raise ValueError("Duplicate or non-HTTP original URL in --url-map")
                aliases[url] = file_in_root(root, entry["path"], required=False)
    def restore(url):
        if isinstance(url, str) and urlsplit(url).scheme in {"http","https"}:
            if url not in aliases:
                raise FileNotFoundError("Restore this original URL under --track-root and add it to --url-map: " + url)
            return file_in_root(root, str(aliases[url]))
        return file_in_root(root, url)
    display = []
    routes = {}
    for index, record in enumerate(visible):
        kind = str(record.get("type","")).lower()
        if kind not in TRACK_TYPES:
            raise ValueError("Unsupported local WashU track type: " + kind)
        name = record.get("name") or record.get("label")
        if not isinstance(name,str) or not name or any(ord(c) < 32 for c in name):
            raise ValueError("Each track needs a nonempty printable name")
        track = dict(record, name=name, type=kind)
        if not isinstance(track.get("options",{}),dict):
            raise ValueError("Track options must be a JSON object")
        if kind not in {"ruler", "geneannotation"}:
            url = track.get("url")
            path = restore(url)
            route = "/_track/{}/{}".format(index, quote(path.name,safe=""))
            routes[unquote(route)] = path
            track["url"] = route
            indexed = kind in {"bed","bedcolor","bedgraph","categorical","longrange","refbed","qbed","genomealign","methylc"}
            if (indexed and not track.get("isText",False)) or track.get("indexUrl"):
                if track.get("indexUrl"):
                    idx = restore(track["indexUrl"])
                elif url + ".tbi" in aliases:
                    idx = file_in_root(root, str(aliases[url + ".tbi"]))
                else:
                    idx = file_in_root(root, str(path.relative_to(root)) + ".tbi")
                routes[unquote(route) + ".tbi"] = idx
                track["indexUrl"] = route + ".tbi"
        display.append(track)
    return dict(state,tracks=visible), dict(state,tracks=display), routes, aliases, omitted

def serve(site, live, routes, transfers):
    class Handler(http.server.BaseHTTPRequestHandler):
        def log_message(self,*args):
            pass

        def do_HEAD(self):
            self.deliver(False)

        def do_GET(self):
            self.deliver(True)

        def deliver(self,body):
            name=unquote(urlsplit(self.path).path)
            if name=="/_session.json":
                actual=dict(live,tracks=[dict(t) for t in live["tracks"]])
                for t in actual["tracks"]:
                    for key in ("url","indexUrl"):
                        if t.get(key, "").startswith("/_track/"): t[key]=self.server.origin+t[key]
                data=json.dumps(actual).encode()
                self.send_response(200)
                self.send_header("Content-Type","application/json")
                self.send_header("Content-Length",str(len(data)))
                self.end_headers()
                if body:self.wfile.write(data)
                return
            track=name in routes
            if track:
                f=routes[name]
            elif name=="/browser/" or name.startswith("/browser/"):
                rel=name[len("/browser/"):] or "index.html"
                # The original worker calls importScripts("js/...") relative to its webpack chunk.
                for asset in ("zlib_and_gzip.min.js","encoding-indexes.js","encoding.js"):
                    if rel=="static/js/js/"+asset:
                        rel="js/"+asset
                        break
                f=(site/rel).resolve()
                if not f.is_relative_to(site) or not f.is_file():
                    self.send_error(404);return
            else:
                self.send_error(404);return
            size=f.stat().st_size
            start,end=0,size-1
            requested=self.headers.get("Range")
            if requested:
                m=re.fullmatch(r"bytes=(\d*)-(\d*)",requested.strip())
                if not m or not any(m.groups()):
                    self.send_error(416);return
                if m[1]:
                    start=int(m[1]);end=min(int(m[2]),end) if m[2] else end
                else:
                    start=max(0,size-int(m[2]))
                if start>end or start>=size:
                    self.send_response(416);self.send_header("Content-Range","bytes */"+str(size));self.end_headers();return
            self.send_response(206 if requested else 200)
            self.send_header("Content-Length",str(end-start+1))
            self.send_header("Accept-Ranges","bytes")
            if requested:self.send_header("Content-Range",f"bytes {start}-{end}/{size}")
            self.send_header("Content-Type",mimetypes.guess_type(f.name)[0] or "application/octet-stream")
            self.end_headers()
            if not body:return
            try:
                with f.open("rb") as fh:
                    fh.seek(start)
                    left=end-start+1
                    while left:
                        chunk=fh.read(min(1<<20,left))
                        if not chunk:raise OSError("Track was truncated")
                        self.wfile.write(chunk);left-=len(chunk)
                if track:transfers.append({"track_path":name,"start":start,"end":end,"status":206 if requested else 200})
            except (BrokenPipeError,ConnectionResetError):
                pass
    server=http.server.ThreadingHTTPServer(("127.0.0.1",0),Handler)
    server.daemon_threads=True
    server.origin="http://127.0.0.1:"+str(server.server_port)
    thread=threading.Thread(target=server.serve_forever,daemon=True)
    thread.start()
    return server


def render(job):
    options=job["options"]
    runtime=Path(options["runtime-dir"]).resolve()
    lock=json.loads(Path(job["release"]).read_text())
    if not (runtime/"python/bin/python").is_file():
        raise FileNotFoundError("Install the pinned WashU 54.0.4 Linux runtime using original_install.py and provide --runtime-dir")
    if os.path.abspath(sys.executable)!=str(runtime/"python/bin/python"):
        os.execv(str(runtime/"python/bin/python"),[str(runtime/"python/bin/python"),"-B",str(Path(__file__).resolve()),sys.argv[1]])
    from playwright.sync_api import sync_playwright
    manifest_path=runtime/"runtime.json"
    if not manifest_path.is_file():
        raise FileNotFoundError("Restore the browser runtime and its runtime.json")
    manifest=json.loads(manifest_path.read_text())
    if manifest["source_commit"]!=lock["source_commit"] or manifest["version"]!=lock["version"]:
        raise ValueError("Installed original WashU release does not match the pinned source")
    declared = manifest["required_files"]
    calculated=hashlib.sha256(json.dumps(declared,sort_keys=True,separators=(",",":")).encode()).hexdigest()
    if calculated != lock["tested_asset_manifest_sha256"]:
        raise ValueError("Original application files differ from the qualified runtime. Restore using original_install.py")
    for rel,digest in declared.items():
        f=(runtime/rel).resolve()
        if not f.is_relative_to(runtime) or not f.is_file():
            raise FileNotFoundError("Restore original browser asset: "+rel)
        if sha(f)!=digest:raise ValueError("Changed original browser asset: "+rel)
    if manifest["source_archive_sha256"]!=lock["source_archive_sha256"]:
        raise ValueError("Unexpected browser source archive identity")
    width,height=(int(options.get("width",1400)),int(options.get("height",850)))
    if not (400<=width<=8192 and 200<=height<=8192):raise ValueError("Width must be 400–8192 and height 200–8192 pixels")
    local,live,routes,aliases,omitted=session(options)
    before={f:identity(f) for f in routes.values()}
    products=Path(job["products"])
    transfers=[]
    errors=[]
    external=set()
    missing_api=set()
    restored_api=set()
    local_nvi_fallback=set()
    warnings=[]
    server=serve((runtime/"site").resolve(),live,routes,transfers)
    os.environ["PLAYWRIGHT_BROWSERS_PATH"]=str(runtime/"browsers")
    try:
        with sync_playwright() as pw:
            browser=pw.chromium.launch(chromium_sandbox=False,args=["--disable-background-networking","--host-resolver-rules=MAP * ~NOTFOUND, EXCLUDE 127.0.0.1"])
            context=browser.new_context(viewport={"width":width,"height":height},device_scale_factor=1,service_workers="block")
            def route(req):
                url=req.request.url
                if url.startswith((server.origin+"/","blob:","data:")):req.continue_()
                elif url.startswith("https://t5dvc6kn3f.execute-api.us-east-1.amazonaws.com/dev/nvi/"):
                    # 2.0.3 uses its ordinary in-file index reader if its optional URL cache misses.
                    local_nvi_fallback.add(unquote(urlsplit(url).path.rsplit("/",1)[-1]))
                    req.fulfill(status=404,body="",headers={"Access-Control-Allow-Origin":"*"})
                elif url in aliases and aliases[url].is_file():
                    before.setdefault(aliases[url],identity(aliases[url]))
                    restored_api.add(url)
                    req.fulfill(path=aliases[url], content_type="application/json", headers={"Access-Control-Allow-Origin":"*"})
                else:
                    if url.startswith("https://lambda.epigenomegateway.org/v2/") and "/queryRegion" in url:
                        missing_api.add(url)
                    external.add(urlsplit(url).hostname or urlsplit(url).scheme)
                    req.abort()
            context.route("**/*",route)
            page=context.new_page()
            page.on("pageerror",lambda err:errors.append(str(err)[:400]))
            params={"genome":local["genomeName"],"sessionFile":server.origin+"/_session.json"}
            if options.get("region"): params["position"]=options["region"]
            query=urlencode(params)
            page.goto(server.origin+"/browser/?"+query,wait_until="domcontentloaded",timeout=60000)
            inspect=Path(__file__).with_name("inspect.js").read_text()
            deadline=time.monotonic()+min(int(options.get("timeout-seconds",180)),1200)
            while time.monotonic()<deadline:
                state=page.evaluate(inspect)
                if state.get("ready") and len(state.get("tracks",[]))==len(live["tracks"]):
                    names=[t["name"] for t in state["tracks"]]
                    if names==[t["name"] for t in live["tracks"]]:break
                page.wait_for_timeout(250)
            else:raise ValueError("Original browser did not finish loading the requested track set. "+str(errors[-3:]))
            requested_genes={t["name"] for t in live["tracks"] if t["type"]=="geneannotation"}
            missing_api={u for u in missing_api if unquote(urlsplit(u).path.split("/")[-2]) in requested_genes}
            if missing_api:
                raise FileNotFoundError("Restore authentic gene API JSON under --track-root and add the exact URL to --url-map: "+", ".join(sorted(missing_api)))
            if any(t["error"] for t in state["tracks"]):
                raise ValueError("Original data-source error: "+str([(t["name"],t["error"]) for t in state["tracks"] if t["error"]])[:750])
            if state["genome"]!=local["genomeName"] or not state["loci"]:
                raise ValueError("The original browser did not select the requested genome locus")
            if options.get("region"):
                raw=options["region"].replace(",", "")
                match=re.fullmatch(r"([\w.:-]+?)\s*:\s*(\d+)\s*[-–]\s*(\d+)", raw)
                if match:
                    expected=(match[1],max(0,int(match[2])-1),int(match[3]))
                else:
                    fields=raw.split()
                    if len(fields)!=3: raise ValueError("Use chr:start-end or a BED chromosome start end")
                    expected=(fields[0],int(fields[1]),int(fields[2]))
                loci=[(row["chromosome"],row["start"],row["end"]) for row in state["loci"]]
                if loci!=[expected]: raise ValueError("The original selected interval differs from the requested interval: "+str(loci))
            elif "viewInterval" in local and state["viewInterval"]!=local["viewInterval"]:
                raise ValueError("Selected original navigation coordinates differ from saved viewInterval")
            if len(state["rows"])!=len(live["tracks"]) or any(x["height"]<=0 for x in state["rows"]):
                raise ValueError("A requested original track has no visible row")
            last=max(row["bottom"] for row in state["rows"])
            if last>height:
                enlarged=int(last+32)
                if enlarged>32760 or enlarged*width>128000000:
                    raise ValueError("Choose a smaller visible track set for the PNG")
                page.set_viewport_size({"width":width,"height":enlarged})
                page.wait_for_timeout(300)
                state=page.evaluate(inspect)
                if not state.get("ready") or len(state["rows"])!=len(live["tracks"]):
                    raise ValueError("Resized original view did not retain all completed rows")
                if max(row["bottom"] for row in state["rows"])>enlarged:
                    raise ValueError("One or more requested original tracks remain outside the PNG")
            page.evaluate("document.fonts.ready")
            page.evaluate("new Promise(done => requestAnimationFrame(() => requestAnimationFrame(done)))")
            dims=page.evaluate("({width:document.documentElement.scrollWidth,height:document.documentElement.scrollHeight})")
            if dims["width"]*dims["height"]>128000000 or max(dims.values())>32760:
                raise ValueError("The original figure exceeds the supported browser PNG dimensions. Split the hub into fewer visible tracks.")
            page.screenshot(path=products/"browser.png",full_page=True,animations="disabled")
            chromium=browser.version
            browser.close()
    finally:
        server.shutdown();server.server_close()
    if any(identity(f)!=old for f,old in before.items()):raise ValueError("A local scientific input changed during rendering")
    read_paths={r["track_path"] for r in transfers}
    for track in live["tracks"]:
        if track.get("url","").startswith("/_track/") and unquote(track["url"]) not in read_paths:
            raise ValueError("The original data source did not read restored bytes for "+track["name"])
    missing=[t["name"] for t in state["tracks"] if t["type"] not in {"ruler","genomealign","bigchain"} and t["sourceRecords"]==0]
    if missing:warnings.append("The original selected interval and its data-fetch window yielded zero records for: "+", ".join(missing))
    if external:warnings.append("The offline browser blocked external services. Hosts: "+", ".join(sorted(external)))
    (products/"session.json").write_text(json.dumps(local,indent=2)+"\n")
    with (products/"rendered-tracks.tsv").open("w",newline="") as fh:
        writer=csv.writer(fh,delimiter="\t",lineterminator="\n")
        writer.writerow(["index","name","type","source_records","view_records","resolution","normalization","rendered_width","rendered_height","svg_elements","canvas_elements"])
        for i,(t,d) in enumerate(zip(state["tracks"],state["rows"]),1):
            writer.writerow([i,t["name"],t["type"],t["sourceRecords"],t["viewRecords"],t.get("resolution"),t.get("normalization"),d["width"],d["height"],d["svg"],d["canvas"]])
    audit={"genome":state["genome"],"loci":state["loci"],"tracks":state["tracks"],"visible_rows":state["rows"],"chromium":chromium,
           "source_commit":lock["source_commit"],"version":lock["version"],"figure_dimensions":dims,
           "in_file_hic_normalization_index_fallback":sorted(local_nvi_fallback),"view_interval":state["viewInterval"],"locus_source":"explicit" if options.get("region") else "saved_session",
           "restored_original_gene_api_urls":sorted(restored_api),"omitted_tracks":omitted,
           "local_data_requests":transfers,"blocked_external_hosts":sorted(external),"browser_errors":errors,
           "input_files":{path:{"bytes":f.stat().st_size} for path,f in routes.items()}}
    (products/"render-audit.json").write_text(json.dumps(audit,indent=2)+"\n")
    return {"operation":"render-original","version":lock["version"],"source_commit":lock["source_commit"],
            "products":{f.name:{"bytes":f.stat().st_size,"sha256":sha(f)} for f in products.iterdir() if f.is_file()},
            "warnings":warnings}


if __name__=="__main__":
    data=json.loads(Path(sys.argv[1]).read_text())
    stage=Path(data["stage"])
    try:
        result=render(data)
        (stage/"original-result.json").write_text(json.dumps(result,indent=2)+"\n")
    except Exception as error:
        message=str(error)
        (stage/"runtime-error.txt").write_text(message+"\n")
        print(message,file=sys.stderr)
        sys.exit(3 if isinstance(error,(FileNotFoundError,ModuleNotFoundError)) else 2)
