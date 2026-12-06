"""Record release-specific public resource accessibility and verified Cromwell/OCI runtime identity."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.error
import urllib.parse
import urllib.request
from original_backend import ENGINES
from original_images import IMAGES
from original_qualification import EXOME, REVISIONS


def sha(path):
    with path.open("rb") as s:return hashlib.file_digest(s,"sha256").hexdigest()


def references(node):
    if isinstance(node,str) and node.startswith("gs://"):yield node
    elif isinstance(node,dict):
        for v in node.values():yield from references(v)
    elif isinstance(node,list):
        for v in node:yield from references(v)


def probe(uri):
    bucket,name=uri[5:].split("/",1)
    url="https://storage.googleapis.com/storage/v1/b/"+bucket+"/o/"+urllib.parse.quote(name,safe="")
    try:
        with urllib.request.urlopen(url,timeout=45) as f: meta=json.load(f)
    except urllib.error.HTTPError as e:
        if e.code not in (401,403,404):raise
        return dict(uri=uri,status=e.code)
    row=dict(uri=uri,status=200)
    for k in ("bucket","name","size","generation","md5Hash","crc32c"):
        if k in meta:row[k]=meta[k]
    return row


def main():
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument("--root",type=Path,required=True);ap.add_argument("--runtime",type=Path,required=True);ap.add_argument("--out",type=Path,required=True)
    a=ap.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    defs={};cache={}
    for v,rev in REVISIONS.items():
        base=a.root/"work"/("warp-"+rev)/EXOME/"test_inputs"
        for sample,sub in [("D5327.NA12878","Scientific"),("RP-929.NA12878","Plumbing")]:
            js=next(x for x in base.rglob(sample+".json") if sub.lower() in str(x.parent).lower())
            refs=sorted(set(references(json.loads(js.read_text()))))
            defs[v+"/"+sample]=dict(source="https://github.com/broadinstitute/warp/blob/"+rev+"/"+EXOME+"/test_inputs/"+str(js.relative_to(base)),input_sha256=sha(js),references=refs)
            for uri in refs:
                if uri not in cache:cache[uri]=probe(uri)
    ready=[r for r in cache.values() if r["status"]==200]; denied=[r for r in cache.values() if r["status"]!=200]
    access=dict(status="VERIFIED",published_test_replay="SKIPPED",release_inputs=defs,public_objects=len(ready),public_bytes=sum(int(x["size"]) for x in ready),unavailable_objects=len(denied),
                action="Obtain authorized access to the exact published unmapped BAMs, fingerprint VCF/index and bait/target files, or supply a separately labeled input set. WOM validation checks WDL and types, not specimen-data access.",
                objects=sorted(cache.values(),key=lambda r:r["uri"]))
    (a.out/"ORIGINAL-ACCESS.json").write_text(json.dumps(access,indent=2)+"\n")
    prefix=a.runtime;images=json.loads((prefix/"oci-v1/IMAGES.json").read_text());im=[]
    for name,x in images.items():
        assert IMAGES[x["key"]][2]==x["manifest_sha256"]
        assert (prefix/"oci-v1"/x["key"]/"image/rootfs").is_dir()
        im.append(dict(image=name,manifest_sha256=x["manifest_sha256"],config_sha256=x["config_sha256"],compressed_bytes=x["compressed_layer_bytes"],layers=[dict(sha256=l["digest"].split(":")[1],bytes=l["size"]) for l in x["layers"]]))
    engines={}
    for k,expected in ENGINES.items():
        p=prefix/"engines/85"/k;assert sha(p)==expected
        engines[k]=dict(bytes=p.stat().st_size,sha256=expected,url="https://github.com/broadinstitute/cromwell/releases/download/85/"+k)
    base=prefix/"backend-v1"; support=Path(json.loads((base/"backend.json").read_text())["support"])
    checks={str(n):sha(support/n) for n in [Path("usr/bin/proot"),Path("usr/bin/umoci"),Path("usr/lib/x86_64-linux-gnu/libtalloc.so.2.4.2")]}
    report=dict(status="PASS",source_revisions=REVISIONS,engine_version=85,engines=engines,linux_images=im,
                backend=dict(executor="Cromwell 85 configurable shared-filesystem backend; unprivileged PRoot, original Broad image layers",support=checks,
                             driver_sha256=sha(base/"original_guest.py"),max_concurrent_tasks_per_engine=2,cpus_per_task=2,gatk_visible_memory_mib=8000),
                limits="The tested local backend supplies the six original image tags required by the verified tasks. The complete raw-input single-sample exome graph uses additional original images and requires its declared inputs.")
    (a.out/"ORIGINAL-RUNTIME.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":main()
