"""Verify immutable public study inputs; no study output directory is accepted as a bundle."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import datetime
import hashlib
import importlib.util
import io
import json
import subprocess
from pathlib import Path
import urllib.error
import urllib.parse
import urllib.request


PAPER="https://pmc-oa-opendata.s3.amazonaws.com/PMC11344006.1/PMC11344006.1.pdf"
PREPRINT="https://pmc-oa-opendata.s3.amazonaws.com/PMC10983947.1/PMC10983947.1.pdf"
ARCHIVE="https://zenodo.org/records/14861498/files/db.tar.gz?download=1"
PREFIX="gs://fhs-data/joehanes/omicsmatic/references/ggtree/study-sources-v1/"
MEMBERS=("haplotypes.fa.gz","discarded_haplotypes.txt","ref.bed")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ("refs","archive","helper","yak","treeannotator","out"):
        ap.add_argument("--"+key,required=True,type=Path)
    a=ap.parse_args()
    refs=a.refs
    source={"P235-paper.pdf":PAPER,"P235-preprint.pdf":PREPRINT}
    source.update({"Locityper-MUC5B-"+member:ARCHIVE+" member db/loci/MUC5B/"+member for member in MEMBERS})
    reader=importlib.util.spec_from_file_location("reference_gcs",a.helper)
    module=importlib.util.module_from_spec(reader)
    reader.loader.exec_module(module)
    # The existing authorized gcloud identity is used only in process memory.
    token=subprocess.check_output(["gcloud","auth","print-access-token"],text=True).strip()
    if not token:
        raise RuntimeError("No authorized GCS identity")
    def request(url,data=None):
        req=urllib.request.Request(url,data=data,headers={"Authorization":"Bearer "+token})
        return urllib.request.urlopen(req,timeout=180)
    def endpoint(uri):
        u=urllib.parse.urlsplit(uri)
        assert u.scheme=="gs" and u.netloc=="fhs-data"
        return "https://storage.googleapis.com/storage/v1/b/"+u.netloc+"/o/"+urllib.parse.quote(u.path.lstrip("/"),safe="")
    def check(uri,generation,path):
        length=path.stat().st_size
        with path.open("rb") as f:
            expected=module.fingerprint(f,length)
        with request(endpoint(uri)+"?alt=media&generation="+str(int(generation))) as handle:
            observed=module.fingerprint(handle,length)
        if observed!=expected:
            raise ValueError("Original reference generation content differs: "+path.name)
        return expected
    def pin(name):
        uri=PREFIX+name
        try:
            with request(endpoint(uri)) as stream: meta=json.load(stream)
        except urllib.error.HTTPError as e:
            if e.code!=404: raise
            q=urllib.parse.urlencode({"name":urllib.parse.urlsplit(uri).path.lstrip("/"),"uploadType":"media","ifGenerationMatch":0})
            try:
                with request("https://storage.googleapis.com/upload/storage/v1/b/fhs-data/o?"+q,(refs/name).read_bytes()) as stream:
                    meta=json.load(stream)
            except urllib.error.HTTPError as e:
                if e.code!=412: raise
                with request(endpoint(uri)) as stream: meta=json.load(stream)
        g=meta["generation"]
        got=check(uri,g,refs/name)
        assert int(meta["size"])==got["bytes"] and meta["md5Hash"]==got["md5Hash"] and meta["crc32c"]==got["crc32c"]
        return name,dict(uri=uri,generation=g,**got,full_generation_readback_verified=True,
                         source_url=source[name].split(" member ")[0],restore=["gcloud","storage","cp",uri+"#"+g,name])
    existing=json.loads(a.treeannotator.read_text())["objects"]
    existing+=[v for v in json.loads(a.yak.read_text())["objects"] if v["name"] in ("P235-notes.pdf","P235-supplement.xlsx")]
    def reused(ent):
        got=check(ent["uri"],ent["generation"],refs/ent["name"])
        assert got["bytes"]==ent["bytes"] and got["sha256"]==ent["sha256"]
        return ent
    with ThreadPoolExecutor(max_workers=6) as pool:
        pending=[pool.submit(reused,e) for e in existing]
        pins=dict(pool.map(pin,source))
        reuse=[job.result() for job in pending]
    new={"bundle_prefix":PREFIX,"files":pins,"recorded_utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),
         "full_generation_readback_verified":True,"existing_objects_overwritten_or_deleted":False}
    with a.archive.open("rb") as stream:
        assert hashlib.file_digest(stream,"md5").hexdigest()=="f782f6e72426b7a818c7e1fd42f50277"
    record={"status":"PASS","original_sources":source,"newly_pinned":new,"reused_generation_verified":reuse,
            "original_object_count":len(source)+len(reuse),"all_full_generations_verified":True,
            "total_original_bytes":sum(v["bytes"] for v in pins.values())+sum(v["bytes"] for v in reuse),
            "zenodo_download_container":{"url":ARCHIVE,"sha256":digest(a.archive),"bytes":a.archive.stat().st_size,
            "author_md5":"f782f6e72426b7a818c7e1fd42f50277","used_members":["db/loci/MUC5B/"+k for k in MEMBERS],
            "license":"CC BY 4.0","scope":"The three complete, unmodified public reference members used for the study-overlap tree are individually recoverable."},
            "new_study_results_uploaded_to_GCS":False}
    with a.out.open("x") as out:
        out.write(json.dumps(record,indent=2)+"\n")


if __name__=="__main__":
    main()
