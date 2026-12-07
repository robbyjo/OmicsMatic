"""Verify the full generation readback of public scientific references for the native fractions benchmark."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.parse
import urllib.request

OMNI="https://raw.githubusercontent.com/omnideconv/omnideconv/37fa19c0f31ebee9595882ef537a2364a405a92d/"
ZENODO="https://zenodo.org/api/records/17788679"
BUCKET="fhs-data"
PREFIX="joehanes/omicsmatic/references/cibersortx/relative-fractions-v1/"


def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1048576),b""):
            h.update(block)
    return h.hexdigest()


def run(refs):
    originals={
        "bulk_small.csv":(OMNI+"tests/testthat/small_test_data/bulk_small.csv","GPL-3.0","1aaea2ca39445a62dd0dcab2632304c96400eaa61b8b9c116adf4c1775a36e92"),
        "signature.tsv":(OMNI+"inst/test_models/cibersortx_model_small.tsv","GPL-3.0","11272fc6cd4a64d0b58e17111556af5a836823006028c56571351e10df0f5584"),
        "fractions.tsv":(OMNI+"inst/test_results/cibersortx_result_small.tsv","GPL-3.0","7bf3ac533ea9ba7a5b538dcea4a9034708df0383f1fa845d43f24bc7e94f6ae2"),
        "newman-methods.pdf":("https://pmc-oa-opendata.s3.amazonaws.com/PMC6610714.1/NIHMS1525543-supplement-1.pdf",
                              "Publisher author manuscript, academic research copy","ba3a6eb2da8a50d10bc4f21b11bc03433c0b49c993bf813ce13f8fb21c732464")}
    with urllib.request.urlopen(ZENODO) as f: catalog=json.load(f)
    assert catalog["metadata"]["license"]["id"]=="cc-by-4.0"
    keep={"signature_matrix_major.txt","pseudobulk_mixture_counts_major.txt","pseudobulk_mixture_major.txt","pure_cell_major.txt","sourceGEP_major.txt"}
    for f in catalog["files"]:
        name=f["key"]
        if name in keep:
            path=refs/name
            if f["size"]!=path.stat().st_size or "md5:"+hashlib.md5(path.read_bytes()).hexdigest()!=f["checksum"]:
                raise ValueError("Deposited Zenodo file differs: "+name)
            originals[name]=(f["links"]["self"],"CC BY 4.0 (Zenodo 17788679)",digest(path))
    if len(originals)!=9: raise ValueError("Public inputs incomplete")
    auth=subprocess.check_output(["gcloud","auth","print-access-token"],text=True).strip()
    headers={"Authorization":"Bearer "+auth}
    def verify(item):
        name,(source,license_text,sha)=item
        path=refs/name
        if digest(path)!=sha: raise ValueError("Unexpected scientific source at "+name)
        uri="gs://"+BUCKET+"/"+PREFIX+name
        if subprocess.run(["gcloud","storage","ls",uri],capture_output=True).returncode:
            subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(path),uri],check=True,capture_output=True)
        url="https://storage.googleapis.com/storage/v1/b/"+BUCKET+"/o/"+urllib.parse.quote(PREFIX+name,safe="")
        with urllib.request.urlopen(urllib.request.Request(url,headers=headers)) as f: meta=json.load(f)
        generation=meta["generation"]
        check=hashlib.sha256();size=0
        with urllib.request.urlopen(urllib.request.Request(url+"?alt=media&generation="+generation,headers=headers)) as f:
            while chunk:=f.read(1048576):
                check.update(chunk);size+=len(chunk)
        if check.hexdigest()!=sha or size!=path.stat().st_size or size!=int(meta["size"]):raise ValueError("GCS generation differs: "+name)
        return dict(name=name,source=source,license=license_text,sha256=sha,bytes=size,uri=uri,generation=generation,crc32c=meta["crc32c"],
                    full_generation_readback_verified=True,restore=["gcloud","storage","cp",uri+"#"+generation,name])
    with ThreadPoolExecutor(3) as executor: objects=list(executor.map(verify,sorted(originals.items())))
    return {"status":"PASS","objects":objects,"total_source_bytes":sum(x["bytes"] for x in objects)}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs",type=Path,required=True)
    p.add_argument("--report",type=Path,required=True)
    a=p.parse_args()
    x=run(a.refs);a.report.write_text(json.dumps(x,indent=2)+"\n")
    print(len(x["objects"]),"original sources verified",x["total_source_bytes"],"bytes")
