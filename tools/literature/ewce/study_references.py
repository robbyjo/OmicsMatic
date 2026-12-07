"""Keep the package-exported human background as a verified reusable reference and cross-reference the four P035 inputs."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
from urllib.parse import quote,urlencode
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"cellect"))
from archive_references import Storage

SOURCES=("41586_2025_9820_MOESM3_ESM.xlsx","PMC12779569.1.xml","adult_human_20221007_Pool_Clean.agg.loom","cluster_annotation.xlsx")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("refs","previous","background","provenance","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();storage=Storage()
    previous={r["name"]:r for r in json.loads(a.previous.read_bytes())["objects"]}
    verified=[]
    for name in SOURCES:
        r=previous[name];target=r["uri"].split("/",3)[3]
        endpoint="https://storage.googleapis.com/storage/v1/b/fhs-data/o/"+quote(target,safe="")
        with (a.refs/name).open("rb") as f:local=hashlib.file_digest(f,"sha256").hexdigest()
        with storage.request(endpoint+"?"+urlencode({"generation":r["generation"],"alt":"media"})) as f:remote=hashlib.file_digest(f,"sha256").hexdigest()
        if remote!=local or local!=r["sha256"]:raise ValueError(name)
        verified.append(r)
    raw=a.background.read_bytes();sha=hashlib.sha256(raw).hexdigest();name="homologene-human-19129.txt"
    key="joehanes/omicsmatic/references/ewce/1.16.0/"+name
    endpoint="https://storage.googleapis.com/storage/v1/b/fhs-data/o/"+quote(key,safe="")
    obj=storage.request(endpoint,allowed=(404,))
    if obj is None:
        url="https://storage.googleapis.com/upload/storage/v1/b/fhs-data/o?"+urlencode({"name":key,"uploadType":"media","ifGenerationMatch":0})
        obj=storage.request(url,raw,allowed=(412,))
        if obj is None:obj=storage.request(endpoint)
    with obj as resp:meta=json.load(resp)
    gen=meta["generation"];uri="gs://fhs-data/"+key
    with storage.request(endpoint+"?"+urlencode({"generation":gen,"alt":"media"})) as f:check=hashlib.file_digest(f,"sha256").hexdigest()
    if check!=sha or int(meta["size"])!=len(raw):raise ValueError("GCS background mismatch")
    verified.append(dict(name=name,bytes=len(raw),sha256=sha,uri=uri,generation=gen,crc32c=meta["crc32c"],full_readback=True,
                    source="orthogene::create_background for Homo sapiens, method homologene",metadata=json.loads(a.provenance.read_bytes()),restore=["gcloud","storage","cp",uri+"#"+gen,name]))
    a.out.write_text(json.dumps(dict(status="PASS",objects=verified,count=len(verified),bytes=sum(v["bytes"] for v in verified)),indent=2)+"\n")
if __name__=="__main__":main()
