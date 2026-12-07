"""Publish immutable source and reference generations, then verify complete bytes from each generation."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
from original_background import URL, NAME
from original_inputs import BASE
from original_runtime import SOURCE,CSV
GCS="gs://fhs-data/joehanes/omicsmatic/references/eqtl-enrichment/p153-original-v1/"
def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def catalog(root):
    inputs=json.loads((root/"input-provenance.json").read_text())
    bg=json.loads((root/"background-all.json").read_text())
    files=[("refs/eQTLEnrichment-v1.0.zip",SOURCE),("refs/csvtk-0.22.0-h9ee0642_1.tar.bz2",CSV),
           ("downloads/"+NAME,URL+NAME),("downloads/"+NAME+".csi",URL+NAME+".csi"),("downloads/CHECKSUMS",URL+"CHECKSUMS")]
    for cell in ("B1_B","NK"):
        files.extend([("downloads/"+cell+".tsv.gz",BASE.format(cell)),("inputs/"+cell+".tsv.gz","original_inputs.py on the matching public Table S6 file")])
    files.append(("inputs/eqtl.tsv.gz","original_inputs.py on the fine-grained P153 eQTL file, original SHA-256 "+inputs["eqtl"]["source_sha256"]))
    files.extend(("inputs/"+item["path"],"original_background.py on Ensembl release 115 records") for item in bg["slices"])
    return files
def verify(root,item):
    name,source=item
    payload=root/name;checksum=sha(payload);uri=GCS+name
    cmd=["gcloud","storage","cp","--if-generation-match=0",str(payload),uri]
    result=subprocess.run(cmd,capture_output=True,text=True)
    if result.returncode and not any(x in result.stderr for x in ("412","conditionNotMet","precondition")):raise RuntimeError(result.stderr)
    meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    generation=str(meta["generation"]);crc=meta.get("crc32c_hash",meta.get("crc32c"))
    if not crc or int(meta["size"])!=payload.stat().st_size:raise ValueError("Object mismatch: "+name)
    with subprocess.Popen(["gcloud","storage","cat",uri+"#"+generation],stdout=subprocess.PIPE) as proc:
        out=hashlib.file_digest(proc.stdout,"sha256").hexdigest()
        if proc.wait() or out!=checksum:raise ValueError("Stored generation digest differs: "+name)
    print(name,payload.stat().st_size,"verified",flush=True)
    return dict(path=name,source=source,uri=uri,generation=generation,bytes=payload.stat().st_size,sha256=checksum,crc32c=crc,full_generation_readback_verified=True,
                restore=["gcloud","storage","cp",uri+"#"+generation,name])
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();items=catalog(a.root)
    with ThreadPoolExecutor(max_workers=4) as executor:products=list(executor.map(lambda e:verify(a.root,e),items))
    a.out.write_text(json.dumps(dict(status="PASS",files=products,bytes=sum(e["bytes"] for e in products)),indent=2)+"\n")
