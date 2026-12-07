"""Store and read back the specific GENCODE v29 reference used to annotate the released airway quantifications."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import subprocess

URL="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_29/gencode.v29.annotation.gtf.gz"
URI="gs://fhs-data/joehanes/omicsmatic/references/dexseq/airway-gencode-v29/gencode.v29.annotation.gtf.gz"
SHA="e77a9568d8783f432a03f5e49d8f52d89e8b0e795382cfcb1d93bbd279b0c2b9"

def verify(p,destination):
    with p.open("rb") as f:
        sha=hashlib.file_digest(f,"sha256").hexdigest()
    if sha!=SHA:
        raise ValueError("Unexpected reference SHA256; recover the specified release")
    def describe():
        return subprocess.run(["gcloud","storage","objects","describe",URI,"--format=json"],capture_output=True)
    r=describe()
    if r.returncode:
        if not any(x in r.stderr.lower() for x in (b"not found",b"does not exist",b"404",b"matched")):
            raise RuntimeError(r.stderr.decode())
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(p),URI],check=True)
        r=describe()
    r.check_returncode()
    meta=json.loads(r.stdout);gen=str(meta["generation"]);n=p.stat().st_size
    assert int(meta["size"])==n
    with p.open("rb") as f:
        md5=base64.b64encode(hashlib.file_digest(f,"md5").digest()).decode()
    assert md5==meta["md5_hash"]
    read=subprocess.Popen(["gcloud","storage","cat",URI+"#"+gen],stdout=subprocess.PIPE)
    h=hashlib.sha256();size=0
    with read.stdout as src:
        for block in iter(lambda:src.read(1<<20),b""):
            h.update(block);size+=len(block)
    if read.wait() or size!=n or h.hexdigest()!=sha:
        raise ValueError("Generation readback differs from local GENCODE reference")
    destination.write_text(json.dumps(dict(status="PASS",release="GENCODE 29 GRCh38.p12 chromosome annotation",
        source=URL,uri=URI,generation=gen,bytes=n,sha256=sha,crc32c=meta["crc32c_hash"],
        full_generation_readback=True,restore="gcloud storage cp '"+URI+"#"+gen+"' gencode.v29.annotation.gtf.gz"),indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path);p.add_argument("receipt",type=Path)
    a=p.parse_args();verify(a.source,a.receipt)
