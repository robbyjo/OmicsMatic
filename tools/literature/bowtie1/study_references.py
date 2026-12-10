"""Store the released worm reference and full public benchmark lane at immutable, completely read-back generations."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
from study_sources import TRANSCRIPT_SHA, sha
from study_fetch import MD5, RUN, URL

PREFIX="gs://fhs-data/joehanes/omicsmatic/references/bowtie1/P001-worm-v1"
def reread(pin):
    proc=subprocess.Popen(["gcloud","storage","cat",pin],stdout=subprocess.PIPE)
    digest=hashlib.sha256()
    size=0
    for block in iter(lambda:proc.stdout.read(2<<20),b""):
        digest.update(block)
        size+=len(block)
    if proc.wait():raise RuntimeError("Complete generation readback failed: "+pin)
    return size,digest.hexdigest()

def archive(stage):
    data=[(stage/"refs/transcripts.fa","C_elegans.WBcel235_21bpREALutr.fa",
           "10.5281/zenodo.17886707, NAC_SeRP_without_data/Database/C_elegans.WBcel235_21bpREALutr.fa"),
          (stage/"full"/(RUN+".fastq.gz"),RUN+".fastq.gz",URL)]
    assert sha(data[0][0])==TRANSCRIPT_SHA
    with data[1][0].open("rb") as f:assert hashlib.file_digest(f,"md5").hexdigest()==MD5
    results=[]
    for file,name,source in data:
        uri=PREFIX+"/"+name
        subprocess.run(["gcloud","storage","cp","--no-clobber",str(file),uri],check=True)
        meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
        pin=uri+"#"+str(meta["generation"])
        size,got=reread(pin)
        assert size==int(meta["size"])==file.stat().st_size and got==sha(file)
        results.append(dict(exact_object=pin,source=source,bytes=size,sha256=got,
                            complete_generation_readback=True,restore=["gcloud","storage","cp",pin,name]))
    report=dict(status="PASS",verified_utc=datetime.now(timezone.utc).isoformat(),objects=results,
                earlier_reference_manifest="STUDY-SOURCES.json",
                earlier_reference_scope="Five previously immutable references are identified by exact generation and SHA256. The original 12-sample GSE263661 archive remains available in the riboWaltz study evidence.")
    (stage/"STUDY-REFERENCES.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("stage",type=Path)
    a=p.parse_args()
    archive(a.stage)
