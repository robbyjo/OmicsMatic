"""Preserve two reusable public references with full GCS generation readback.

The paper supplement and study-labelled data have public institutional source links.
Participant-linked inputs and generated pair-level outputs stay on the authorized host.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess

PREFIX="gs://fhs-data/joehanes/omicsmatic/references/ibis/P078-v1/"
PUBLISHER="https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/"
COMMIT="96cba990b29fde5b0e2a8275a05463a34e86e898"

def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def archive(entry):
    file,source=entry
    uri=PREFIX+file.name
    cp=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(file),uri],capture_output=True,text=True)
    if cp.returncode and not any(x in cp.stderr.lower() for x in ["412","precondition","conditionnotmet"]):raise RuntimeError(cp.stderr)
    meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    generation=str(meta["generation"]);full=uri+"#"+generation;size=file.stat().st_size;h=sha(file)
    assert size==int(meta["size"])
    with subprocess.Popen(["gcloud","storage","cat",full],stdout=subprocess.PIPE) as proc:
        assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==h and proc.wait()==0
    return dict(name=file.name,source=source,uri=uri,generation=generation,bytes=size,sha256=h,
                crc32c=meta.get("crc32c_hash",meta.get("crc32c")),complete_readback=True,
                restore=["gcloud","storage","cp",full,file.name])

def run(folder):
    w=next(folder.glob("*MOESM9*.xlsx"));src=folder/"load_funcs.py"
    with ThreadPoolExecutor(2) as pool:
        new=list(pool.map(archive,[(w,PUBLISHER+w.name),(src,f"https://raw.githubusercontent.com/hringbauer/ancIBD/{COMMIT}/notebook/simulate/python/load_funcs.py")]))
    reuses=[
        ("docs/literature/ancibd/ORIGINAL-PAIR-REFERENCES.json","Verified original release VCF, chromosome 3 positions and AFs, and the 1240K map.",4),
        ("docs/literature/ancibd/P071-P078-PUBLIC-REFERENCES.json","Verified published ancIBD call archive and P078 supplementary tables.",3),
        ("docs/literature/admixtools/AADR-REFERENCES.json","Generation-pinned public Poseidon AADR v62 target metadata and two negative-cohort PLINK shards, with a shared 1240K BIM.",None)]
    rec=dict(status="PASS",all_new_generations_read_back=True,new_public_references=new,
             existing_verified_references=[dict(receipt=a,role=b) for a,b,_ in reuses],
             publisher_supplement=dict(source=PUBLISHER+"41588_2023_1582_MOESM1_ESM.pdf",bytes=(folder/"supp.pdf").stat().st_size,
                                       sha256=sha(folder/"supp.pdf"),retention="Original source PDF retained privately with the measured study evidence."),
             source_commit=COMMIT,simulation_scorer="Examines a best-overlapping call by division by the true segment length. The deposited simulation code and its thresholds have a separate role from the undocumented empirical calls.",
             restoration="Restore the two new references by the exact generation commands above. For the earlier files use the commands in their cited receipts. Use the public publisher supplement URL and verify its SHA-256. Prepare participant-bearing files in private storage.")
    (folder/"public/STUDY-REFERENCES.json").write_text(json.dumps(rec,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("folder",type=Path);run(p.parse_args().folder)
