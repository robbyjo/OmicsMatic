"""Verify immutable public MosCoverY inputs, reusing existing GCS generations where available."""
import argparse
import concurrent.futures
import hashlib
import json
import subprocess
from pathlib import Path

JOURNAL="https://pmc-oa-opendata.s3.amazonaws.com/PMC12696490.1/"
PREFIX="gs://fhs-data/joehanes/omicsmatic/references/moscovery/p216-wes-v1/"
SRA="SRR2962669.sra"


def hash_file(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def verify(stage, item):
    name,source,older,license=item
    p=stage/name
    digest=hash_file(p);size=p.stat().st_size
    uri=older["uri"] if older else PREFIX+name
    if older:
        generation=older["generation"]
        assert older["sha256"]==digest and older["bytes"]==size
    else:
        query=["gcloud","storage","objects","describe",uri,"--format=value(generation)"]
        found=subprocess.run(query,capture_output=True,text=True)
        if found.stdout.strip():
            generation=found.stdout.strip()
        else:
            subprocess.run(["gcloud","storage","cp",str(p),uri,"--if-generation-match=0"],check=True)
            generation=subprocess.check_output(query,text=True).strip()
    assert generation.isdigit()
    obj=uri+"#"+generation
    proc=subprocess.Popen(["gcloud","storage","cat",obj],stdout=subprocess.PIPE)
    h=hashlib.sha256();n=0
    while b:=proc.stdout.read(4<<20):h.update(b);n+=len(b)
    assert proc.wait()==0 and n==size and h.hexdigest()==digest
    print("verified",name,n,flush=True)
    return dict(file=name,source=source,license_or_provenance=license,uri=uri,generation=generation,bytes=size,
                sha256=digest,whole_generation_readback=True,reused=bool(older),restore=["gcloud","storage","cp",obj,name])


def main(stage, older, out):
    prior={Path(k).name:v for k,v in json.loads(older.read_bytes())["objects"].items() if k.endswith(".xlsx")}
    assert len(prior)==4
    todo=[(f"mmc{i}.xlsx",JOURNAL+f"mmc{i}.xlsx",prior.get(f"mmc{i}.xlsx"),"Article open access CC BY 4.0") for i in range(2,13)]
    official=json.loads((stage/"reference-source-checks.json").read_bytes())
    sra=next(r for r in official if r["file"]==SRA)
    assert sra["bytes"]==8735120429 and sra["md5"]=="c3907365aa48760fdfdedde60b67f068"
    todo.append((SRA,sra["origin"],None,"NIST Genome in a Bottle HG002 public benchmark, SRX1453593. PGP sample consented for public distribution."))
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        refs=list(pool.map(lambda item:verify(stage,item),todo))
    pinned=[dict(file=r["file"],object=r["origin"],bytes=r["bytes"],md5=r["md5"],sha256=r["sha256"],
                 whole_generation_readback=True) for r in official if r["file"].startswith("ref/")]
    result=dict(status="PASS",source_objects=refs,aligned_reference_objects=pinned,after_alignment_authority="Only unmodified public source inputs are covered by this manifest.",
       genomic_source_md5=sra["md5"],genomic_source_url="https://www.ncbi.nlm.nih.gov/sra/SRX1453593",
       benchmark_consent="https://www.nist.gov/programs-projects/genome-bottle")
    with out.open("x") as f:json.dump(result,f,indent=2);f.write("\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ["stage","previous-matchit","out"]:p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args();main(a.stage,a.previous_matchit,a.out)
