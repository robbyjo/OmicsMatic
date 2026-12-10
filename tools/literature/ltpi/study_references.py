"""Archive only the immutable public study input files, then reread each exact GCS generation."""
import argparse,concurrent.futures,hashlib,json,subprocess
from pathlib import Path
from study_assets import digest

PREFIX="gs://fhs-data/joehanes/omicsmatic/references/ltpi/p147-zenodo-v1/"
PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC12597826.1/"
EXTRA=[
    ("ltpi_replicator-main.zip","https://zenodo.org/api/records/14531633/files/ltpi_replicator-main.zip/content",
     "MIT","md5","1b4f15ad052a37f746a2f7d9b5f4a9f3"),
    ("41588_2025_2370_MOESM4_ESM.xlsx",PMC+"41588_2025_2370_MOESM4_ESM.xlsx","journal supplement","sha256","e420656d092e28024e53e68973a5655a3e7ba4c72d38878e46eeb00f66724003"),
    ("41588_2025_2370_MOESM1_ESM.pdf",PMC+"41588_2025_2370_MOESM1_ESM.pdf","journal supplement","sha256","9db2d62e8173cb551f61973211a5ddf7faf4cad75f240cdf1535669c9d418917")]


def pin(stage,item):
    name,src,license,key,expected=item
    file=stage/name
    assert digest(file,key)==expected
    sha=digest(file,"sha256");n=file.stat().st_size
    uri=PREFIX+name
    stat=["gcloud","storage","objects","describe",uri,"--format=value(generation)"]
    probe=subprocess.run(stat,capture_output=True,text=True)
    if not probe.stdout.strip():
        subprocess.run(["gcloud","storage","cp",str(file),uri,"--if-generation-match=0"],check=True,stdout=subprocess.DEVNULL)
    gen=subprocess.check_output(stat,text=True).strip()
    assert gen.isdigit()
    immutable=uri+"#"+gen
    proc=subprocess.Popen(["gcloud","storage","cat",immutable],stdout=subprocess.PIPE)
    h=hashlib.sha256();read=0
    while block:=proc.stdout.read(1<<20):h.update(block);read+=len(block)
    assert proc.wait()==0 and h.hexdigest()==sha and read==n
    print("verified generation",name,flush=True)
    return dict(file=name,source=src,license=license,bytes=n,sha256=sha,uri=uri,generation=gen,
                complete_generation_readback=True,restore=f"gcloud storage cp '{immutable}' '{name}'")


def run(stage,out):
    metadata=json.loads((stage/"STUDY-ASSETS.json").read_bytes())
    todo=[(r["file"],r["url"],metadata["license"],"md5",r["zenodo_md5"]) for r in metadata["files"] if r.get("sha256")]
    todo.extend(EXTRA)
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        records=list(pool.map(lambda args:pin(stage,args),todo))
    with out.open("x") as f:
        json.dump(dict(status="PASS",public_input_objects=len(records),pinned=records,
            scope="Public primary figure archive, journal supplements and ten of the 18 public association files. No individual study phenotypes, scores, or regenerated figures are stored in this reference prefix."),f,indent=2)
        f.write("\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--stage",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();run(a.stage,a.out)
