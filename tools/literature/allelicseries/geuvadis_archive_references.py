"""Archive reusable, previously public LDLR benchmark references at exact GCS generations and verify restored bytes."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
from geuvadis_references import EXPRESSION,VCF,PANEL,REGION,VEP

PREFIX="gs://fhs-data/joehanes/omicsmatic/references/allelicseries/geuvadis-ldlr-grch37/"
SOURCES={"expression.gz":EXPRESSION,"samples.panel":PANEL,"LDLR.b37.1kg.vcf.gz":VCF+" ["+REGION+"; biallelic SNPs]",
         "vep-full-request.json":"geuvadis_references.py candidate list from the SNP interval and the public sample overlap",
         "vep-full-ldlr.json":VEP}


def digest(file):
    with file.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def archive(root,name):
    path=root/name
    source_sha=digest(path)
    uri=PREFIX+name
    cli=["gcloud","--quiet","storage"]
    desc=subprocess.run(cli+["objects","describe",uri,"--format=json"],capture_output=True)
    if desc.returncode:
        subprocess.run(cli+["cp","--if-generation-match=0",str(path),uri],check=True,stdout=subprocess.DEVNULL)
        desc=subprocess.run(cli+["objects","describe",uri,"--format=json"],check=True,capture_output=True)
    meta=json.loads(desc.stdout)
    generation=str(meta["generation"])
    target=uri+"#"+generation
    with tempfile.TemporaryDirectory(dir=root) as temp:
        restored=Path(temp)/"readback"
        subprocess.run(cli+["cp",target,str(restored)],check=True,stdout=subprocess.DEVNULL)
        if digest(restored)!=source_sha or restored.stat().st_size!=path.stat().st_size:
            raise ValueError("Reference differs from retained generation: "+name)
    return dict(name=name,source=SOURCES[name],uri=uri,generation=generation,bytes=path.stat().st_size,sha256=source_sha,
                full_generation_readback=True,restore=["gcloud","storage","cp",target,name])


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--references",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    with ThreadPoolExecutor(max_workers=2) as pool:
        files=list(pool.map(lambda n:archive(args.references,n),SOURCES))
    args.out.write_text(json.dumps(dict(status="PASS",files=files,total_bytes=sum(r["bytes"] for r in files)),indent=2)+"\n",encoding="utf-8")
