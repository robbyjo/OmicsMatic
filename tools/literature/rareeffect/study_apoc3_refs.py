"""Preserve the public IGSR regional input and the six versioned APOC3 annotation/source files."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import zipfile

from study_apoc3 import UPSTREAM, REGION, VCF, VEP
from study_references import archive, digest, STORE

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    root=p.parse_args().root
    work=root/"apoc3"
    raw=[work/f for f in ["apoc3-gene.json","apoc3-ensembl-releases.json","apoc3-vep-000.json","apoc3-vep-100.json","apoc3-vep-200.json"]]
    idx=work/(UPSTREAM.rsplit("/",1)[1]+".tbi")
    raw.append(idx)
    bundled=work/"APOC3.ensembl116-igsr-index.zip"
    if not bundled.exists():
        with zipfile.ZipFile(bundled,"x") as z:
            for f in raw:
                info=zipfile.ZipInfo(f.name,date_time=(1980,1,1,0,0,0))
                z.writestr(info,f.read_bytes(),compress_type=zipfile.ZIP_DEFLATED,compresslevel=5)
    with zipfile.ZipFile(bundled) as z:
        assert z.namelist()==[p.name for p in raw] and all(z.read(p.name)==p.read_bytes() for p in raw)
    pairs=[(work/VCF,UPSTREAM+" (bcftools view --no-version -r "+REGION+")"),
           (bundled,VEP+" (Ensembl release 116) and original IGSR index")]
    with ThreadPoolExecutor(2) as pool:
        refs=list(pool.map(lambda a:archive(a[0],a[1],digest(a[0]),a[0].stat().st_size,STORE+"APOC3/"),pairs))
    out=dict(status="PASS",complete_generation_readback=True,bytes=sum(r["bytes"] for r in refs),
        upstream_genotype_release=UPSTREAM,source_index=UPSTREAM+".tbi",region=REGION,reference_members=[
        dict(name=f.name,bytes=f.stat().st_size,sha256=digest(f)) for f in raw],references=refs)
    (root/"STUDY-APOC3-REFERENCES.json").write_text(json.dumps(out,indent=2)+"\n")
