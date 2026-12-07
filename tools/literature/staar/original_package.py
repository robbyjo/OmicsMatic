"""Run the packaged STAAR original entry point on exactly the independently tested inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess

PROFILES={
 "geuvadis-gaussian":("geuvadis","expression","gaussian","0.12","log_library"),
 "geuvadis-binomial":("geuvadis","detected","binomial","0.12","log_library"),
 "geuvadis-all-low-MAC":("geuvadis","expression","gaussian","0.05","log_library"),
 "geuvadis-no-annotations":("geuvadis","detected","binomial","0.12","log_library"),
 "vignette-unrelated":("vignette","quantitative","gaussian","0.05","X1,X2"),
 "vignette-paper-filter":("vignette","quantitative","gaussian","0.001","X1,X2"),
 "pedigree-binomial":("pedigree","high_related","binomial","0.05","X1,X2"),
 "pedigree-related":("pedigree","related","gaussian","0.05","X1,X2")}
def main(root,jar,out,prefix):
    out.mkdir(parents=True,exist_ok=True);digest=hashlib.file_digest(jar.open("rb"),"sha256").hexdigest()
    stamp=out/"artifact.sha256"
    if stamp.exists() and stamp.read_text().strip()!=digest:raise ValueError("Distinct artifact requires a fresh output root")
    stamp.write_text(digest+"\n")
    def one(job):
        ver,n=job;data,trait,family,cut,covs=PROFILES[n]
        inp=root/"inputs"/data;dest=out/ver/n;dest.parent.mkdir(exist_ok=True)
        cmd=["java","-jar",str(jar),"staar","original","--release",ver,
            "--genotypes",str(inp/"genotypes.tsv"),"--samples",str(inp/"samples.tsv"),"--sets",str(inp/"sets.tsv"),
            "--family",family,"--trait",trait,"--covariates",covs,"--r-library",str(prefix/ver/"library"),
            "--out",str(dest)]
        if n=="vignette-paper-filter":cmd+=["--profile","p154"]
        else:cmd+=["--rare-maf",cut,"--min-variants","2"]
        if n!="geuvadis-no-annotations":cmd+=["--annotations",str(inp/"annotations.tsv")]
        if n.startswith("pedigree-"):cmd+=["--kinship",str(inp/"kinship.tsv")]
        if not (dest/"original/sets.rds").is_file():
            log=(out/ver/(n+".console.log"))
            with log.open("w") as h: ret=subprocess.run(cmd,env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1"),stdout=h,stderr=subprocess.STDOUT)
            if ret.returncode: return [ver,n,ret.returncode]
        return [ver,n,0]
    with ThreadPoolExecutor(4) as pool:res=list(pool.map(one,[(v,n) for v in ("0.9.6","0.9.8.2") for n in PROFILES]))
    print(json.dumps(res),flush=True)
    if any(row[2] for row in res):raise ValueError("Some packaged jobs did not complete; inspect each retained diagnostic")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("root","jar","out"):p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--prefix",type=Path,default=Path.home()/".local/opt/omicsmatic/staar")
    a=p.parse_args();main(a.root.resolve(),a.jar.resolve(),a.out.resolve(),a.prefix.expanduser())
