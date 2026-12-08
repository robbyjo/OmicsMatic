"""Tie warning and probability validation to the exact publication artifact and repeat real measured inputs."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import os
import subprocess as sp
import sys
import zipfile
from original_compare import run_jar,args,digest
from original_runtime import R,save,sha

def main(r,before,final,old,new):
    assert sha(before)==old and sha(final)==new and old!=new
    with zipfile.ZipFile(before) as a,zipfile.ZipFile(final) as b:
        files=[f for f in a.namelist() if (f.startswith("org/jlinalg/cli/Numbat") or f.startswith("org/jlinalg/cli/FollowupSupport") or f.startswith("org/jlinalg/cli/VariantScoreAnalysis")) and f.endswith(".class")]
        assert files and all(a.read(f)==b.read(f) for f in files)
        name="org/jlinalg/numbat/run.R";driver=b.read(name);assert a.read(name)!=driver
        local=r/"qualified-worker.R";local.write_bytes(driver)
    sp.run([R,"--vanilla",r/"original_probability.R",r,local],check=True)
    with (r/"bounds.tsv").open() as f:bound=next(csv.DictReader(f,delimiter="\t"))
    def one(case):
        opt=dict(args(r,"no-result" if case=="no-result" else "chr5"),rscript=R)
        if case=="real-tsv":
            for k in ["counts","reference","alleles"]:opt[k]=r/"diagnostics"/(k+".tsv.gz")
        previous=r/("final-"+case);current=r/("qualified-"+case)
        if not current.exists():assert run_jar(final,current,opt,r/("qualified-"+case+".log"))==0,case
        assert (previous/"fit-status.tsv").read_bytes()==(current/"fit-status.tsv").read_bytes()
        assert (previous/"WARNINGS.md").read_bytes()==(current/"WARNINGS.md").read_bytes()
        inp=previous/"original";out=current/"original"
        names=sorted(x.name for x in inp.iterdir() if x.is_file());assert names==sorted(x.name for x in out.iterdir() if x.is_file())
        numerical=[x for x in names if x!="log.txt" and not x.endswith(".rds")]
        assert all(digest(inp/f)==digest(out/f) for f in numerical)
        g=r/("qualified-graphs-"+case+".tsv");sp.run([R,"--vanilla",r/"original_graphs.R",inp,out,g],check=True)
        with g.open() as f:graphs={k:int(v) for k,v in next(csv.DictReader(f,delimiter="\t")).items()}
        return dict(case=case,identical_scientific_tables=len(numerical),status_and_warnings_unchanged=True,**graphs)
    with ThreadPoolExecutor(3) as pool:cases=list(pool.map(one,["chr5","real-tsv","no-result"]))
    save(r/"ORIGINAL-NUMERICAL-RELEASE.json",dict(status="PASS",warning_release_jar_sha256=old,publication_jar_sha256=new,
        unchanged_java_classes=len(files),R_worker_sha256=hashlib.sha256(driver).hexdigest(),profiles=cases,posterior_controls=bound,
        scope="The final worker changes validation of returned posterior probabilities. Original inference settings and scientific output values are preserved. Three genuine chr5/no-final-fit replays compare to the preceding warning-aware artifact. The complete final whole-genome replay is separately bound in ORIGINAL-COMPARISON.json."))
if __name__=="__main__":
    os.umask(0o077);main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve(),Path(sys.argv[3]).resolve(),sys.argv[4],sys.argv[5])
