"""Compare release artifacts and run the updated warning-aware package on measured human data."""
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess as sp
import sys
import zipfile
from original_compare import args,digest,run_jar
from original_runtime import R,save,sha

def main(root,initial,final,initial_sha,final_sha):
    assert sha(initial)==initial_sha and sha(final)==final_sha and initial_sha!=final_sha
    prefix="org/jlinalg/cli/"
    with zipfile.ZipFile(initial) as a,zipfile.ZipFile(final) as b:
        records={}
        for f in a.namelist():
            if f in ["org/jlinalg/numbat/run.R",prefix+"NumbatCli.class",prefix+"NumbatOriginal.class"] or any(f.startswith(prefix+k) and f.endswith(".class") for k in ["VariantScoreAnalysis","FollowupSupport","OwnedProcesses"]):
                old=hashlib.sha256(a.read(f)).hexdigest();new=hashlib.sha256(b.read(f)).hexdigest()
                records[f]=[old,new]
        assert "org/jlinalg/numbat/run.R" in records
        assert {k for k,(old,new) in records.items() if old!=new}=={prefix+"NumbatOriginal.class"}
    def one(case):
        out=root/("final-"+case);options=dict(args(root,"no-result" if case=="no-result" else "chr5"),rscript=R)
        before=root/("packaged-"+case)
        if case=="real-tsv":
            before=root/"diagnostics/real-tsv"
            for k in ["counts","reference","alleles"]:options[k]=root/"diagnostics"/(k+".tsv.gz")
        if not out.exists():assert run_jar(final,out,options,root/("final-"+case+".log"))==0,case
        assert (out/"fit-status.tsv").read_bytes()==(before/"fit-status.tsv").read_bytes()
        left=before/"original";right=out/"original";files={x.name for x in left.iterdir() if x.is_file()}
        assert files=={x.name for x in right.iterdir() if x.is_file()}
        tables=0
        for name in files:
            if name not in ["log.txt"] and not name.endswith(".rds"):
                assert digest(left/name)==digest(right/name),(case,name);tables+=1
        tree_result=root/("final-graphs-"+case+".tsv")
        sp.run([R,"--vanilla",root/"original_graphs.R",left,right,tree_result],check=True)
        with tree_result.open() as f:graphs={k:int(v) for k,v in next(csv.DictReader(f,delimiter="\t")).items()}
        log=(right/"log.txt").read_text().splitlines();warnings=(out/"WARNINGS.md").read_text()
        fallbacks=sum(x.startswith("WARN [") and "No balanced segments, using all segments as baseline" in x for x in log)
        if case!="no-result":
            assert fallbacks>0 and "All segments supplied the baseline" in warnings
            assert f"condition {fallbacks} "+("time. " if fallbacks==1 else "times. ")+"No balanced segments" in warnings
        else:assert "No final fit" in warnings
        return dict(profile=case,original_baseline_fallbacks=fallbacks,identical_scientific_tables=tables,
            status_identical=True,**graphs)
    with ThreadPoolExecutor(3) as pool:results=list(pool.map(one,["chr5","real-tsv","no-result"]))
    save(root/"ORIGINAL-PUBLICATION.json",dict(status="PASS",primary_scientific_jar_sha256=initial_sha,publication_jar_sha256=final_sha,
        original_runtime_jar_components=records,profiles=results,
        scope="The whole-genome and initial controls ran on the primary artifact. The final artifact changes post-run console and manifest reporting for upstream logger warnings. The original R worker is identical. Three measured positive/no-final-fit jobs were executed again; all original numerical tables, tree/graph contents and fit summaries matched."))
if __name__=="__main__":
    os.umask(0o077);main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve(),Path(sys.argv[3]).resolve(),sys.argv[4],sys.argv[5])
