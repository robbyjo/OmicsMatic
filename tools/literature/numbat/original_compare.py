"""Run native R and the packaged original workflow on identical human measurements, including true no-result."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import csv
from collections import Counter
import gzip
import hashlib
import json
import os
import subprocess as sp
import sys
import time
from original_runtime import R,PREFIX,save,sha

def args(r,case):
    i=r/"inputs";whole=case=="full"
    return {"counts":i/("counts.rds" if whole else "chr5-counts.rds"),"reference":i/"reference.rds",
        "alleles":i/("alleles.rds" if whole else "chr5-alleles.rds"),"seed":"117","max-iter":"2" if whole else "1","cores":1,
        "nni-cores":1,"min-llr":1e12 if case=="no-result" else 5,"plot":"true" if whole else "false","genome":"hg38"}
def run_jar(jar,out,options,log):
    cmd=["java","-jar",jar,"numbat","original","--out",out]
    for k,v in options.items():cmd.extend(["--"+k,str(v)])
    with log.open("wb") as f:return sp.run(cmd,stdout=f,stderr=sp.STDOUT).returncode
def digest(p):
    with (gzip.open(p,"rb") if p.suffix==".gz" else p.open("rb")) as f:return hashlib.file_digest(f,"sha256").hexdigest()
def evaluate(r,jar,case,dst=None,cores=1):
    direct=r/("direct-"+case);dst=dst or r/("packaged-"+case)
    opts=args(r,case)
    opts["cores"]=cores
    if not direct.exists():
        with (r/("direct-"+case+".log")).open("wb") as log:
            sp.run([R,"--vanilla",r/"original_direct.R",opts["counts"],opts["reference"],opts["alleles"],direct,
                opts["max-iter"],opts["plot"],str(opts["min-llr"])],check=True,stdout=log,stderr=sp.STDOUT)
    if not dst.exists():assert run_jar(jar,dst,dict(opts,rscript=R),r/(dst.name+".run.log"))==0,case
    for _ in range(1440):
        if (direct/"direct-outcome.txt").exists():break
        if "Execution halted" in (r/("direct-"+case+".log")).read_text(errors="replace"):raise RuntimeError("Direct "+case+" stopped")
        time.sleep(5)
    base=dst/"original";ret=(direct/"direct-outcome.txt").read_text().strip()
    expected={p.name for p in direct.iterdir() if p.is_file() and p.name not in ["log.txt","direct-outcome.txt"]}
    actual={p.name for p in base.iterdir() if p.is_file() and p.name!="log.txt"}
    assert actual==expected,(case,sorted(expected^actual))
    groups={"tables":0,"plots":0}
    for n in sorted(expected):
        if n.endswith(".rds"):continue
        assert digest(base/n)==digest(direct/n),(case,n)
        groups["plots" if n.endswith(".png") else "tables"]+=1
    graph_result=r/("graphs-"+case+".tsv")
    sp.run([R,"--vanilla",r/"original_graphs.R",direct,base,graph_result],check=True)
    with graph_result.open() as f:graphs={k:int(v) for k,v in next(csv.DictReader(f,delimiter="\t")).items()}
    with (dst/"fit-status.tsv").open() as f:s=next(csv.DictReader(f,delimiter="\t"))
    assert s["upstream_outcome"]==ret and s["status"]==("no_final_fit" if case=="no-result" else "complete")
    call_summary={}
    if s["status"]=="complete":
        with (base/("clone_post_"+s["last_clone_iteration"]+".tsv")).open() as f:clones=list(csv.DictReader(f,delimiter="\t"))
        with (base/("segs_consensus_"+s["last_clone_iteration"]+".tsv")).open() as f:segments=list(csv.DictReader(f,delimiter="\t"))
        call_summary=dict(clone_groups=len({x["clone_opt"] for x in clones}),compartment_counts=dict(Counter(x["compartment_opt"] for x in clones)),
            segment_state_counts=dict(Counter(x["cnv_state"] for x in segments)))
    return dict(profile=case,direct_cores=1,packaged_cores=cores,packaged_nni_cores=1,reportability=s["status"],final_clone_iteration=int(s["last_clone_iteration"]),cells=int(s["input_cells"]),
        expression_genes=int(s["input_genes"]),phased_observations=int(s["phased_observations"]),final_reported_cells=int(s["final_cells"]),
        final_reported_segments=int(s["final_segments"]),cell_segment_posteriors=int(s["final_cell_segments"]),**groups,**graphs,**call_summary)
def main(r,jar,h,fulljar,fullsha):
    assert sha(jar)==h and sha(fulljar)==fullsha
    pilot=json.loads((r/"packaged-full/analysis-status.json").read_text())
    assert pilot["exit_code"]==2 and "Original posterior probabilities cannot be used" in (r/"packaged-full/WARNINGS.md").read_text()
    assert "All done!" in (r/"packaged-full/failed-upstream.log").read_text()
    def verify_case(case):
        final=case=="full"
        row=evaluate(r,fulljar if final else jar,case,r/"qualified-full" if final else None,4 if final else 1)
        row["packaged_jar_sha256"]=fullsha if final else h
        return row
    with ThreadPoolExecutor(3) as pool:profiles=list(pool.map(verify_case,["full","chr5","no-result"]))
    with (r/"input-counts.tsv").open() as f:input_counts={k:int(v) for k,v in next(csv.DictReader(f,delimiter="\t")).items()}
    save(r/"ORIGINAL-COMPARISON.json",dict(status="PASS",jar_sha256=h,final_full_jar_sha256=fullsha,profiles=profiles,source_input_counts=input_counts,
        prior_full_replay=dict(jar_sha256=h,status="FAIL2 retained",reason="Upstream returned Success, but the prior output check rejected three original clone probability sums with excursions below 1.8e-12.",upstream_completed=True),
        scope="Independent direct and packaged Numbat 1.4.2 calls on whole-genome ATC2 and its release chromosome-5 panel. Original scientific tables and PNGs compare byte-for-byte (decompressed when appropriate); R scientific objects compare at zero tolerance, including graph topology and all node/edge attributes. The deliberately stringent LLR control compares the original scientific early return and named partial outputs."))
if __name__=="__main__":
    os.umask(0o077);main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve(),sys.argv[3],Path(sys.argv[4]).resolve(),sys.argv[5])
