"""Exercise each published caller branch and two-partition execution independently."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
from concurrent.futures import ThreadPoolExecutor

from original_control import stage_args, SUB, WHOLE_INDEL
from original_workflow import compare


def execute(argv,d,name,env):
    with (d/(name+".log")).open("xb") as f:
        cp=subprocess.run(list(map(str,argv)),cwd=d,env=env,stdout=f,stderr=subprocess.STDOUT)
    return cp.returncode


def one(mode,jobs,w,test,jar,runtime,folder,renderer):
    case=folder/(mode+str(jobs));case.mkdir()
    src=case/"original";src.mkdir()
    n=test/"normal.bam";b=test/"duplex.bam" if jobs==1 else w/"positive/software-positive.bam"
    f=w/"real/ref.fa";stages=stage_args(test)
    if mode=="indels":del stages["var"]
    if mode=="substitutions":del stages["indel"]
    stages["part"]=["-n",str(jobs)]
    env=dict(os.environ,PATH=str(runtime)+":"+os.environ["PATH"])
    for stage,flags in stages.items():
        code=execute(["runNanoSeq.py","--out",src,"-A",n,"-B",b,"-R",f,"-t",jobs,stage,*flags],src,stage,env)
        with (src/"status").open("a") as log:log.write(f"{stage} {code}\n")
        if code:break
    settings=case/"settings.tsv"
    settings.write_text("".join(s+"\t"+k+"\t"+v+"\n" for s,param in [("var",SUB),("indel",WHOLE_INDEL)] if s in stages for k,v in param.items()))
    out=case/"packaged"
    outer=execute(["java","-jar",jar,"nanoseq","run-original","--runtime-dir",runtime,"--normal",n,"--duplex",b,
                  "--reference",f,"--include","1","--jobs",jobs,"--threads",jobs,"--call-types",mode,
                  "--snp-mask",test/"SNP.sorted.bed.gz","--noise-mask",test/"NOISE.sorted.bed.gz",
                  "--parameters",settings,"--out",out],case,"packaged",env)
    if code or outer:
        raise RuntimeError(f"{mode} jobs={jobs}: direct {stage} exit {code}, packaged exit {outer}; inspect both stage logs")
    result=compare(src,out,renderer,7 if jobs>1 else 0,list(stages))
    result.update(jobs=jobs,threads=jobs,call_types=mode,original_exit=code,packaged_exit=outer,warning=warning_evidence(case))
    return result


def warning_evidence(case):
    warnings=case/"packaged/WARNINGS.md"
    text=warnings.read_text() if warnings.exists() else ""
    console=(case/"packaged.log").read_text()
    if case.name=="both2":
        if not all("Preserve --jobs" in x or "different genome-context-corrected burden" in x for x in (text,console)):
            raise ValueError("Two-partition correction warning or actionable --jobs advice absent")
    return {"file_present":warnings.exists(),"mentions_partition_or_shard":any(w in text.lower() for w in ("partition","shard","multi-job")),
            "console_mentions_partition_or_shard":any(w in console.lower() for w in ("partition","shard","multi-job"))}


def partition_effect(single, two):
    def measure(post):
        with (post/"pyrvsmask.csv").open() as f:
            counts=Counter()
            for row in csv.DictReader(f):
                if row["ismasked"]=="0":counts[row["pyrcontext"]]+=int(row["count"])
        rows=(post/"genuine.mut_burden.tsv").read_text().splitlines()
        return counts,[float(x) for x in rows[1].split("\t")[1:]], [float(x) for x in rows[2].split("\t")[1:]]
    a,obs_one,corr_one=measure(single)
    b,obs_two,corr_two=measure(two)
    if a!=b or list(a)==list(b) or obs_one!=obs_two or corr_one==corr_two:
        raise ValueError("Historical correction order effect changed; inspect source and input")
    return dict(keyed_unmasked_context_counts_identical=True, context_keys=len(a),
                first_occurrence_order_identical=False, observed_estimate_and_confidence_bounds_identical=True,
                one_job_corrected_count=corr_one[0],two_jobs_corrected_count=corr_two[0],
                one_job_corrected_burden=corr_one[2],two_jobs_corrected_burden=corr_two[2],
                explanation="Original data.table grouping preserves first-occurrence ordering. The R correction divides the grouped opportunity vector by a fixed-order reference vector positionally, then attaches the former names. Partitioning can change the group order and hence the result.")


def existing(case,mode,jobs,renderer):
    stages=["cov","part","dsa"]+(["var"] if mode!="indels" else [])+(["indel"] if mode!="substitutions" else [])+["post"]
    status=json.loads((case/"packaged/analysis-status.json").read_text())
    if status["exit_code"]!=0:raise ValueError("Previously packaged branch failed")
    result=compare(case/"original",case/"packaged",renderer,7 if jobs>1 else 0,stages)
    result.update(jobs=jobs,threads=jobs,call_types=mode,original_exit=0,packaged_exit=status["exit_code"],warning=warning_evidence(case))
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["test","work","qualified","runtime","jar","out"]:p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--verify-existing",action="store_true")
    p.add_argument("--pdftoppm",default="pdftoppm");a=p.parse_args()
    q=a.qualified.resolve()
    if not a.verify_existing:q.mkdir()
    cases=[("substitutions",1),("indels",1),("both",2)]
    with ThreadPoolExecutor(max_workers=3) as pool:
        if a.verify_existing:fs={m:pool.submit(existing,q/(m+str(j)),m,j,a.pdftoppm) for m,j in cases}
        else:
            fs={m:pool.submit(one,m,j,a.work.resolve(),a.test.resolve(),a.jar.resolve(),a.runtime.resolve(),q,a.pdftoppm) for m,j in cases}
        results={m:f.result() for m,f in fs.items()}
    effect=partition_effect(a.work/"full-constructed/tmpNanoSeq/post",q/"both2/original/tmpNanoSeq/post")
    with a.jar.open("rb") as f:digest=hashlib.file_digest(f,"sha256").hexdigest()
    with a.out.open("x") as f:json.dump(dict(status="PASS",jar_sha256=digest,cases=results,original_partition_effect=effect),f,indent=2);f.write("\n")


if __name__=="__main__":main()
