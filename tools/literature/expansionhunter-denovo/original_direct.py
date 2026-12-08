"""Run the original EHdn profiles and merges on both released examples and the measured human chromosome cohort."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import subprocess as sp
import sys
from original_setup import EXE,SAMPLES,source

def run(args, folder):
    folder.mkdir(parents=True,exist_ok=True)
    with (folder/"caller.log").open("wb") as log:sp.run([EXE,*args],cwd=folder,stdout=log,stderr=sp.STDOUT,check=True)

def profiles(r):
    profiles={}
    for ex in ["case-control","outlier"]:
        d=r/"source/examples"/ex
        for row in (d/"manifest.tsv").read_text().splitlines():
            sample,status,p=row.split()
            profiles[ex+"_"+sample]=(d/"bamlets"/(sample+".bam"),d/"reference.fasta",{})
    for s in SAMPLES:
        profiles["human_"+s]=(r/"human"/source(s).split("/")[-1],r/"references/20.fa",{"log-reads":"true"})
        profiles["sensitive_"+s]=(r/"human"/source(s).split("/")[-1],r/"references/20.fa",{"max-irr-mapq":"100","log-reads":"true"})
    profiles["mapq100_HG00096"]=(r/"human"/source("HG00096").split("/")[-1],r/"references/20.fa",{"min-anchor-mapq":"50","max-irr-mapq":"100","min-unit-len":"3","max-unit-len":"3","log-reads":"true"})
    profiles["empty-counts"]=(r/"source/examples/case-control/bamlets/sample1.bam",r/"source/examples/case-control/reference.fasta",{"min-unit-len":"19","max-unit-len":"20"})
    return profiles

def upstream_profile(r,name,case):
    bam,ref,options=case;d=r/"direct"/name
    cmd=["profile","--reads",bam,"--reference",ref,"--output-prefix","sample"]
    for k,v in options.items():
        if k=="log-reads":cmd.append("--log-reads")
        else:cmd+=["--"+k,v]
    run(cmd,d)

def merges(r):
    groups={}
    for ex in ["case-control","outlier"]:
        d=r/"source/examples"/ex
        manifest=[(s,co,ex+"_"+s) for s,co,*_ in [x.split() for x in (d/"manifest.tsv").read_text().splitlines()]]
        groups[ex]=(d/"reference.fasta",manifest,{})
    human=[(s,"case" if j<3 else "control","human_"+s) for j,s in enumerate(SAMPLES)]
    groups["human"]=(r/"references/20.fa",human,{})
    groups["human-range"]=(r/"references/20.fa",human,{"min-unit-len":"3","max-unit-len":"3"})
    groups["human-sensitive"]=(r/"references/20.fa",[(s,pheno,"sensitive_"+s) for s,pheno,_ in human],{})
    groups["no-evidence"]=(r/"source/examples/case-control/reference.fasta",[("empty","control","empty-counts")],{})
    return groups

def direct(r):
    def one(it):upstream_profile(r,*it)
    with ThreadPoolExecutor(4) as workers:list(workers.map(one,profiles(r).items()))
    for name,(ref,rows,opts) in merges(r).items():
        d=r/"direct"/("merge-"+name);d.mkdir(parents=True,exist_ok=True)
        manifest=d/"manifest.tsv";manifest.write_text("".join(f"{s}\t{pheno}\t{r/'direct'/p/'sample.str_profile.json'}\n" for s,pheno,p in rows))
        cmd=["merge","--reference",ref,"--manifest",manifest,"--output-prefix","cohort"]
        for k,v in opts.items():cmd+=["--"+k,v]
        run(cmd,d)
if __name__=="__main__":
    os.umask(0o077);direct(Path(sys.argv[1]).resolve())
