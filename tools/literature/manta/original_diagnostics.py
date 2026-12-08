"""Validate original-runner warnings, including the actual incomplete regional dictionary."""
import argparse
import json
import os
from pathlib import Path
import subprocess as sp
import time
from original_setup import sha
def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);a.add_argument("--jar",type=Path,required=True);a.add_argument("--sha",required=True);o=a.parse_args();r=o.root.resolve();assert sha(o.jar)==o.sha
    dest=r/"diagnostics";dest.mkdir(exist_ok=True);h=r/"human";fixture=Path.home()/".local/opt/omicsmatic/manta/1.4.0/share/demo/manta/data"
    demo_n=fixture/"HCC1954.NORMAL.30x.compare.COST16011_region.bam";demo_t=fixture/"G15512.HCC1954.1.COST16011_region.bam";demo_ref=fixture/"Homo_sapiens_assembly19.COST16011_region.fa"
    demo=["--mode","paired","--normal",demo_n,"--tumor",demo_t,"--reference",demo_ref]
    raw=["--mode","paired","--normal",h/"HCC1954N_WGS_210.chr21.bam","--tumor",h/"HCC1954T_WGS_210.chr21.bam","--reference",h/"hg19.chr21.fa","--regions",h/"windows.bed.gz","--exome","true","--candidate-bins","4"]
    b=dest/"missing-index.bam";bed=dest/"missing-tabix.bed.gz"
    if not b.exists():b.symlink_to(demo_n)
    if not bed.exists():bed.symlink_to(h/"windows.bed.gz")
    profiles=[
        ("absent-source",demo+["--config-manta",dest/"absent.py"],3,"set --config-manta"),
        ("python3",demo+["--python2","/usr/bin/python3"],3,"Python 2.7 interpreter"),
        ("missing-bai",["--mode","germline","--normal",b,"--reference",demo_ref],3,"samtools index"),
        ("missing-tabix",demo+["--regions",bed],3,"tabix -p bed"),
        ("out-of-range",demo+["--region","11:1-900000000"],2,"Out-of-bounds"),
        ("incomplete-dictionary",raw,2,"complete matching alignment dictionary and FASTA"),
        ("timeout",demo+["--region","8:107652000-107655000,11:94974000-94989000","--exome","true","--candidate-bins","4","--timeout-seconds","1"],2,"exceeded --timeout-seconds")
    ]
    rows=[]
    for name,args,status,needle in profiles:
        path=dest/name;path.mkdir(exist_ok=True);out=path/"output"
        if not out.exists():
            res=sp.run(["java","-jar",o.jar,"manta","original-call",*args,"--out",out],capture_output=True,text=True)
            (path/"terminal.log").write_text(res.stdout+res.stderr)
            assert res.returncode==status,(name,res.returncode,res.stderr)
        warnings=(out/"WARNINGS.md").read_text();assert needle.lower() in warnings.lower(),(name,warnings[:300])
        assert not(out/"original").exists() and not (out/"summary.tsv").exists()
        rows.append(dict(profile=name,exit=status,action=needle,no_partial_results=True))
    time.sleep(1)
    active=[]
    for d in Path("/proc").glob("[0-9]*"):
        try:
            if d.stat().st_uid==os.getuid() and d.name!=str(os.getpid()):
                cmd=(d/"cmdline").read_bytes();cwd=os.readlink(d/"cwd")
                if str(dest).encode() in cmd or cwd.startswith(str(dest)+"/"):active.append(d.name)
        except (FileNotFoundError,PermissionError,ProcessLookupError):pass
    assert not active,active
    (r/"ORIGINAL-DIAGNOSTICS.json").write_text(json.dumps(dict(status="PASS",jar_sha256=o.sha,profiles=rows,remaining_owned_analysis_processes=0),indent=2)+"\n")
if __name__=="__main__":main()
