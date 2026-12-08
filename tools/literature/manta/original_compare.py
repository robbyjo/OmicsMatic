"""Run and compare Manta 1.4.0 against its shipped oracle and public human alignment data."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess as sp
from original_setup import sha

def cases(r,rt):
    data=rt/"share/demo/manta/data";h=r/"human"
    ref=data/"Homo_sapiens_assembly19.COST16011_region.fa";n=data/"HCC1954.NORMAL.30x.compare.COST16011_region.bam";t=data/"G15512.HCC1954.1.COST16011_region.bam"
    return [
      ("demo-paired","paired",ref,[n],t,["8:107652000-107655000","11:94974000-94989000"],None,True),
      ("demo-tumor","tumor-only",ref,[],t,["8:107652000-107655000","11:94974000-94989000"],None,True),
      ("demo-normal","germline",ref,[n],None,["8:107652000-107655000","11:94974000-94989000"],None,True),
      ("linked-intrachrom","paired",h/"hg19.chr21.fa",[h/"HCC1954N.contained.bam"],h/"HCC1954T.contained.bam",[],h/"windows.bed.gz",True),
      ("phase3-joint","germline",h/"hg19.chr21.fa",[h/"HG00096.bam",h/"HG00097.bam"],None,[],h/"windows.bed.gz",True)
    ]
def canonical(path):
    volatile=(b"##fileDate",b"##source",b"##startTime",b"##reference",b"##cmdline")
    with gzip.open(path) as f:lines=[l for l in f if not l.startswith(volatile)]
    h=next(l for l in lines if l.startswith(b"#CHROM")).strip().split(b"\t")
    h=[q.decode() for q in h[9:]]
    rows=[l for l in lines if not l.startswith(b"#")]
    return b"".join(lines),h,rows
def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);a.add_argument("phase",choices=["direct","package","compare"]);a.add_argument("--jar",type=Path);a.add_argument("--sha");o=a.parse_args();r=o.root.resolve()
    os.umask(0o077);rt=Path.home()/".local/opt/omicsmatic/manta/1.4.0";py=(rt.parent/"python2.7").resolve();env=os.environ.copy();env["PATH"]=str(py.parent)+":"+env["PATH"];env["PYTHONDONTWRITEBYTECODE"]="1"
    # Make private native paths reachable through the author's original interpreter.
    source=r/"direct";pkg=r/"packaged";source.mkdir(exist_ok=True);pkg.mkdir(exist_ok=True)
    def run(cmd,cwd,log):
        with log.open("w") as out:sp.run(cmd,cwd=cwd,env=env,stdout=out,stderr=sp.STDOUT,check=True)
    def execute(c):
        name,mode,ref,normals,tumor,regions,bed,exome=c
        d=source/name
        if o.phase=="direct":
            if name=="demo-paired":
                demo=r/"demo/MantaDemoAnalysis"
                if not demo.exists():
                    demo.parent.mkdir(exist_ok=True);run([py,rt/"bin/runMantaWorkflowDemo.py"],demo.parent,r/"demo.log")
                assert "Demo/verification successfully completed" in (r/"demo.log").read_text()
                return
            if (d/"workflow.exitcode.txt").exists():assert (d/"workflow.exitcode.txt").read_text().strip()=="0";return
            cmd=[py,rt/"bin/configManta.py","--referenceFasta",ref,"--runDir",d,"--candidateBins","4"]
            for n in normals:cmd+=["--normalBam",n]
            if tumor:cmd+=["--tumorBam",tumor]
            if exome:cmd+=["--exome"]
            for v in regions:cmd+=["--region",v]
            if bed:cmd+=["--callRegions",bed]
            run(cmd,r,source/(name+".configure.log"))
            run([py,d/"runWorkflow.py","-m","local","-j","1","-g","4"],r,source/(name+".workflow.log"))
        elif o.phase=="package":
            dest=pkg/name
            if (dest/"analysis-status.json").exists():return
            cmd=["java","-jar",o.jar,"manta","original-call","--mode",mode,"--reference",ref,"--out",dest,"--candidate-bins","4","--threads","1","--memory-gb","4","--exome",str(exome).lower()]
            if len(normals)==1:cmd+=["--normal",normals[0]]
            if len(normals)>1:cmd+=["--normals",r/"human/normals.tsv"]
            if tumor:cmd+=["--tumor",tumor]
            if regions:cmd+=["--region",",".join(regions)]
            if bed:cmd+=["--regions",bed]
            run(cmd,r,pkg/(name+".terminal.log"))
    profiles=cases(r,rt)
    if o.phase!="compare":
        if o.phase=="package":assert sha(o.jar)==o.sha
        with ThreadPoolExecutor(2) as pool:list(pool.map(execute,profiles))
        return
    comparisons=[]
    for name,mode,*_ in profiles:
        d=(r/"demo/MantaDemoAnalysis" if name=="demo-paired" else source/name)/"results/variants"
        dest=pkg/name/"original/results/variants"; names=sorted(v.name for v in d.glob("*.vcf.gz"));assert names==sorted(v.name for v in dest.glob("*.vcf.gz")) and names
        for key in names:
            orig,samples,rows=canonical(d/key);tested,ps,pr=canonical(dest/key);assert orig==tested and ps==samples and pr==rows,(name,key)
            if name=="demo-paired" and key=="somaticSV.vcf.gz":assert orig==canonical(rt/"share/demo/manta/expectedResults"/key)[0]
            idx=sp.check_output(["tabix","-l",dest/key],text=True).splitlines()
            comparisons.append(dict(profile=name,mode=mode,callset=key,records=len(rows),pass_records=sum(v.split(b"\t",7)[6]==b"PASS" for v in rows),samples=samples,index_contigs=len(idx),canonical_sha256=hashlib.sha256(orig).hexdigest(),record_sha256=hashlib.sha256(b"".join(rows)).hexdigest()))
    report=dict(status="PASS",jar_sha256=sha(o.jar),profiles=len(profiles),callsets=comparisons,qualifications="Vendor supplied positive somatic VCF, original direct and packaged results; compare all record bytes and VCF declarations except the five vendor-listed source/date/run-path headers. HCC1954 from TCGA and 10x share a cell line; Phase 3 donors are independent.")
    (r/"ORIGINAL-COMPARISON.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":main()
