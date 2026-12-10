#!/usr/bin/env python3
"""Compare released BAMscale against the three ordinary adapter products, including empty tracks and failures."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import resource
import subprocess
import tarfile
import pyBigWig

PIN="faf0bf4af6804f2332c7c1fc58a291faa383bfc8"
REFERENCE="162ae8e98f0eb492d0276a642e4d0877e832fed6a8073c115bba0b4ef820975f"

def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def run(cmd,log,expected=0):
    with log.open("wb") as stream:
        result=subprocess.run(list(map(str,cmd)),stdout=stream,stderr=subprocess.STDOUT)
    if result.returncode!=expected:
        raise RuntimeError(f"{cmd[0]} returned {result.returncode}, expected {expected}. See {log}")
    return result.returncode

def fixtures(w,ref):
    if digest(ref)!=REFERENCE:
        raise ValueError("Unexpected dupRadar_1.36.0.tar.gz checksum.")
    with tarfile.open(ref) as tf:
        name="dupRadar/inst/extdata/wgEncodeCaltechRnaSeqGm12878R1x75dAlignsRep2V2_duprm.bam"
        p=w/"source.bam"
        p.write_bytes(tf.extractfile(name).read())
    assert digest(p)=="14d6d1f623d88bf9f749a3a89c1be829fd06b5271dbe8202ff805586965916c4"
    rows=[s.split("\t") for s in subprocess.check_output(["samtools","view",p],text=True).splitlines() if s.split("\t")[2]=="chr1"]
    assert len(rows)==5219 and all(r[6]=="*" for r in rows)
    ends=[int(r[3])-1+sum(int(n) for n,op in re.findall(r"(\d+)([MIDNSHP=X])",r[5]) if op in "MDN=X") for r in rows]
    assert max(ends)==639126
    with (w/"human.sam").open("w") as out:
        out.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:650000\n")
        for row in sorted(rows,key=lambda r:int(r[3])): print(*row,sep="\t",file=out)
    with (w/"fixture.sam").open("w") as f:
        f.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrControl\tLN:1200\n")
        for i,(pos,flag,mq) in enumerate([(21,0,60),(101,16,60),(103,16,60),(159,0,5),(192,1024,60),(280,16,60),(280,16,60),(1180,0,60)]):
            print("r"+str(i),flag,"chrControl",pos,mq,"20M","*",0,0,"A"*20,"I"*20,sep="\t",file=f)
    for name in ["human","fixture"]:
        bam=w/(name+".bam")
        subprocess.run(["samtools","view","--no-PG","-b","-o",bam,w/(name+".sam")],check=True)
        subprocess.run(["samtools","index",bam],check=True)

def inspect(file):
    with pyBigWig.open(str(file)) as bw:
        intervals=[row for chrom in bw.chroms() for row in (bw.intervals(chrom) or ())]
        return dict(sha256=digest(file),intervals=len(intervals),stored_bases=bw.header()["nBasesCovered"],
                    min=min((r[2] for r in intervals),default=None),max=max((r[2] for r in intervals),default=None))

def qualify(a):
    w=a.work.absolute();w.mkdir(parents=False,exist_ok=False)
    fixtures(w,a.dupradar)
    cli=["java","-jar",a.jar,"bamscale","endseq-original","--bamscale",a.bamscale,"--libtype","single"]
    cases={}
    for name,sample,norm,denom,mq,keep in [
            ("fixture-rpm","fixture","rpm",8,0,False),("fixture-unit","fixture","none",None,0,False),
            ("fixture-genome","fixture","genome",None,0,False),("fixture-custom-filter","fixture","rpm",19,20,True),
            ("human-rpm","human","rpm",5219,0,False)]:
        direct=w/("direct-"+name);direct.mkdir()
        actual=w/("cli-"+name)
        bam=w/(sample+".bam"); step=10 if sample=="fixture" else 20
        cmd=[a.bamscale,"scale","--bam",bam,"--operation","endseq","--binsize",step,
             "--mapq",mq,"--threads",1,"--libtype","single","--outdir",direct]
        wrapped=cli+["--bam",bam,"--binsize",step,"--mapq",mq,"--normalization",norm,"--out",actual]
        if norm!="genome":
            cmd+=["--scale","custom","--factor",1e6/denom if norm=="rpm" else 1]
        if name=="fixture-custom-filter": wrapped+=["--rpm-denominator",denom]
        if keep:cmd+=["--keepdup"];wrapped+=["--keep-duplicates","true"]
        run(cmd,w/("direct-"+name+".log"));run(wrapped,w/("cli-"+name+".log"))
        tracks={}
        for track in ("positive","negative","log2"):
            first=inspect(direct/(bam.name+"."+track+".endseq.bw"))
            second=inspect(actual/(track+".bw"))
            assert first==second,(name,track,first,second)
            if not second["stored_bases"]:
                assert (actual/"WARNINGS.md").exists() and ("original "+track+".bw") in (actual/"WARNINGS.md").read_text()
            tracks[track]=dict(**first,direct_sha256=first["sha256"],packaged_sha256=second["sha256"])
        cases[name]=dict(tracks=tracks,bam_sha256=digest(bam),explicit_rpm_denominator=name=="fixture-custom-filter",denominator=denom)
    assert [cases["human-rpm"]["tracks"][s]["intervals"] for s in ("positive","negative","log2")]==[1300,325,25]
    assert cases["fixture-rpm"]["tracks"]["log2"]["intervals"]==0
    assert cases["fixture-unit"]["tracks"]["negative"]["max"]==1
    assert cases["fixture-rpm"]["tracks"]["positive"]["max"]==250000
    failures={}
    def negative(key,cmd,exit,words):
        out=w/("fail-"+key)
        run(cmd+["--out",out],w/("fail-"+key+".log"),exit)
        warning=(out/"WARNINGS.md").read_text()
        assert words in warning and not list(out.glob("*.bw"))
        failures[key]=dict(exit=exit,action=words,no_partial_tracks=True)
    fixture=w/"fixture.bam"
    negative("missing-runtime",["java","-jar",a.jar,"bamscale","endseq-original","--bam",fixture,"--bamscale",w/"missing"],3,"v0.0.9")
    negative("invalid-denominator",cli+["--bam",fixture,"--rpm-denominator",0],2,"positive whole-library count")
    negative("missing-bam",cli+["--bam",w/"absent.bam"],3,"coordinate-sorted")
    negative("reverse-display",cli+["--bam",fixture,"--negative-reverse","true"],2,"invert negative.bw")
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    (w/"raw-endseqr").mkdir()
    rc=run([a.bamscale,"scale","--bam",fixture,"--libtype","single","--operation","endseqr","--scale","custom",
            "--factor",1,"--binsize",10,"--outdir",w/"raw-endseqr"],w/"raw-endseqr.log",-11)
    failures["reverse-display"]["upstream_signal"]=-rc
    result=dict(status="PASS",release="v0.0.9",source_commit=PIN,jar_sha256=digest(a.jar),binary_sha256=digest(a.bamscale),
                reference_archive_sha256=REFERENCE,independent_bigwig_reader="pyBigWig "+pyBigWig.__version__,cases=cases,
                negative_controls=failures,matching_bigwigs=15)
    (w/"ORIGINAL-QUALIFICATION.json").write_text(json.dumps(result,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for opt in ("--jar","--bamscale","--dupradar","--work"):
        p.add_argument(opt,required=True,type=Path)
    a=p.parse_args()
    for name in ("jar","bamscale","dupradar"):setattr(a,name,getattr(a,name).resolve(strict=True))
    qualify(a)
