"""Independent full-window phased counts for two published P072 proxy queries."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess

import numpy as np

from ldlinkr_study_inputs import dump
from ldlinkr_study_compare import PANEL_SHA


WINDOWS=[("rs4698412","EAS",4,15737348),("rs59738370","EUR",4,77210387)]
BASE="https://1000genomes.s3.amazonaws.com/release/20130502/"
VCF="ALL.chr{}.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz"
FIELDS=["marker","pos","ref","alt","n00","n01","n10","n11","haplotypes","r2","dprime","maf","dist"]


def fetch(folder):
    folder.mkdir(exist_ok=True,parents=True)
    for marker,_,chrom,center in WINDOWS:
        outfile=folder/(marker+".vcf.gz")
        cmd=["tabix","-h",BASE+VCF.format(chrom),f"{chrom}:{center-500000}-{center+500000}"]
        with subprocess.Popen(cmd,stdout=subprocess.PIPE,cwd=folder) as proc,outfile.open("xb") as output:
            with gzip.GzipFile(filename="",fileobj=output,mode="wb",compresslevel=3,mtime=0) as gz:
                for line in proc.stdout:
                    if line.startswith(b"#") or abs(int(line.split(b"\t",2)[1])-center)<=500000:
                        gz.write(line)
            if proc.wait():
                raise RuntimeError("Could not complete reference window")


def counts(path, marker, pop, center, members):
    # The two complete Phase 3 reference intervals contain phased GT-only autosomal calls.
    def iterate():
        with gzip.open(path,"rt") as stream:
            for line in stream:
                if line.startswith("##"):
                    continue
                values=line.rstrip("\n").split("\t")
                if line.startswith("#CHROM"):
                    sample=values[9:]
                    if len(sample)!=2504 or set(sample)!=set(members):
                        raise ValueError("Reference/window sample roster mismatch")
                    selected=np.array([i for i,s in enumerate(sample) if members[s]==pop],dtype=int)
                    continue
                chrom,pos,rs,ref,alt=values[:5]
                yield int(pos),rs,ref,alt,values,selected
    def alleles(fields,selected):
        if fields[8]!="GT":
            raise ValueError("Expected the Phase 3 reference GT format")
        raw="".join(fields[9:]).encode()
        encoded=np.frombuffer(raw,dtype=np.uint8).reshape(-1,3)[selected,:]
        if not (encoded[:,1]==ord("|")).all():
            raise ValueError("The tested study windows require phased diploid calls")
        x=encoded[:,[0,2]].ravel()
        if not np.isin(x,[ord("0"),ord("1")]).all():
            raise ValueError("Unexpected missing or non-biallelic call in the compared reference pair")
        return x-ord("0")
    q=None
    for pos,rs,ref,alt,f,selected in iterate():
        if rs==marker and pos==center:
            if q is not None:
                raise ValueError("Duplicate query identity")
            q=alleles(f,selected)
    if q is None or np.unique(q).size!=2:
        raise ValueError("Study query is absent or monomorphic")
    returned=[];status=Counter()
    for pos,rs,ref,alt,fields,selected in iterate():
        status["source_records"]+=1
        if any("END" in field for field in fields[:9]):
            status["upstream_END_filter"]+=1
            continue
        if not re.fullmatch("[ACGTN]+",ref) or not re.fullmatch(r"(?:[ACGTN]+|<[^,<>]+>)",alt) or ref==alt:
            status["not_biallelic_eligible"]+=1
            continue
        y=alleles(fields,selected)
        n00,n01,n10,n11=map(int,np.bincount(2*q+y,minlength=4))
        q0,q1=n00+n01,n10+n11
        p0,p1=n00+n10,n01+n11
        denom=q0*q1*p0*p1
        if not denom:
            status["monomorphic"]+=1
            continue
        delta=n00*n11-n01*n10
        r2=delta*delta/denom
        if r2<=0.01 or float(f"{r2:.4f}")<=0.8:
            status["below_filter"]+=1
            continue
        maxd=min(q0*p1,q1*p0) if delta>=0 else min(q0*p0,q1*p1)
        dprime=abs(delta)/maxd
        n=len(y)
        returned.append(dict(zip(FIELDS,[rs,pos,ref,alt,n00,n01,n10,n11,n,r2,dprime,min(p0,p1)/n,pos-center])))
    status["passed_filter"]=len(returned)
    if sum(status[k] for k in ("upstream_END_filter","not_biallelic_eligible","monomorphic","below_filter","passed_filter"))!=status["source_records"]:
        raise ValueError("Window denominator mismatch")
    return returned,dict(status)


def run(args):
    if hashlib.sha256(args.panel.read_bytes()).hexdigest()!=PANEL_SHA:
        raise ValueError("Expected original Phase 3 sample panel")
    members={r.split()[0]:r.split()[2] for r in args.panel.read_text().splitlines()[1:]}
    args.out.mkdir(exist_ok=True,parents=True)
    report=[]
    for marker,pop,chrom,center in WINDOWS:
        vcf=args.windows/(marker+".vcf.gz")
        rows,status=counts(vcf,marker,pop,center,members)
        result=args.out/(marker+"-expected.tsv")
        dump(result,FIELDS,rows)
        report.append({"marker":marker,"population":pop,"chrom":chrom,"GRCh37_position":center,
                       "window_bp_each_side":500000,"strict_rounded_r2_threshold":0.8,"input_sha256":hashlib.sha256(vcf.read_bytes()).hexdigest(),
                       "counts":status,"expected_sha256":hashlib.sha256(result.read_bytes()).hexdigest()})
    (args.out/"P072-WINDOWS.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--windows",type=Path,required=True)
    p.add_argument("--fetch",action="store_true")
    p.add_argument("--panel",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    if args.fetch:
        fetch(args.windows)
    run(args)
