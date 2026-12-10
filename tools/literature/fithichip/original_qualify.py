#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare the authors' measured human chr1 control and qualify original FitHiChIP via its public CLI."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from decimal import Decimal
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess

PINS={"publication-era":"0ea1ac21be870908c672316ffbb630189dc6fae2","11.0":"d12860422a1e3bc9965220b1c7de78b0c88f7fa3"}
SCOPES={1:"Peak2Peak",2:"Peak2NonPeak",3:"Peak2ALL",4:"ALL2ALL"}
STEM="FitHiChIP.interactions_FitHiC"
CASES=[("recent","publication-era","contact.bed",5,False,"0.01",1),
       ("tag","11.0","contact.bed",5,False,"0.01",1),
       ("strict","publication-era","measured.mcool",3,True,"0.01",0),
       ("tiny","publication-era","measured.cool",1,False,"1e-5",0),
       ("zero","publication-era","measured.cool",1,False,"1e-20",0)]


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def prepare(a):
    import cooler
    import pandas as pd
    src=a.references
    dst=a.out
    dst.mkdir(parents=True,exist_ok=False)
    chrom="chr1"
    with (src/"chrom_hg19.sizes").open() as f:
        size=int(dict(line.split()[:2] for line in f)[chrom])
    (dst/"sizes.tsv").write_text(f"{chrom}\t{size}\n")
    counts=Counter()
    pairs=0
    with gzip.open(src/"Sample_ValidPairs.txt.gz","rt") as f:
        for line in f:
            pairs+=1
            r=line.rstrip("\r\n").split("\t",7)
            if r[1]==r[4]==chrom:
                bins=sorted(((int(r[2])-1)//5000,(int(r[5])-1)//5000))
                counts[tuple(bins)]+=1
    pixels=[]
    with (dst/"contact.bed").open("w") as f:
        for (i,j),count in sorted(counts.items()):
            left,right=i*5000,j*5000
            f.write(f"{chrom}\t{left}\t{min(left+5000,size)}\t{chrom}\t{right}\t{min(right+5000,size)}\t{count}\n")
            pixels.append((i,j,count))
    with gzip.open(src/"Sample.Peaks.gz","rt") as f,(dst/"peaks.bed").open("w") as out:
        for line in f:
            if line.split("\t",1)[0]==chrom:
                out.write(line)
    bins=cooler.binnify(pd.Series({chrom:size}),5000)
    df=pd.DataFrame(pixels,columns=["bin1_id","bin2_id","count"])
    cooler.create_cooler(str(dst/"measured.cool"),bins,df,ordered=True,assembly="hg19")
    cooler.fileops.cp(str(dst/"measured.cool"),str(dst/"measured.mcool")+"::/resolutions/5000")
    print(json.dumps(dict(valid_pairs=pairs,chr1_pairs=sum(counts.values()),occupied_pixels=len(counts))))


def run(cmd,cwd,log,env):
    with log.open("wb") as stream:
        return subprocess.run(cmd,cwd=cwd,env=env,stdout=stream,stderr=subprocess.STDOUT).returncode


def qualify(a):
    root=a.out.resolve()
    root.mkdir(parents=True,exist_ok=False)
    data=a.inputs.resolve()
    sources={"publication-era":a.source_recent.resolve(),"11.0":a.source_tag.resolve()}
    jar=a.jar.resolve()
    env=os.environ.copy()
    env.update(PATH=str(a.bin_dir.resolve())+os.pathsep+env["PATH"],R_LIBS_USER=str(a.r_library.resolve()),
               OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")

    def base(release,input_name,fg,strict,q,merge,resolution=5000):
        flag="--contacts" if input_name.endswith(".bed") else "--map"
        return ["java","-jar",str(jar),"fit-hichip","call-original",flag,str(data/input_name),
                "--peaks",str(data/"peaks.bed"),"--chrom-sizes",str(data/"sizes.tsv"),"--source-dir",str(sources[release]),
                "--bin-dir",str(a.bin_dir.resolve()),"--r-library",str(a.r_library.resolve()),"--release",release,
                "--resolution",str(resolution),"--min-distance","20000","--max-distance","2000000",
                "--interaction-type",str(fg),"--background","strict" if strict else "loose","--fdr",q,"--merge",str(merge)]

    def direct(name,release,file,fg,strict,q,merge):
        target=root/("direct-"+name)
        config={("Bed" if file.endswith(".bed") else "COOL"):data/file,"PeakFile":data/"peaks.bed",
                "ChrSizeFile":data/"sizes.tsv","OutDir":target,"BINSIZE":5000,"IntType":fg,"LowDistThr":20000,
                "UppDistThr":2000000,"QVALUE":q,"UseP2PBackgrnd":int(strict),"BiasType":1,"MergeInt":merge,
                "Draw":0,"PREFIX":"FitHiChIP"}
        conf=root/(name+".conf")
        conf.write_text("".join(f"{key}={value}\n" for key,value in config.items()))
        status=run(["bash",str(sources[release]/"FitHiChIP_HiCPro.sh"),"-C",str(conf)],root,root/(name+".direct.log"),env)
        assert status==0,(name,"direct",status)
        return target

    def case(spec):
        name,release,file,fg,strict,q,merge=spec
        literal=format(Decimal(q),"f")
        dest=root/("package-"+name)
        with ThreadPoolExecutor(2) as pool:
            job=pool.submit(direct,name,release,file,fg,strict,literal,merge)
            status=run(base(release,file,fg,strict,q,merge)+["--out",str(dest)],root,root/(name+".package.log"),env)
            raw=job.result()
        assert status==0,(name,"packaged",status)
        source=json.loads((dest/"source.json").read_text())
        assert source["revision"]==PINS[release] and source["settings"]["QVALUE"]==literal
        rows=[]
        for typ in ((1,2,3,4) if fg==5 else (fg,)):
            scope=SCOPES[typ]
            d=raw/f"FitHiChIP_{scope}_b5000_L20000_U2000000"
            if typ==3:d=d/("P2PBckgr_1" if strict else "P2PBckgr_0")
            d=d/"Coverage_Bias/FitHiC_BiasCorr"
            names={"all.tsv":d/(STEM+".bed"),"significant.tsv":d/(STEM+"_Q"+literal+".bed")}
            if merge:names["merged.tsv"]=d/"Merge_Nearby_Interactions"/(STEM+"_Q"+literal+"_MergeNearContacts.bed")
            hashes={}
            for label,ref in names.items():
                actual=dest/scope/label
                assert actual.read_bytes()==ref.read_bytes(),(name,scope,label)
                hashes[label]=sha(actual)
            with names["all.tsv"].open() as f:
                stat=[(Decimal(r["P-Value_Bias"]),Decimal(r["Q-Value_Bias"])) for r in csv.DictReader(f,delimiter="\t")]
            assert stat and all(0<=p<=1 and 0<=v<=1 for p,v in stat)
            p,qs=zip(*stat)
            with names["significant.tsv"].open() as f:
                retained=[Decimal(r["Q-Value_Bias"]) for r in csv.DictReader(f,delimiter="\t")]
            assert retained==[v for v in qs if v<Decimal(q)]
            stats=dict(foreground=scope,rows=len(qs),significant=len(retained),p_min=str(min(p)),p_max=str(max(p)),
                       q_min=str(min(qs)),q_max=str(max(qs)),sha256=hashes)
            if merge:
                with names["merged.tsv"].open() as f:stats["merged"]=sum(1 for _ in f)-1
            rows.append(stats)
        if name=="zero":
            assert rows[0]["significant"]==0 and "zero interactions" in (dest/"WARNINGS.md").read_text()
        return dict(case=name,release=release,revision=PINS[release],input=file,cutoff_argument=q,
                    original_config_cutoff=literal,interaction_type=fg,strict=strict,merge=bool(merge),
                    direct_packaged_byte_identical=True,results=rows,dependencies=source["dependencies"])

    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        cases=list(pool.map(case,CASES))
    # Reproduce the formatting defect in the unmodified shell with an exponent-valued configuration.
    raw=direct("legacy-exponent","publication-era","measured.cool",1,False,"1e-20",0)
    rawfile=next(raw.rglob(STEM+"_Q1e-20.bed"))
    with rawfile.open() as f:
        bug=[Decimal(r["Q-Value_Bias"]) for r in csv.DictReader(f,delimiter="\t")]
    legacy=dict(raw_original_exponent="1e-20",original_retained=len(bug),numeric_eligible=sum(x<Decimal("1e-20") for x in bug),
                selected_sha256=sha(rawfile))
    assert legacy["original_retained"]==cases[-1]["results"][0]["rows"] and legacy["numeric_eligible"]==0
    negatives=[]
    for name,rel,file,bin_size,code,phrase in [
        ("historical-mcool","11.0","measured.mcool",5000,3,"cannot select"),
        ("invalid-resolution","publication-era","measured.mcool",10000,2,"resolution groups"),
        ("cool-size-mismatch","publication-era","measured.cool",10000,2,"differs"),
        ("missing-matrix","publication-era","absent.cool",5000,3,"unavailable")]:
        out=root/name
        status=run(base(rel,file,1,False,"0.01",0,bin_size)+["--out",str(out)],root,root/(name+".log"),env)
        warning=(out/"WARNINGS.md").read_text()
        assert status==code and phrase.lower() in warning.lower() and not (out/"products.tsv").exists(),(name,status,warning)
        negatives.append(dict(case=name,code=code,diagnostic_contains=phrase,published_scientific_products=False))
    report={"study_scope":"Authors' upstream human hg19 chr1 measured control. P013 mouse study comparisons are recorded separately.",
            "package_sha256":sha(jar),"cases":cases,"exponent_issue":legacy,"negative_controls":negatives,
            "inputs":{f.name:{"sha256":sha(f),"bytes":f.stat().st_size} for f in sorted(data.iterdir())
                      if f.name in {"contact.bed","peaks.bed","sizes.tsv","measured.cool","measured.mcool"}}}
    (root/"ORIGINAL-QUALIFICATION.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS",len(cases),"successful case pairs;",len(negatives),"negative controls")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="action",required=True)
    prep=sub.add_parser("prepare")
    for key in ("references","out"):prep.add_argument("--"+key,type=Path,required=True)
    check=sub.add_parser("qualify")
    for key in ("inputs","source-recent","source-tag","jar","bin-dir","r-library","out"):
        check.add_argument("--"+key,type=Path,required=True)
    check.add_argument("--workers",type=int,choices=range(1,5),default=2)
    args=parser.parse_args()
    (prepare if args.action=="prepare" else qualify)(args)
