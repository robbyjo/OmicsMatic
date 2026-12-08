"""Compare single-sample human X counts with the two named ANGSD sources and independent SAMtools pileups."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import struct
import subprocess

PACK=struct.Struct("<5i")
REGION="X:20000001-21000000"
STUDY_REGION="X:5000000-154900000"
PROFILES={
    "father-30": ("0.935","NA12889",REGION,30,30,True,True,False,0,0,0,1,2147483647),
    "gbr-30": ("0.935","HG00096",REGION,30,30,True,True,False,0,0,0,1,2147483647),
    "gbr-trim": ("0.944","HG00096",REGION,25,20,True,True,False,1,5,3,2,15),
    "gbr-relaxed": ("0.944","HG00096",REGION,0,0,False,False,False,0,0,0,2,15),
    "gbr-X0-old": ("0.935","HG00096",REGION,30,30,True,True,True,0,0,0,1,2147483647),
    "gbr-X0-new": ("0.944","HG00096",REGION,30,30,True,True,True,0,0,0,1,2147483647),
    "shimao-30": ("0.935","HRR1941582",STUDY_REGION,30,30,True,True,False,0,0,0,1,2147483647),
}
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def input_path(a,name):
    return (a.study/"prior"/"whole" if name=="HRR1941582" else a.original/"references")/(name+".bam")
def original_file(a,n):
    if n in ("father-30","gbr-30"):
        return a.original/"direct"/PROFILES[n][1]/"counts.icnts.gz"
    return a.stage/"direct"/n/"counts.icnts.gz"

def summarize(p):
    digest=hashlib.sha256();totals=[0]*4;sites=0;prev=0;max_depth=0
    with gzip.open(p,"rb") as f:
        while chunk:=f.read(20*8192):
            digest.update(chunk)
            for pos,a,c,g,t in PACK.iter_unpack(chunk):
                assert prev<pos and min(a,c,g,t)>=0 and a+c+g+t>0
                totals[0]+=a;totals[1]+=c;totals[2]+=g;totals[3]+=t
                max_depth=max(max_depth,a+c+g+t);sites+=1;prev=pos
    return dict(sites=sites,bases=sum(totals),A=totals[0],C=totals[1],G=totals[2],T=totals[3],
                max_depth=max_depth,uncompressed_sha256=digest.hexdigest())

def count_mpileup(text):
    bases=[0]*4;i=0
    while i<len(text):
        symbol=text[i];i+=1
        if symbol in b'ACGTacgt':
            bases[b"ACGT".index(bytes((symbol,)).upper())]+=1
        elif symbol==94:i+=1  # start-of-read followed by the encoded map quality
        elif symbol in (43,45):
            start=i
            while i<len(text) and 48<=text[i]<=57:i+=1
            i+=int(text[start:i])
        elif symbol not in b'.,*$#<>Nn=RrYyWwSsKkMmBbDdHhVv':raise ValueError("Unrecognized mpileup encoding")
    return bases

def independent(a,n,bam,profile):
    _,_,reg,mq,bq,bads,proper,unique,trim,trim5,trim3,lo,hi=profile
    # apply the project's aggregate comparison where mpileup can express the same read/base profile
    if unique or trim or trim5 or trim3:return None
    first,last=map(int,reg.split(":")[1].split("-"))
    args=["samtools","view","-u","-q",str(mq),"-F",str(4|1024|(512 if bads else 0))]
    if proper:args+=["-e","!(flag & 1) || (flag & 2)"]
    args +=[str(bam),reg]
    digest=hashlib.sha256();observed=0;bases=0
    with (a.stage/("samtools-"+n+".log")).open("xb") as log:
        with subprocess.Popen(args,stdout=subprocess.PIPE,stderr=log) as view:
            with subprocess.Popen(["samtools","mpileup","-B","-A","-x","--ff","0","-d","1000000","-Q",str(bq),"-"],
                                  stdin=view.stdout,stdout=subprocess.PIPE,stderr=log) as mp:
                view.stdout.close()
                for row in mp.stdout:
                    r=row.rstrip(b"\n").split(b"\t");pos=int(r[1])
                    if first<=pos<=last:
                        v=count_mpileup(r[4]);depth=sum(v)
                        if depth and lo<=depth<=hi:
                            digest.update(PACK.pack(pos,*v));observed+=1;bases+=depth
                assert mp.wait()==0
            assert view.wait()==0
    return dict(tool=subprocess.check_output(["samtools","--version-only"],text=True).strip(),
                sites=observed,bases=bases,uncompressed_sha256=digest.hexdigest())
def run(a,mode):
    selected={n:p for n,p in PROFILES.items() if not a.only or n in a.only}
    report={}
    for name,profile in selected.items():
        version,source,reg,mq,bq,bads,proper,unique,t,t5,t3,lo,hi=profile
        bam=input_path(a,source);identity=sha(bam)
        comp=original_file(a,name)
        out=a.stage/a.output/name
        binary=a.original/"runtime"/version/"angsd"
        if mode=="direct":
            if name not in ("father-30","gbr-30"):
                comp.parent.mkdir(parents=True,exist_ok=False)
                options=["-i",str(bam),"-r",reg,"-doCounts","1","-iCounts","1","-minMapQ",str(mq),"-minQ",str(bq)]
                options+=["-remove_bads",str(int(bads)),"-only_proper_pairs",str(int(proper)),"-uniqueOnly",str(int(unique))]
                options+=["-trim",str(t),"-trim5",str(t5),"-trim3",str(t3),"-setMinDepth",str(lo),"-setMaxDepth",str(hi)]
                with (comp.parent/"run.log").open("xb") as log:
                    subprocess.run([str(binary),*options,"-out",str(comp.parent/"counts")],stdout=log,stderr=log,check=True)
            original=summarize(comp);sam=independent(a,name,bam,profile)
            if sam is not None:assert sam["uncompressed_sha256"]==original["uncompressed_sha256"],(name,sam['sites'],original['sites'])
            report[name]=dict(source_version=version,source_binary_sha256=sha(binary),input_bam_sha256=identity,
                    bam_bases_counted=original["bases"],region=reg,parameters=dict(min_mapq=mq,min_baseq=bq,
                      remove_bads=bads,proper_pairs=proper,unique_only=unique,trim=t,trim5=t5,trim3=t3,min_depth=lo,max_depth=hi),
                    original=original,independent_samtools=sam)
        else:
            if out.exists():raise FileExistsError(out)
            out.parent.mkdir(parents=True,exist_ok=True)
            jar=a.jar.resolve()
            with (out.parent/(name+".log")).open("xb") as log:
                opts=["--bam",str(bam),"--region",reg,"--version",version,"--min-mapq",str(mq),"--min-baseq",str(bq),
                      "--remove-bads",str(bads).lower(),"--proper-pairs",str(proper).lower(),"--unique-only",str(unique).lower(),
                      "--trim",str(t),"--trim5",str(t5),"--trim3",str(t3),"--min-depth",str(lo),"--max-depth",str(hi),"--out",str(out)]
                subprocess.run(["java","-Xmx1g","-jar",str(jar),"angsd","counts",*opts],stdout=log,stderr=log,check=True)
            d=json.loads((a.stage/"direct.json").read_text())[name]
            native=summarize(out/"counts.icnts.gz")
            with (out/"metrics.tsv").open() as f:
                next(f);metrics={k:int(v) for k,v in (row.strip().split("\t") for row in f)}
            assert native==d["original"] and identity==d["input_bam_sha256"],(name,native["sites"],d["original"]["sites"])
            report[name]=dict(d,native=native,package_sha256=sha(jar),native_metrics=metrics,
                              exact_decompressed_bytes_match=True)
        assert sha(bam)==identity
        report[name]["input_sha256_rechecked"]=True
        print(mode,"completed",flush=True)
    return report

def publish_aggregate(records,out):
    if set(records)!=set(PROFILES) or not all(v["exact_decompressed_bytes_match"] and v["input_sha256_rechecked"] for v in records.values()):
        raise ValueError("Aggregate requires the complete verified dataset")
    packages={v["package_sha256"] for v in records.values()}
    assert len(packages)==1
    independent=[v for v in records.values() if v["independent_samtools"] is not None]
    assert all(v["independent_samtools"]["uncompressed_sha256"]==v["original"]["uncompressed_sha256"] for v in independent)
    summary=dict(status="PASS",package_sha256=packages.pop(),source_versions=sorted({v["source_version"] for v in records.values()}),
        human_reference_inputs=2,human_study_inputs=1,source_profile_comparisons=len(records),equal_decoded_binary_records=sum(v["original"]["sites"] for v in records.values()),
        equal_acgt_cells=sum(4*v["original"]["sites"] for v in records.values()),equal_record_bytes=sum(20*v["original"]["sites"] for v in records.values()),
        total_base_observations_across_profiles=sum(v["original"]["bases"] for v in records.values()),
        independent_samtools_profiles=len(independent),independent_exact_records=sum(v["original"]["sites"] for v in independent),
        all_input_hashes_rechecked=True,all_original_native_outputs_equal=True,
        scope="Totals combine repeated runs across profiles. Count order, coordinates and each A/C/G/T integer were compared using full decompressed-stream SHA-256. Individual estimates, positions, count vectors and output digests stay private.")
    with out.open("x") as f:json.dump(summary,f,indent=2);f.write("\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["direct","native"]);p.add_argument("stage",type=Path)
    p.add_argument("--original",type=Path,required=True);p.add_argument("--study",type=Path,required=True)
    p.add_argument("--only",choices=PROFILES,nargs="+");p.add_argument("--jar",type=Path);p.add_argument("--output",default="native")
    p.add_argument("--report",type=Path,required=True)
    p.add_argument("--public-report",type=Path,help="Optional aggregate-only report for all seven native cases")
    a=p.parse_args();a.stage=a.stage.resolve()
    if a.mode=="native" and a.jar is None:p.error("Select the published executable with --jar")
    if a.public_report and (a.mode!="native" or a.only):p.error("--public-report requires all native comparisons")
    records=run(a,a.mode)
    with a.report.open("x") as f:json.dump(records if a.mode=="direct" else {"status":"PASS","profiles":records},f,indent=2);f.write("\n")
    if a.public_report:publish_aggregate(records,a.public_report)
