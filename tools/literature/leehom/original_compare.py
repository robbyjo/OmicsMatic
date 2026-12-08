"""Compare source leeHom and the packaged CLI on 50,000 published Altai Neandertal read pairs."""
import argparse
import concurrent.futures
import gzip
import hashlib
import itertools
import json
import os
import re
from pathlib import Path
import subprocess

ROOT=Path("/tmp/omicsmatic-leehom-original-20261208")
REF=ROOT/"references"
FORWARD="AGATCGGAAGAGCACACGTCTGAACTCCAG"
REVERSE="GGAAGAGCGTCGTGTAGGGAAAGAGTGTAG"
CLOCK=ROOT/"runtime/fixed-clock/payload/usr/lib/x86_64-linux-gnu/faketime/libfaketime.so.1"
ENV=dict(os.environ,FAKETIME="2000-01-01 00:00:00",FAKETIME_DONT_FAKE_MONOTONIC="1",LD_PRELOAD=str(CLOCK))
REVS={"p025":"source","p071":"shimao"}
CASES={"p025-paired":("p025","paired"),"p025-single":("p025","single"),"p025-bam":("p025","bam"),
       "p025-prior":("p025","prior"),"p071-paired":("p071","paired"),"p071-bam":("p071","bam")}
READS=["reads.fq.gz","reads.fail.fq.gz"]
PAIRS=["reads_r1.fq.gz","reads_r2.fq.gz","reads_r1.fail.fq.gz","reads_r2.fail.fq.gz"]

def sha(path):
    with path.open("rb") as data:
        return hashlib.file_digest(data,"sha256").hexdigest()

def settings(name):
    rev,mode=CASES[name]
    runtime=ROOT/"runtime"/REVS[rev]/"src"
    multi=rev=="p071"
    source=[str(runtime/("leeHomMulti" if multi else "leeHom"))]
    if multi:
        source+=["-t","1"]
    source+=["-f",FORWARD]
    installed=ROOT/"installer-tests"/("fa36f20" if multi else "1.1.5")
    api=["--revision",rev,"--runtime",str(installed),"--driver","multi" if multi else "single","--adapter-forward",FORWARD]
    if mode!="single":
        source+=["-s",REVERSE]
        api+=["--adapter-reverse",REVERSE]
        if mode=="prior":
            source+=["--loc","5.1444983185","--scale","0.2885764766"]
            api+=["--location","5.1444983185","--scale","0.2885764766"]
        else:
            source+=["--ancientdna"]
            api+=["--ancient-dna","true"]
    source+=["--log","summary.txt"]
    if mode=="bam":
        path=str(REF/"rawAncientDNA.bam")
        source+=["-o","reads.bam",path]
        api+=["--bam",path]
    else:
        path=str(REF/"rawAncientDNA.f1.gz")
        source+=["-fq1",path]
        api+=["--r1",path]
        if mode!="single":
            path=str(REF/"rawAncientDNA.f2.gz")
            source+=["-fq2",path]
            api+=["--r2",path]
        source+=["-fqo","reads"]
    if rev=="p071":
        api+=["--min-overlap","11","--min-length","30"]
    return source,api

def execute(name,jar):
    source,api=settings(name)
    lane=ROOT/("package" if jar else "fixed")
    lane.mkdir(exist_ok=True)
    output=lane/name
    assert not output.exists()
    if jar:
        command=["java","-jar",str(jar),"leehom","original",*api,"--out",str(output)]
        with (lane/(name+".console")).open("xb") as log:
            subprocess.run(command,cwd=lane,stdout=log,stderr=subprocess.STDOUT,env=ENV,check=True)
    else:
        output.mkdir()
        with (output/"console.log").open("xb") as log:
            subprocess.run(source,cwd=output,stdout=log,stderr=subprocess.STDOUT,env=ENV,check=True)
    return name

def digest_product(path):
    if path.suffix==".gz":
        with gzip.open(path,"rb") as data:
            return hashlib.file_digest(data,"sha256").hexdigest()
    if path.suffix==".bam":
        with subprocess.Popen(["samtools","view","--no-PG",str(path)],stdout=subprocess.PIPE) as proc:
            result=hashlib.file_digest(proc.stdout,"sha256").hexdigest()
            assert proc.wait()==0
        return result
    return sha(path)

def fastq(path):
    with gzip.open(path,"rb") as f:
        while header:=f.readline():
            sequence=f.readline().rstrip(b"\r\n")
            plus,quality=f.readline(),f.readline().rstrip(b"\r\n")
            assert header.startswith(b"@") and plus.startswith(b"+") and len(quality)==len(sequence)
            yield header.split()[0][1:],sequence,quality

def pair_lengths():
    pairs={}
    for a,b in itertools.zip_longest(fastq(REF/"rawAncientDNA.f1.gz"),fastq(REF/"rawAncientDNA.f2.gz")):
        id_=a[0].removesuffix(b"/1")
        assert id_==b[0].removesuffix(b"/2") and id_ not in pairs
        pairs[id_]=(len(a[1]),len(b[1]))
    assert len(pairs)==50000
    return pairs

def bam_rows(path):
    with subprocess.Popen(["samtools","view","--no-PG",str(path)],stdout=subprocess.PIPE) as proc:
        for row in proc.stdout:
            f=row.rstrip(b"\n").split(b"\t")
            if not (int(f[1]) & 1) and any(v.startswith(b"FF:i:") and int(v[5:]) & 2 for v in f[11:]):
                yield f[0],f[9],f[10]
        assert proc.wait()==0

def selection(output,mode,lengths):
    if mode=="bam":
        raw,passed=bam_rows(output/"reads.bam"),bam_rows(output/"eligible-merged.bam")
    else:
        raw,passed=fastq(output/"reads.fq.gz"),fastq(output/"eligible-merged.fq.gz")
    counts=[0]*5
    for read in raw:
        a,b=lengths[read[0].removesuffix(b"/1") if mode!="bam" else read[0]]
        n=len(read[1])
        # Positions simultaneously covered by both mates in fragment coordinates.
        short_overlap=len(range(max(0,n-b),min(a,n)))<11
        short_length=n<30
        counts[0]+=1
        counts[2]+=short_overlap
        counts[3]+=short_length
        counts[4]+=short_overlap and short_length
        if not (short_overlap or short_length):
            assert next(passed)==read
            counts[1]+=1
    assert next(passed,None) is None
    head,row=(output/"study-filter.tsv").read_text().splitlines()
    assert head.split("\t")==["minimum_overlap","minimum_length","merged_clusters","eligible_merged","below_overlap","below_length","below_both"]
    assert list(map(int,row.split("\t")))==[11,30,*counts]
    return dict(zip(head.split("\t"),[11,30,*counts]))

def counters(path):
    counts={}
    for line in path.read_text().splitlines():
        if line.strip():
            m=re.fullmatch(r"(.+?)[ :]+(\d+)\s+[-.\d]+%",line.strip())
            assert m,line
            counts[m[1]]=int(m[2])
    return counts

def compare(jar):
    lengths=pair_lengths()
    report=dict(status="PASS",package_sha256=sha(jar),reference_sha256=sha(ROOT/"ORIGINAL-REFERENCE.json"),
                physical_clusters=len(lengths),seed=0,libc=os.confstr("CS_GNU_LIBC_VERSION"),profiles={},
                clock_check=subprocess.check_output(["date","+%s.%6N"],env=ENV,text=True).strip())
    assert report["clock_check"]=="946684800.000000"
    for case,(rev,mode) in CASES.items():
        direct,package=ROOT/"fixed"/case,ROOT/"package"/case
        assert json.loads((package/"analysis-status.json").read_bytes())["exit_code"]==0
        names=["summary.txt",*(["reads.bam"] if mode=="bam" else READS+(PAIRS if mode!="single" else []))]
        agree={}
        for f in names:
            if f=="summary.txt" and case=="p071-paired":
                continue  # Historical paired FASTQ worker/writer both increment the same unsynchronized counter.
            agree[f]=digest_product(direct/f)
            assert digest_product(package/f)==agree[f],(case,f)
        source,api=settings(case)
        entry=dict(original=source,adapter=api,agreement=agree,summary=(direct/"summary.txt").read_text().strip().splitlines(),
                   scope="decompressed FASTQ bytes, complete SAM alignment records including tags, and caller tally")
        if case=="p071-paired":
            ref,observed=counters(direct/"summary.txt"),counters(package/"summary.txt")
            a,b=ref.pop("Total reads"),observed.pop("Total reads")
            assert ref==observed and sum(ref.values())==50000 and 50000<=a<=100000 and 50000<=b<=100000
            entry["historical_tally"]={"direct_total":a,"packaged_total":b,"physical_clusters":50000,
                "exact_biological_counts":ref,"nominal_double_total":100000,
                "note":"Concurrent increments by the source worker and writer can be lost; percentage denominators follow each run's total."}
        if rev=="p071":
            entry["physical_selection"]=selection(package,mode,lengths)
        report["profiles"][case]=entry
    assert digest_product(ROOT/"direct/clocked/reads.fq.gz")==report["profiles"]["p025-paired"]["agreement"]["reads.fq.gz"]
    with (ROOT/"ORIGINAL-COMPARISON.json").open("x") as out:
        json.dump(report,out,indent=2)
        out.write("\n")
    print("PASS",len(CASES),"profiles;",sum(len(r["agreement"]) for r in report["profiles"].values()),"source products")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=["direct","package","compare"])
    p.add_argument("--jar",type=Path)
    args=p.parse_args()
    if args.phase=="compare":
        compare(args.jar.resolve(strict=True))
    else:
        jar=args.jar.resolve(strict=True) if args.phase=="package" else None
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
            print(list(pool.map(lambda n:execute(n,jar),CASES)))
