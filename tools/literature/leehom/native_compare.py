"""Reproduce native and historical leeHom on the original empirical Altai Neanderthal FASTQs."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import os
from pathlib import Path
import re
import subprocess

FORWARD="AGATCGGAAGAGCACACGTCTGAACTCCAG"
REVERSE="GGAAGAGCGTCGTGTAGGGAAAGAGTGTAG"
CATEGORIES=("reads.fq.gz","reads.fail.fq.gz","reads_r1.fq.gz","reads_r2.fq.gz","reads_r1.fail.fq.gz","reads_r2.fail.fq.gz")
CASES=("altai-p025","altai-p071","altai-multi","default","prior","single","single-default","key","phred64")


def records(file):
    with gzip.open(file,"rb") as f:
        while h:=f.readline():
            s,sep,q=(f.readline() for _ in range(3))
            if not (h.startswith(b"@") and sep.startswith(b"+") and q and len(s.rstrip())==len(q.rstrip())):
                raise ValueError(f"Incomplete FASTQ record in {file}")
            yield h,s,sep,q


def checked_products(native,original,paired):
    results={}
    for name in CATEGORIES if paired else CATEGORIES[:2]:
        a,b=native/name,original/name
        ha,hb=hashlib.sha256(),hashlib.sha256()
        errors=[0]*4
        n=0
        for left,right in itertools.zip_longest(records(a),records(b)):
            if left is None or right is None: raise ValueError(f"Record count differs for {name} at record {n+1}")
            n+=1
            for j in range(4):
                ha.update(left[j]);hb.update(right[j]);errors[j]+=left[j]!=right[j]
        results[name]={"records":n,"differing_headers":errors[0],"differing_sequences":errors[1],
                       "differing_plus_lines":errors[2],"differing_qualities":errors[3],
                       "native_decoded_sha256":ha.hexdigest(),"original_decoded_sha256":hb.hexdigest()}
    return results


def subset(refs,dest,phred64):
    dest.mkdir()
    for original,name in zip(refs,("r1.fq.gz","r2.fq.gz")):
        with gzip.open(dest/name,"wb") as w:
            for h,s,sep,q in itertools.islice(records(original),4000):
                if phred64: q=bytes(c+31 for c in q.rstrip(b"\r\n"))+b"\n"
                w.writelines((h,s,sep,q))
    return [dest/"r1.fq.gz",dest/"r2.fq.gz"]


def profile(name):
    revision="p071" if name in {"altai-p071","altai-multi","single"} else "p025"
    opts=[]; original=[]
    if name not in ("default","single-default"):
        opts.extend(["--adapter-forward",FORWARD,"--adapter-reverse",REVERSE])
        original.extend(["-f",FORWARD,"-s",REVERSE])
    if name in {"altai-p025","altai-p071","altai-multi","key","phred64"}:
        opts.extend(["--ancient-dna","true"]); original.append("--ancientdna")
    if name=="prior":
        opts.extend(["--location","3.8","--scale","0.6"]); original.extend(["--loc","3.8","--scale","0.6"])
    if name=="key":
        opts.extend(["--key1","AC","--key2","TG","--allow-missing","true"]); original.extend(["-k","AC,TG","--allowMissing"])
    if name=="single":
        opts.extend(["--trim-cutoff","3"]); original.extend(["--trimCutoff","3"])
    if name=="phred64":
        opts.extend(["--quality-offset","64"]); original.append("--phred64")
    return revision,opts,original


def run(cmd,log,env=None):
    with log.open("x") as stream:
        subprocess.run(list(map(str,cmd)),env=env,stdout=stream,stderr=subprocess.STDOUT,check=True)


def source_counts(path):
    counts={}
    for line in path.read_text().strip().splitlines():
        key,count=re.fullmatch(r"(.+?)(?:\s+|:)(\d+)\s+[\d.eE+-]+%",line).groups()
        counts["Total" if key.strip()=="Total reads" else key.strip()]=int(count)
    if len(counts)!=7: raise ValueError("Incomplete original tally")
    return counts


def check_selection(native,original,refs,minimum_overlap,minimum_length):
    by_name={}
    for pair in itertools.zip_longest(*(records(ref) for ref in refs)):
        if None in pair: raise ValueError("Unequal input mate counts")
        keys=[r[0][1:].split()[0].removesuffix(suffix) for r,suffix in zip(pair,(b"/1",b"/2"))]
        if keys[0]!=keys[1] or keys[0] in by_name: raise ValueError("Ambiguous mate identifiers")
        by_name[keys[0]]=tuple(len(r[1].strip()) for r in pair)
    digest=hashlib.sha256()
    eligible=too_short=too_little_overlap=0
    for record in records(original/"reads.fq.gz"):
        key=record[0][1:].split()[0].removesuffix(b"/1")
        n=len(record[1].strip()); l,r=by_name[key]
        overlap=max(0,min(n,l)-max(0,n-r))
        if n<minimum_length: too_short+=1
        if overlap<minimum_overlap: too_little_overlap+=1
        if n>=minimum_length and overlap>=minimum_overlap:
            eligible+=1
            for line in record:digest.update(line)
    observed=hashlib.sha256(); count=0
    for record in records(native/"eligible-merged.fq.gz"):
        count+=1
        for line in record:observed.update(line)
    assert count==eligible>0 and observed.digest()==digest.digest()
    return {"eligible":eligible,"among_source_merges_below_min_length":too_short,
            "among_source_merges_below_min_overlap":too_little_overlap,"eligible_decoded_sha256":observed.hexdigest(),
            "minimum_overlap":minimum_overlap,"minimum_length":minimum_length}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","root","out"): p.add_argument("--"+key,required=True,type=Path)
    p.add_argument("--case",choices=CASES,required=True)
    a=p.parse_args()
    dest=a.out;dest.mkdir(parents=True,exist_ok=False)
    rev,opts,orig=profile(a.case)
    refs=[a.root/"references"/f"rawAncientDNA.f{i}.gz" for i in (1,2)]
    if not a.case.startswith("altai-"): refs=subset(refs,dest/"input",a.case=="phred64")
    paired=a.case not in ("single","single-default")
    clock=a.root/"runtime/fixed-clock/payload/usr/lib/x86_64-linux-gnu/faketime/libfaketime.so.1"
    env=dict(os.environ,LD_PRELOAD=str(clock),FAKETIME="2000-01-01 00:00:00",FAKETIME_DONT_FAKE_MONOTONIC="1")
    multi=a.case=="altai-multi"
    historical=a.root/"runtime"/("source" if rev=="p025" else "shimao")/"src"/("leeHomMulti" if multi else "leeHom")
    if multi: orig+=["-t","1"]
    native=dest/"native"
    if a.case=="altai-p025":
        oracle=a.root/"direct/clocked"
    else:
        oracle=dest/"original";oracle.mkdir()
        cmd=[historical,*orig,"-fq1",refs[0],"-fqo",oracle/"reads","--log",oracle/"summary.txt"]
        if paired: cmd+=["-fq2",refs[1]]
        run(cmd,oracle/"console.log",env)
    cmd=["java","-Xmx2g","-jar",a.jar,"leehom","process","--revision",rev,"--driver",("multi" if multi else "single"),"--seed","0",*opts,
         "--r1",refs[0],"--out",native]
    if paired: cmd+=["--r2",refs[1]]
    if a.case in ("altai-p071","altai-multi"): cmd+=["--min-overlap","11","--min-length","30"]
    run(cmd,dest/"native.log")
    results=checked_products(native,oracle,paired)
    direct=source_counts(oracle/"summary.txt")
    with (native/"report.tsv").open() as f:
        reported={r["metric"]:int(r["clusters"]) for r in csv.DictReader(f,delimiter="\t")}
    equal_counts=direct==reported
    if multi:
        clusters=sum(direct.values())-direct["Total"]
        equal_counts=(reported["Total"]==2*clusters and clusters<=direct["Total"]<=2*clusters
                      and all(reported[k]==direct[k] for k in direct if k!="Total"))
    equal=(equal_counts and all(b["native_decoded_sha256"]==b["original_decoded_sha256"] for b in results.values()))
    with a.jar.open("rb") as f: jar_hash=hashlib.file_digest(f,"sha256").hexdigest()
    with historical.open("rb") as f: binary_hash=hashlib.file_digest(f,"sha256").hexdigest()
    report={"status":"PASS" if equal else "FAIL","case":a.case,"revision":rev,"historical_binary_sha256":binary_hash,
            "jar_sha256":jar_hash,"reference_glibc_microsecond_seed":0,"native_counts":reported,"original_counts":direct,"outputs":results}
    if a.case in ("altai-p071","altai-multi"): report["study_selection"]=check_selection(native,oracle,refs,11,30)
    published={"default":("814e1a71931992ed532e5f29625176f5bb88486d","ebdcb73b523abb97cfb921a078810df6"),
               "single-default":("bb9ddeaba5810b88ccf00dcb284d2003a4462daa","3504df19437c13450a66aa9956984e34")}
    if a.case in published:
        commit,expected=published[a.case]
        with gzip.open(native/"reads.fq.gz","rb") as f:
            actual=hashlib.md5(b"".join(itertools.islice(f,60)),usedforsecurity=False).hexdigest()
        report["earlier_upstream_first_15"]={"commit":commit,"expected_md5":expected,"actual_md5":actual,"agrees":actual==expected}
        current_expected={"default":"52cf3385a07415c0c0b8ee9edbd973c5","single-default":"35604de7b1e1ca8098d05353dd80d9ee"}[a.case]
        report["independent_upstream_first_15"]={"version":"1.3.1","commit":"1828beb05548ccc4eb6766ac04b13b61f2cd3e6d",
                                                "expected_md5":current_expected,"actual_md5":actual,"agrees":actual==current_expected}
        assert actual==current_expected
    (dest/"comparison.json").write_text(json.dumps(report,indent=2)+"\n")
    print(a.case,report["status"],direct["Total"],{n:v["differing_sequences"] for n,v in results.items()},flush=True)
    if not equal: raise ValueError("Native and original output differs; inspect comparison.json")


if __name__=="__main__":
    main()
