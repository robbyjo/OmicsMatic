"""Measure ordinary-clock and contemporary-source sensitivity on the same Altai library."""
import argparse
import itertools
import json
import subprocess
from original_compare import ENV, FORWARD, REVERSE, PAIRS, READS, ROOT, REF, fastq, sha, counters

REV="1828beb05548ccc4eb6766ac04b13b61f2cd3e6d"
CURRENT=ROOT/"runtime/current"
OUT=ROOT/"sensitivity"
def compare():
    baseline=ROOT/"fixed/p025-paired"
    pairs={}
    complement=bytes.maketrans(b"ACGTN",b"TGCAN")
    for a,b in zip(fastq(REF/"rawAncientDNA.f1.gz"),fastq(REF/"rawAncientDNA.f2.gz"),strict=True):
        pairs[a[0].removesuffix(b"/1")]=(a[1],a[2],b[1].translate(complement)[::-1],b[2][::-1])
    result={}
    for lane,folder in [("v115_ordinary_clock",ROOT/"direct/paired"),("v131_fixed_clock",OUT)]:
        all_files={}
        for filename in READS+PAIRS:
            counts=dict(records=0,different_sequences=0,different_qualities=0,different_bases=0)
            for a,b in itertools.zip_longest(fastq(baseline/filename),fastq(folder/filename)):
                assert a[0]==b[0] and len(a[1])==len(b[1])
                counts["records"]+=1
                counts["different_sequences"]+=a[1]!=b[1]
                counts["different_qualities"]+=a[2]!=b[2]
                if a[1]!=b[1]:
                    for i,(x,y) in enumerate(zip(a[1],b[1])):
                        if x==y:
                            continue
                        counts["different_bases"]+=1
                        if lane=="v115_ordinary_clock":
                            s,q,t,r=pairs[a[0]]
                            j=len(t)-len(a[1])+i
                            assert 0<=i<len(s) and 0<=j<len(t) and q[i]==r[j] and {x,y}=={s[i],t[j]}
            all_files[filename]=counts
        historical=counters(baseline/"summary.txt")
        observed=counters(folder/"summary.txt")
        assert {k:observed[k] for k in historical}==historical
        assert all(n==0 for k,n in observed.items() if k not in historical)
        result[lane]=all_files
    assert all(v["different_qualities"]==0 for v in result["v115_ordinary_clock"].values())
    assert subprocess.check_output(["git","-C",str(CURRENT),"rev-parse","HEAD"],text=True).strip()==REV
    receipt=dict(status="PASS",current_revision=REV,current_tag="1.3.1",current_bin_sha256=sha(CURRENT/"src/leeHom"),
        build="git clone --recursive --branch 1.3.1 https://github.com/grenaud/leeHom.git; make -j2",
        submodules=subprocess.check_output(["git","-C",str(CURRENT),"submodule","status","--recursive"],text=True).splitlines(),
        matched_cluster_summary=counters(OUT/"summary.txt"),profile="The authors' paired benchmark settings; 50,000 Altai clusters.",
        comparison="All six FASTQ outputs, in cluster order, relative to the historical fixed-clock control. Every changed ordinary-clock base was one of the two observed bases at an equal-quality disagreement.",
        comparisons=result)
    with (ROOT/"ORIGINAL-SENSITIVITY.json").open("x") as out:
        json.dump(receipt,out,indent=2)
        out.write("\n")
    print({k:sum(v["different_bases"] for v in files.values()) for k,files in result.items()})

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--execute",action="store_true")
    args=p.parse_args()
    if args.execute:
        OUT.mkdir()
        cmd=[str(CURRENT/"src/leeHom"),"-f",FORWARD,"-s",REVERSE,"--ancientdna","--log","summary.txt","-fq1",
             str(REF/"rawAncientDNA.f1.gz"),"-fq2",str(REF/"rawAncientDNA.f2.gz"),"-fqo","reads"]
        with (OUT/"console.log").open("x") as log:
            subprocess.run(cmd,cwd=OUT,stdout=log,stderr=subprocess.STDOUT,env=ENV,check=True)
    compare()
