"""Compare both historical callers on authentic residual reads from the two study deposits."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
from native_compare import checked_products,records,source_counts


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","input","original-root","out"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--paper",choices=("P025","P071"),required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    rev=a.paper.lower(); options=json.loads((a.input/"args.json").read_bytes())
    aliases={"-f":"--adapter-forward","-s":"--adapter-reverse","-c":"--chimeras",
             "--ancientdna":"--ancient-dna","--allowMissing":"--allow-missing"}
    orig=[];native=[]
    for opt,val in options.items():
        if opt=="revision":
            if not str(val).startswith("fa36f20") and a.paper=="P071":raise ValueError("Unexpected Shimao source revision")
            continue
        if opt in ("ancientdna","allowMissing"):opt="--"+opt
        if opt not in aliases:raise ValueError("Unexpected archived historical option "+opt)
        if opt in ("--ancientdna","--allowMissing"):
            if val is False:continue
            orig+=[opt];native+=[aliases[opt],"true"]
        else:orig+=[opt,str(val)];native+=[aliases[opt],str(val)]
    inputs=[a.input/"R1.fastq",a.input/"R2.fastq"]
    base=a.original_root/"runtime"/("source" if a.paper=="P025" else "shimao")
    original=a.out/"original";original.mkdir()
    clock=a.original_root/"runtime/fixed-clock/payload/usr/lib/x86_64-linux-gnu/faketime/libfaketime.so.1"
    env=dict(os.environ,LD_PRELOAD=str(clock),FAKETIME="2000-01-01 00:00:00",FAKETIME_DONT_FAKE_MONOTONIC="1")
    cmd=[base/"src"/("leeHomMulti" if a.paper=="P071" else "leeHom"),*orig,"-fq1",inputs[0],"-fq2",inputs[1],"-fqo",original/"reads","--log",original/"summary.txt"]
    with (original/"console.log").open("x") as f:subprocess.run(cmd,env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
    result=a.out/"native"
    cmd=["java","-Xmx2g","-jar",a.jar,"leehom","process","--revision",rev,"--driver",("multi" if a.paper=="P071" else "single"),"--seed","0",*native,
         "--r1",inputs[0],"--r2",inputs[1],"--out",result]
    if a.paper=="P071":cmd+=["--min-overlap","11","--min-length","30"]
    with (a.out/"native.log").open("x") as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
    outputs=checked_products(result,original,True)
    with (result/"report.tsv").open() as f:ncounts={r["metric"]:int(r["clusters"]) for r in csv.DictReader(f,delimiter="\t")}
    counts=source_counts(original/"summary.txt")
    clusters=sum(1 for _ in inputs[0].open())//4
    if a.paper=="P071":
        assert ncounts["Total"]==2*clusters and clusters<=counts["Total"]<=2*clusters
        assert {k:v for k,v in counts.items() if k!="Total"}=={k:v for k,v in ncounts.items() if k!="Total"}
    else:assert ncounts==counts
    assert all(o["native_decoded_sha256"]==o["original_decoded_sha256"] for o in outputs.values())
    report={"status":"PASS","paper":a.paper,"accession":a.input.name,"source_material":"postprocessing residual paired reads",
            "clusters":clusters,"native_reported_total":ncounts["Total"],
            "jar_sha256":hashlib.sha256(a.jar.read_bytes()).hexdigest(),"source_categories":counts,"outputs":outputs}
    if a.paper=="P071":
        # These source groups have no key. The overlap is the span covered by both mates within the merged molecule.
        with inputs[0].open() as f1,inputs[1].open() as f2:
            lengths={}
            while h:=f1.readline():
                b1=f1.readline().strip();f1.readline();f1.readline()
                assert f2.readline()
                b2=f2.readline().strip();f2.readline();f2.readline()
                name=h[1:].split()[0].removesuffix("/1")
                if name in lengths:raise ValueError("Ambiguous read name in empirical postfilter control")
                lengths[name]=(len(b1),len(b2))
        wanted=hashlib.sha256();expected=0
        for h,s,sep,q in records(original/"reads.fq.gz"):
            name=h[1:].split()[0].decode();n=len(s.strip());l,r=lengths[name]
            overlap=max(0,min(n,l)-max(0,n-r))
            if overlap>=11 and n>=30:
                expected+=1
                for line in (h,s,sep,q):wanted.update(line)
        observed=hashlib.sha256();actual=0
        for record in records(result/"eligible-merged.fq.gz"):
            actual+=1
            for line in record:observed.update(line)
        assert expected==actual and wanted.digest()==observed.digest()
        report.update(eligible=actual,eligible_decoded_sha256=observed.hexdigest())
    (a.out/"comparison.json").write_text(json.dumps(report,indent=2)+"\n")
    print(a.paper,a.input.name,counts["Total"],"complete",flush=True)


if __name__=="__main__":
    main()
