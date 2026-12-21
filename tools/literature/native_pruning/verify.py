#!/usr/bin/env python3
"""Compare native partitions to original PLINK 2 on simulated founder panels."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import csv
import hashlib
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile

PINS=Path(__file__).resolve().with_name("versions.json")


def require(condition,message):
    if not condition:
        raise ValueError(message)


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def panel(d,markers,founders=60,children=0):
    """Markers use 0/1/2 allele counts or None. All data are simulated."""
    d.mkdir()
    n=founders+children
    records=[]
    for i in range(n):
        parents="0 0" if i<founders else "I0 I1"
        records.append(f"F I{i} {parents} {i%2+1} -9\n")
    (d/"panel.fam").write_bytes("".join(records).encode())
    data=bytearray(b"\x6c\x1b\x01")
    bim=[]
    for k,(chrom,pos,calls) in enumerate(markers):
        if len(calls)!=n:
            raise ValueError("Inconsistent simulated sample count")
        bim.append(f"{chrom} V{k} 0 {pos} A G\n")
        packed=bytearray((n+3)//4)
        for j,value in enumerate(calls):
            packed[j//4] |= {None:1,0:3,1:2,2:0}[value] << (2*(j%4))
        data.extend(packed)
    (d/"panel.bed").write_bytes(data)
    (d/"panel.bim").write_bytes("".join(bim).encode())


def make(d):
    def carrier(n):
        return [2]*n+[0]*(60-n)
    abc=[(1,100+i,carrier(n)) for i,n in enumerate([30,16,6])]
    xyz=[(2,100+i,carrier(n)) for i,n in enumerate([6,16,30])]
    panel(d/"chain",abc+xyz)
    a=carrier(30)
    b=carrier(10)  # r² with a is exactly .2
    edge=[(1,1,a),(1,250001,a),(1,250002,a),(2,1,b),(2,90,a),
          (3,1,[None]*60),(3,1,[1]*60),(3,55,[0]*60),(4,1,[None]*60),
          (5,1,a[:10]+[None]*50),(5,2,[None]*10+a[10:]),
          (6,1,[0,2]*15+[None]*30),(6,2,[None]*30+[0,2]*15),
          (7,1,a),(7,2,[2-v for v in a])]
    panel(d/"edge",edge)
    panel(d/"single",[(1,1,[None]*60),(1,260000,a),(2,4,b)])
    rng=random.Random(87912)
    markers=[]
    for chrom in (1,2,4):
        pos=100
        for i in range(93):
            pos+=rng.choice([0,35,1000,30000,179000,250001])
            if i%5==0:
                p=rng.uniform(.05,.95)
                base=[int(rng.random()<p)+int(rng.random()<p) for _ in range(147)]
            rate=rng.choice([0,.05,.15,.35,.55])
            row=[None if rng.random()<.13 else rng.randrange(3) if rng.random()<rate else v for v in base]
            markers.append((chrom,pos,row))
    mixed=d/"mixed"
    panel(mixed,markers,131,16)
    (mixed/"keep.txt").write_text("".join(f"F I{i}\n" for i in range(147) if i%6))
    (mixed/"extract.txt").write_text("".join(f"V{i}\n" for i in reversed(range(len(markers))) if i%7))


    # Match P244's candidate count without using individual study observations.
    large=[]
    for i in range(14750):
        if i%9==0:
            freq=rng.uniform(.05,.5)
            pattern=[int(rng.random()<freq)+int(rng.random()<freq) for _ in range(503)]
        # Mixtures of nearly identical, partially overlapping and independent SNPs.
        calls=pattern.copy()
        for _ in range((i%9)*48):
            calls[rng.randrange(503)]=rng.randrange(3)
        calls[i%503]=None
        large.append((1+i//680,1+(i%680)*4100,calls))
    panel(d/"large",large,503)


# Only the window and cutoff are taken from the publications. These runs do
# not simulate each cohort's selection, QC, ancestry or study design.
CASES=[
    ("P244-size","large",250,"kb",1,"0.2"),
    ("chain","chain",250,"kb",1,"0.2"),
    ("limits","edge",250,"kb",1,"0.2"),
    ("isolated","single",250,"kb",1,"0.2"),
    ("P244","mixed",250,"kb",1,"0.2"),
    ("R009","mixed",1000,"kb",1,"0.1"),
    ("R044","mixed",200,"kb",1,"0.5"),
    ("count","mixed",20,"variants",5,"0.2"),
    ("overlapping","mixed",5,"variants",1,"0.19"),
    ("disjoint","mixed",13,"variants",13,"0.25"),
    ("dense","mixed",3000,"kb",1,"0.018"),
    ("complete","mixed",17,"variants",7,"0.08"),
]


def invoke(d,cmd):
    p=subprocess.run(cmd,cwd=d,text=True,capture_output=True,timeout=300)
    if p.returncode:
        if p.returncode==3 and "SKIP3" in p.stderr:
            print(p.stderr,file=sys.stderr)
            raise SystemExit(3)
        raise ValueError(f"{cmd[0]} failed ({p.returncode}). {p.stderr[-500:]} {p.stdout[-300:]}")
    return p.stdout


def read(prefix):
    return tuple(Path(str(prefix)+"."+ext).read_text().splitlines() for ext in ["in","out"])


def prepare(d,opts):
    label,panel_name,size,unit,step,r2,mode=opts
    name=label+"-"+mode
    root=d/panel_name
    selection=["--bfile","panel"]
    ids=[line.split()[1] for line in (root/"panel.bim").read_text().splitlines()]
    if panel_name=="mixed" and label!="complete":
        selection+=["--keep","keep.txt","--extract","extract.txt"]
        selected=set((root/"extract.txt").read_text().splitlines())
        ids=[i for i in ids if i in selected]
    flags=["--window-size",str(size),"--window-unit",unit,"--r2",r2]
    params=[str(size)+("kb" if unit=="kb" else "")]
    if step!=1:
        flags+=["--step-size",str(step)]
        params+=[str(step)]
    params.append(r2)
    flags+=["--pair-order",mode]
    return name,root,selection,ids,flags,params


def verify(d,args,builds):
    results={}
    for case in CASES:
        for mode in ("legacy","backward"):
            name,root,selection,ids,flags,params=prepare(d,(*case,mode))
            folder=root/name
            invoke(root,[args.java,"-jar",args.jar.resolve(),"plink-tools","--task","prune",
                         "--engine","native",*selection,*flags,"--out",folder])
            observed=read(folder/"prune")
            with (folder/"decisions.tsv").open(encoding="utf-8") as f:
                audit=list(csv.DictReader(f,delimiter="\t"))
            require([r["SNP"] for r in audit]==ids,name+" lost or reordered an input")
            for i,kind in enumerate(["KEEP","DROP"]):
                require([r["SNP"] for r in audit if r["decision"].startswith(kind)]==observed[i],
                        name+" inconsistent "+kind+" list")
            require(len(observed[0])+len(observed[1])==len(ids),name+" incomplete partition")
            checks=[]
            for i,(exe,version) in enumerate(builds):
                prefix=name+"-original-"+str(i)
                invoke(root,[exe,*selection,"--indep-pairwise",*params,"--indep-order",
                             "1" if mode=="legacy" else "2","--threads","1","--memory","640","--out",prefix])
                control=read(root/(prefix+".prune"))
                require(observed==control,name+" versus "+version+" mismatched retained IDs "+
                        str(sorted(set(observed[0])^set(control[0]))[:12]))
                checks.append(version)
            if name=="chain-legacy":
                require(observed[0]==["V0","V2","V5"],"forward traversal")
            if name=="chain-backward":
                require(observed[0]==["V0","V5"],"reverse traversal")
            results[name]=dict(selected=len(ids),kept=len(observed[0]),removed=len(observed[1]),
                               options=flags,partition_sha256=hashlib.sha256(json.dumps(observed).encode()).hexdigest(),
                               matching_versions=checks)
    return results


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jar",required=True,type=Path)
    ap.add_argument("--java",default="java")
    ap.add_argument("--plink2",type=Path,action="append",default=[])
    ap.add_argument("--out",required=True,type=Path)
    args=ap.parse_args()
    if not args.plink2:
        raise FileNotFoundError("Specify one or more --plink2 executables from versions.json")
    pins=json.loads(PINS.read_text(encoding="utf-8"))
    builds=[]
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)
        for supplied in args.plink2:
            exe=supplied.resolve()
            digest=sha(exe)
            pin=next((p for p in pins["builds"] if p["exe_sha256"]==digest),None)
            require(pin,"Executable hash is absent from versions.json")
            version=invoke(d,[exe,"--version"]).splitlines()[0]
            require(pin["version"]==version and version not in [v for _,v in builds],
                    "Check duplicate or unexpected PLINK version "+version)
            builds.append((exe,version))
        make(d)
        result=verify(d,args,builds)
    out=dict(status="PASS",jar_sha256=sha(args.jar),versions_sha256=sha(PINS),
             comparisons=len(builds)*len(result),cases=result)
    with args.out.open("x",encoding="utf-8",newline="\n") as f:
        json.dump(out,f,indent=2)
        f.write("\n")
    print(out["comparisons"],"original PLINK 2 partitions matched")


if __name__=="__main__":
    try:
        main()
    except FileNotFoundError as e:
        print(f"SKIP3. Restore the JAR, Java and pinned PLINK executable. {e}",file=sys.stderr)
        sys.exit(3)
    except (OSError,ValueError,subprocess.TimeoutExpired) as e:
        print(f"FAIL2. Review versions, inputs and partition differences. {e}",file=sys.stderr)
        sys.exit(2)
