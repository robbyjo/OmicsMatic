"""Compare signed FAME components at historical output precision and preserve separate unknown-seed examples."""
import argparse
from collections import Counter
import csv
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path
import re

LINE=re.compile(r"sigma\^2_(\d+):\s*(\S+)\s+se:\s*(\S+)")

def raw(p):
    out=[]
    for i,line in enumerate(p.read_text().splitlines()):
        m=LINE.fullmatch(line.strip())
        if not m or int(m[1])!=i:raise ValueError("Unexpected FAME output line in "+str(p))
        out.append({"vc":m[2],"se":m[3]})
    return out

def tsv(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))

def unit(value):
    x=Decimal(value)
    return float(Decimal(1).scaleb(x.adjusted()-5)) if x else 0.

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("stage","direct","native","adapter","out","table"):p.add_argument("--"+n,type=Path,required=True)
    a=p.parse_args();st=a.stage
    plan=json.loads((st/"STUDY-PANELS.json").read_bytes())
    runs=[json.loads((d/"run.json").read_bytes()) for d in [a.direct,a.native,a.adapter]]
    if any(r["status"]!="PASS" or r["clock_controlled_cases"]!=154 for r in runs) or runs[1]["jar_sha256"]!=runs[2]["jar_sha256"]:
        raise ValueError("Incomplete run or mixed JARs")
    result=[];fail=[];counts=Counter();maxabs={"vc":0.,"se":0.};anchor={};seeds={};observations={}
    for c in plan["cases"]:
        n=c["name"];orig=raw(a.direct/n/"raw.txt");adapter=tsv(a.adapter/n/"components.tsv");native=tsv(a.native/n/"components.tsv")
        if (a.direct/n/"raw.txt").read_bytes()!=(a.adapter/n/"original.results.txt").read_bytes():
            raise ValueError("Packaged original raw bytes differ at "+n)
        bins=len(plan["panels"][c["panel"]]["annotations"][c["annotation"]]["counts"])
        labels=["additive_"+str(i) for i in range(bins)]+["gxg","error"]
        if len(orig)!=len(labels) or [r["component"] for r in adapter]!=labels or [r["component"] for r in native]!=labels:
            raise ValueError("Component count or source order changed: "+n)
        if c["role"]=="archived example flags":
            old=raw(st/"fixture"/("archive-single.results" if bins==1 else "archive-multi.results"))
            anchor[n]={"archived":old,"replay":orig,"max_abs_difference":max(abs(float(rr[k])-float(q[k])) for rr,q in zip(orig,old) for k in ("vc","se")),
                       "reason":"The source README supplies flags and output, while its clock-derived projection seed was unrecorded."}
        if c["annotation"]=="one" and c["random_vectors"]==100:
            seeds[c["panel"],c["index"],c["seed"]]=float(orig[bins]["vc"])
        observations[n]=dict(gxg=orig[bins],bins=bins)
        for j,label in enumerate(labels):
            fieldrow=dict(case=n,panel=c["panel"],variant=c["variant"],index=c["index"],chromosome=c["chromosome"],position=c["position"],
                          annotation=c["annotation"],gxg_bin=c["gxg_bin"],probes=c["random_vectors"],seed=c["seed"],component=label)
            for engine,r in [("adapter",adapter[j]),("native",native[j])]:
                if (r["id"],int(r["index"]),r["chromosome"],r["position"])!=(c["variant"],c["index"],c["chromosome"],c["position"]):
                    raise ValueError("Focal identity differs: "+n+" / "+engine)
            for k in ("vc","se"):
                token=orig[j][k];want=float(token);got=float(native[j][k]);wrapped=float(adapter[j][k])
                fieldrow["original_"+k]=token;fieldrow["native_"+k]=native[j][k]
                counts["cells"]+=1
                if not all(map(math.isfinite,(want,got,wrapped))):
                    if not ((math.isnan(want) and math.isnan(got) and math.isnan(wrapped)) or (want==got==wrapped)):
                        fail.append([n,label,k,token,native[j][k],adapter[j][k]])
                    counts["nonfinite"]+=1;continue
                error=abs(got-want);maxabs[k]=max(maxabs[k],error)
                rounding=unit(token)/2
                if error<=rounding+1e-15:counts["within_printed_rounding"]+=1
                if wrapped!=want or error>rounding+2e-10*(1+abs(want)):
                    fail.append([n,label,k,token,native[j][k],adapter[j][k]])
                if got<0 and k=="vc":counts["negative_estimates"]+=1
            result.append(fieldrow)
    sens={}
    for (p,i,seed),v in seeds.items():
        if seed==946684801:
            baseline=seeds[(p,i,946684800)]
            sens[p]=dict(index=i,first_gxg_variance=baseline,second_gxg_variance=v,signed_change=v-baseline)
    with a.table.open("x",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(result[0]),delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(result)
    stats={}
    for key in plan["panels"]:
        subset=[c for c in plan["cases"] if c["panel"]==key]
        stats[key]=dict(cases=len(subset),focal_identities=len({c["variant"] for c in subset}),
                        one_bin_scans=sum(c["annotation"]=="one" for c in subset),two_bin_scans=sum(c["annotation"]=="two" for c in subset))
    out=dict(status="PASS" if not fail else "DISCREPANCIES",jar_sha256=runs[1]["jar_sha256"],original_binary_sha256=runs[0]["binary_sha256"],
             stage_source="cfdd03f241400ff9dc045370540204013d65fb99",direct_fixed_clock=154,direct_ordinary_clock_rows=raw(a.direct/"actual-clock/raw.txt"),
             packaged_native=154,packaged_original=154,byte_identical_original_outputs=154,component_rows=len(result),counts=dict(counts),
             discrepancies=len(fail),first_discrepancies=fail[:10],max_abs_against_printed=maxabs,panels=stats,
             measured_and_simulated_second_seed=sens,archived_example_replays=anchor,component_table_sha256=hashlib.sha256(a.table.read_bytes()).hexdigest(),
             scope="Upstream reports signed VC and analytic SE to six significant digits. Direct-to-adapter checks compare raw bytes; native values use half a unit at displayed precision plus a numerical allowance of 2e-10*(1+abs(original)).")
    with a.out.open("x",encoding="utf8") as f:json.dump(out,f,indent=2,allow_nan=False);f.write("\n")
    if fail:raise SystemExit("Numerical discrepancies are preserved in the receipt.")
if __name__=="__main__":main()
