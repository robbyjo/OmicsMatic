"""Compare packaged native APEX operations to individual-level regression for exact input units."""
import argparse
import csv
import json
import math
import subprocess
from pathlib import Path

from geuvadis_upstream import digest, rows

def check(result, reference, fields):
    if result.keys()!=reference.keys():
        missing=sorted(reference.keys()-result.keys())[:4]
        extra=sorted(result.keys()-reference.keys())[:4]
        raise ValueError(f"Different result keys; missing {missing} and extra {extra}")
    maxima=[0.,0.,0.]
    for key,v in result.items():
        expected=reference[key]
        for i,(observed_field,expected_field) in enumerate(fields):
            a,b=float(v[observed_field]),float(expected[expected_field])
            if i==2:
                a,b=math.log10(a),math.log10(b)
            delta=abs(a-b)
            if not math.isfinite(delta): raise ValueError(f"Nonfinite discrepancy at {key}")
            maxima[i]=max(maxima[i],delta)
    return {"rows":len(result),"max_abs_beta":maxima[0],"max_abs_se":maxima[1],"max_abs_log10p":maxima[2],
            "within_tolerance":maxima[0]<1e-8 and maxima[1]<1e-8 and maxima[2]<1e-6}

def unique(table, key):
    out={key(r):r for r in table}
    if len(out)!=len(table): raise ValueError("Duplicate gene/variant or selected rank")
    return out

def swap(inputs, out):
    out.mkdir()
    changed="18:5247433:C:T"
    other="18:5247433:T:C"
    n=0
    for name,cols,number in (("scores",["variant"],"score"),("covariance",["variant1","variant2"],"covariance")):
        with (inputs/(name+".tsv")).open() as f,(out/(name+".tsv")).open("x",newline="") as g:
            reader=csv.DictReader(f,delimiter="\t")
            writer=csv.DictWriter(g,fieldnames=reader.fieldnames,delimiter="\t",lineterminator="\n")
            writer.writeheader()
            for r in reader:
                if r["gene"]=="ENSG00000263753" and r["study"]=="B":
                    for col in cols:
                        if r[col]==changed:
                            r[col]=other
                            r[number]=str(-float(r[number]))
                            n+=1
                writer.writerow(r)
    if n!=68: raise ValueError(f"Expected one reoriented score plus 67 covariances, got {n}")
    return n

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","regression","out"):
        ap.add_argument(name,type=Path)
    ap.add_argument("--flip",action="store_true")
    args=ap.parse_args()
    args.out.mkdir()
    inputs=args.regression
    count=0
    if args.flip:
        inputs=args.out/"allele-reversed"
        count=swap(args.regression,inputs)
    base=["java","-Xmx1g","-jar",str(args.jar),"apex-qtl"]
    key=lambda v:(v["gene"],v["variant"])
    rank=lambda v:(v["gene"],int(v["signal"]))
    ref=unique(rows(args.regression/"individual-marginal.tsv"),key)
    leads=unique(rows(args.regression/"individual-joint.tsv"),rank)
    result={}
    for mode in ("ivw0","ivw1","step","step-back"):
        out=args.out/mode
        if mode.startswith("ivw"):
            options=["marginal","--weight",mode]
        else:
            options=["stepwise","--covariance",str(inputs/"covariance.tsv"),"--pvalue","0.00001","--rsq","0.7"]
            if mode=="step-back":options.append("--backward")
        subprocess.run([*base,*options,"--scores",str(inputs/"scores.tsv"),"--out",str(out)],check=True,
                       stdout=subprocess.DEVNULL)
        weight=mode if mode.startswith("ivw") else "ivw0"
        table=unique(rows(out/"marginal.tsv"),key)
        metrics=check(table,ref,[("beta",weight+"_beta"),("se",weight+"_se"),("pvalue",weight+"_p")])
        v={"marginal":metrics,"marginal_sha256":digest(out/"marginal.tsv")}
        if mode.startswith("step"):
            actual=unique(rows(out/"signals.tsv"),rank)
            identities=[{"gene":k[0],"rank":k[1],"native":r["variant"],"R":leads[k]["variant"]} for k,r in actual.items() if k in leads and r["variant"]!=leads[k]["variant"]]
            v["different_variant_ids"]=identities
            v["joint"]=check(actual,leads,[("beta","beta"),("se","se"),("pvalue","p")])
            v["df_matches"]=all(float(r["residual_df"])==float(leads[k]["df"]) for k,r in actual.items())
            v["signals_sha256"]=digest(out/"signals.tsv")
        result[mode]=v
    report={"jar_sha256":digest(args.jar),"script_sha256":digest(Path(__file__)),"reference_scores_sha256":digest(args.regression/"scores.tsv"),
            "reference_covariance_sha256":digest(args.regression/"covariance.tsv"),"changed_orientation_fields":count,
            "tolerance":"absolute beta and SE <1e-8 and absolute log10(P) <1e-6","models":result}
    print(json.dumps(report,indent=2))
    if any(not v["marginal"]["within_tolerance"] or ("joint" in v and (not v["joint"]["within_tolerance"] or not v["df_matches"])) for v in result.values()):
        raise SystemExit("One or more effects or degrees of freedom differ from the independent R model")

if __name__=="__main__":
    main()
