"""Compare a native-prepared HPRep library fit with the same chromosome of the original fit."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def normalized(directory, chrom):
    stats=directory/"normalized.txt"
    with stats.open() as f:
        if f.readline().split()!=["Chr","Bin1","Bin2","Obs_count","Exp_count","Normalized_count"]:
            raise ValueError("Unexpected normalized contact columns")
        result={}
        for line in f:
            labels=line.split()
            if labels[0]!=chrom:
                continue
            key=int(labels[1]),int(labels[2])
            if key in result:
                raise ValueError("Duplicate normalized bin pair")
            result[key]=tuple(map(float,labels[3:]))
    return result


def criteria(directory, chrom):
    with (directory/"information-criteria.tsv").open() as f:
        rows=[r for r in csv.DictReader(f,delimiter="\t") if r["CHR"]==chrom]
        if len(rows)!=2 or {r["SET"] for r in rows}!={"AND","XOR"}:
            raise ValueError("Incomplete fit criteria")
        return {r["SET"]:(float(r["AIC"]),float(r["BIC"])) for r in rows}


def compare(reference,native,chrom):
    a,b=normalized(reference,chrom),normalized(native,chrom)
    if not a or a.keys()!=b.keys():
        raise ValueError("Different normalized contact populations")
    fields=["observed_count","expected_count","normalized_count"]
    bad={name:0 for name in fields}
    max_diff={name:0.0 for name in fields}
    for key in a:
        for i,name in enumerate(fields):
            x,y=a[key][i],b[key][i]
            if not math.isfinite(x) or not math.isfinite(y):
                raise ValueError("Nonfinite normalized contact")
            max_diff[name]=max(max_diff[name],abs(x-y))
            if (x!=y if i==0 else not math.isclose(x,y,abs_tol=1e-9,rel_tol=1e-10)):
                bad[name]+=1
    same_criteria=criteria(reference,chrom)==criteria(native,chrom)
    return dict(status="PASS" if not any(bad.values()) and same_criteria else "DIFFERENT",
                chromosome=chrom,paired_contacts=len(a),same_row_order=list(a)==list(b),
                maximum_absolute_difference=max_diff,outside_tolerance=bad,
                tolerance=dict(observed="exact",absolute=1e-9,relative=1e-10),
                both_strata_printed_aic_bic_exact=same_criteria,
                reference_full_table_sha256=sha(reference/"normalized.txt"),
                native_prepared_chr_fit_sha256=sha(native/"normalized.txt"))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ("reference","native-prepared","out"):
        ap.add_argument("--"+key,type=Path,required=True)
    ap.add_argument("--chromosome",required=True)
    args=ap.parse_args()
    r=compare(args.reference,args.native_prepared,args.chromosome)
    with args.out.open("x") as f:
        json.dump(r,f,indent=2)
        f.write("\n")
    if r["status"]!="PASS":
        raise SystemExit("Fit differences exceed declared tolerances")
