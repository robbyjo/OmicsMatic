"""Validate the packaged eligibility and overlap commands on every printed P035 study row."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path


def read(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar","tables","out"):
        parser.add_argument("--"+name,required=True,type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    for cmd in ("eligibility","overlap"):
        subprocess.run(["java","-jar",str(args.jar),"mixer",cmd,"--input",str(args.tables/(cmd+"-input.tsv")),
                        "--out",str(args.out/cmd)],check=True)
    src = read(args.tables/"univariate.tsv")
    native = read(args.out/"eligibility/eligibility.tsv")
    for row, check in zip(native, src, strict=True):
        assert row["trait"] == check["trait"] and row["override_reason"] == check["override_reason"]
        assert math.isclose(float(row["computed_product"]),float(check["computed_product"]),abs_tol=2e-10)
        assert float(row["decision_product"]) == float(row["reported_product"]) == float(check["reported_product"])
        assert row["threshold_pass"] == str(bool(int(check["threshold_pass_from_reported"]))).lower()
        assert row["selected"] == str(bool(int(check["included"]))).lower()
    pairs = read(args.out/"overlap/overlap.tsv")
    deltas = {k:[] for k in ("total1","total2","dice","rg","fraction_concordant_within_shared","shared_over_trait1","shared_over_trait2")}
    for row,check in zip(pairs,read(args.tables/"rounded-comparison.tsv"),strict=True):
        assert (row["trait1"],row["trait2"]) == (check["trait1"],check["trait2"])
        u,v,s=map(float,(row["unique1"],row["unique2"],row["shared"]))
        oracle = dict(total1=u+s,total2=v+s,shared_over_trait1=s/(s+u),shared_over_trait2=s/(s+v))
        oracle.update({k:float(check["derived_"+k]) for k in ("dice","rg","fraction_concordant_within_shared")})
        for k,value in oracle.items():
            delta = abs(float(row[k])-value)
            if delta>1e-12:raise ValueError((row["trait1"], row["trait2"], k, delta))
            deltas[k].append(delta)
    with args.jar.open("rb") as stream:
        sha = hashlib.file_digest(stream,"sha256").hexdigest()
    report = dict(status="PASS",jar_sha256=sha,univariate_compared=len(src),strict_threshold_selected=sum(r["threshold_pass"]=="true" for r in native),
                  after_one_study_exception=sum(r["selected"]=="true" for r in native),rounded_an_vs_reported={
                      k:next(r for r in native if r["trait"]=="AN")[k] for k in ("computed_product","reported_product","threshold_pass","selected")},
                  pairs_compared=len(pairs),scalar_comparisons=sum(map(len,deltas.values())),
                  max_absolute_difference_by_derived_field={k:max(v) for k,v in deltas.items()})
    (args.out/"comparison.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":main()
