"""Compare all seven normal FTO CLI contrasts to the direct original fits saved by logistf_study.R."""
import argparse
import csv
import json
import math
from pathlib import Path


def rows(directory, name):
    with (directory / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def compare(results, directory, engine):
    maximum = {}
    profiles = {}
    for design, model in results["fitted"].items():
        for test in model["tests"]:
            case = design + "-" + test["term"]
            out = directory / case
            coefficients = rows(out,"coefficients.tsv")
            expected = model["coefficients"]
            if [r["term"] for r in coefficients] != [r["term"] for r in expected]:
                raise ValueError("Unexpected coefficient order: "+case)
            errors = {}
            se_column = "ordinary_fisher_se" if engine == "native" else "stock_se"
            for label, reference in [("estimate","stock"),("std_error",se_column)]:
                errors[label]=max(abs(float(r[label])-s[reference]) for r,s in zip(coefficients,expected))
            profile, = rows(out,"profile.tsv")
            hypothesis, = rows(out,"test.tsv")
            if profile["term"] != test["term"] or hypothesis["term"] != test["term"] or float(hypothesis["null_value"]) != 0 or float(profile["confidence"]) != .95:
                raise ValueError("Wrong term or confidence level: "+case)
            for label, reference in [("penalized_loglik_full","full"),("penalized_loglik_constrained","null"),
                                     ("likelihood_ratio","lr"),("p_value","p")]:
                errors[label]=abs(float(hypothesis[label])-test["stock_"+reference])
            errors["log_p_value"]=abs(float(hypothesis["log_p_value"])-math.log(test["stock_p"]))
            for side in ("lower","upper"):
                errors["profile_"+side]=abs(float(profile[side])-test["stock_"+side])
            if any(not math.isfinite(v) or v>1e-5 for v in errors.values()):
                raise ValueError(f"Absolute error exceeds tolerance in {case}: {errors}")
            for label, value in errors.items():
                maximum[label]=max(maximum.get(label,0),value)
            profiles[case]=errors
    return dict(tested_contrasts=len(profiles),per_contrast=profiles,maximum_absolute_errors=maximum)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results",type=Path,required=True)
    p.add_argument("--engine",choices=("original","native"),required=True)
    p.add_argument("--runs",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    result=compare(json.loads(args.results.read_text(encoding="utf-8")),args.runs,args.engine)
    with args.out.open("x",encoding="utf-8") as out:
        json.dump(result,out,indent=2)
        out.write("\n")
