"""Compare native power interpolation with the six original, plotted P035 disease-study curves."""
import argparse
import csv
import hashlib
import json
import math
import statistics
import subprocess
from pathlib import Path


def rows(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","fits","original","combined-adhd","combined-an","out"):
        parser.add_argument("--"+key,required=True,type=Path)
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    source=rows(args.original)
    report=[]
    by_key={(r["trait"],r["run"]):r for r in source}
    for observed in source:
        trait,case=observed["trait"],observed["run"]
        raw=(args.combined_adhd if trait=="ADHD" else args.combined_an) if case=="combined" else args.fits/case/(trait+".test1.json")
        stage=args.out/(trait+"-"+case)
        subprocess.run(["java","-jar",str(args.jar),"mixer","power","--input",str(raw),"--threshold","0.9","--out",str(stage)],check=True)
        measured=rows(stage/"power.tsv")[0]
        expected={"current_n":float(observed["original_current_n"]),"current_explained_fraction":float(observed["fraction_h2_at_current_n"]),
                  "target_fraction":float(observed["target_fraction"]),"n_at_target":float(observed["projected_effective_n"])}
        diff={}
        for key,val in expected.items():
            diff[key]=abs(float(measured[key])-val)
            if not math.isclose(float(measured[key]),val,rel_tol=1e-12,abs_tol=1e-15):raise ValueError((observed,key,measured[key]))
        if int(measured["grid_points"])!=50:raise ValueError("Expected all 50 original knots")
        reps_checked=0
        if case=="combined":
            projected=[]
            for i,r in enumerate(rows(stage/"power-replicates.tsv"),1):
                ref=by_key[(trait,f"rep{i}")]
                for k1,k2 in [("n_at_target","projected_effective_n"),("current_explained_fraction","fraction_h2_at_current_n")]:
                    if not math.isclose(float(r[k1]),float(ref[k2]),rel_tol=1e-12):raise ValueError((trait,i,k1))
                projected.append(float(ref["projected_effective_n"]))
                reps_checked+=1
            if reps_checked!=2 or not math.isclose(statistics.pstdev(projected),float(measured["replicate_n_at_target_sd"]),rel_tol=1e-12):
                raise ValueError("Incorrect replicate sample-size standard deviation.")
        report.append(dict(trait=trait,curve=case,native_minus_source_absolute=diff,combined_replicates_checked=reps_checked))
    with args.jar.open("rb") as f:sha=hashlib.file_digest(f,"sha256").hexdigest()
    output=dict(status="PASS",jar_sha256=sha,curves=len(report),grid_points_per_curve=50,
        all_nested_replicate_comparisons=sum(r["combined_replicates_checked"] for r in report),
        max_abs_n_at_target_difference=max(r["native_minus_source_absolute"]["n_at_target"] for r in report),comparisons=report)
    (args.out/"comparison.json").write_text(json.dumps(output,indent=2)+"\n")


if __name__=="__main__":
    main()
