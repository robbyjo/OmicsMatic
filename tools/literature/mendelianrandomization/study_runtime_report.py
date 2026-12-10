"""Check actual R and package versions in all original-adapter receipts and compare independent seeded draws."""
import argparse
import csv
import hashlib
import json
from pathlib import Path


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--package",type=Path,required=True)
    p.add_argument("--draws",type=Path,required=True)
    p.add_argument("--baseline-draws",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    report=json.loads((a.package/"STUDY-PACKAGE.json").read_text())
    versions={}
    for test in report["comparisons"]:
        case=test["case"]
        if case.endswith("-original"):
            rows=read(a.package/case/"runtime.tsv")
            runtime={r["component"]:r["version"] for r in rows}
            pair=(runtime["R"],runtime["MendelianRandomization"])
            expected=("4.3.2","0.9.0") if case.startswith("code") else ("4.2.1","0.7.0")
            if pair!=expected:
                raise ValueError((case,pair,expected))
            versions[case]=runtime
    score=lambda row: (row["source"],row["seed"])
    old={score(x):x for x in read(a.baseline_draws)}
    new={score(x):x for x in read(a.draws)}
    assert new.keys()==old.keys() and len(new)==193
    diffs={f:[abs(float(new[k][f])-float(old[k][f])) for k in new] for f in ["beta","se","p","Q"]}
    finite_diffs={field:{"max_absolute_difference":max(values),"draws_within_1e_11":sum(d<=1e-11 for d in values)}
                  for field,values in diffs.items()}
    record={"status":report["status"],"jar_sha256":report["jar_sha256"],"verified_original_runtime_versions":versions,
            "package_comparisons":report["comparisons"],"simulation_draws":len(new),
            "baseline_R":"4.6.2","source_comparator_R":"4.3.2",
            "simulation_R_version_comparison":finite_diffs,"baseline_draws_sha256":sha(a.baseline_draws),
            "historical_draws_sha256":sha(a.draws),
            "scope":"Package 0.7.0 and R 4.2.1 are both reported for P135. P177 reports R 4.3.2 without the package version; 0.9.0 is a compatibility comparator."}
    assert len(versions)==24 and len(report["comparisons"])==42
    a.output.write_text(json.dumps(record,indent=2)+"\n")


if __name__=="__main__":
    main()
