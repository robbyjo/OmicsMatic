"""Validate all four fitted foregrounds on each mouse map/mask against packaged Java."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import numpy as np
import pandas as pd

from study_original import PEAKS

TYPES = ("Peak2Peak", "Peak2NonPeak", "Peak2ALL", "ALL2ALL")
STEM = "FitHiChIP.interactions_FitHiC"
KEYS = ["chr1", "s1", "e1", "chr2", "s2", "e2", "cc"]
TEST = ["p_Bias", "dbinom_Bias", "P-Value_Bias", "Q-Value_Bias"]


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(command, log):
    with log.open("w") as stream:
        subprocess.run([str(item) for item in command], stdout=stream,
                       stderr=subprocess.STDOUT, check=True)


def folders(root, label, category):
    parent = root / label / "results"
    candidates = list(parent.glob("FitHiChIP_" + category + "_b*/**/" + STEM + ".bed"))
    if len(candidates) != 1:
        raise ValueError(f"Expected one {label}/{category} original full table. Found {candidates}")
    full = candidates[0]
    sig = full.parent / (STEM + "_Q0.01.bed")
    merged = full.parent / "Merge_Nearby_Interactions" / (STEM + "_Q0.01_MergeNearContacts.bed")
    return full, sig, merged


def numeric_errors(left, right):
    x, y = np.asarray(left), np.asarray(right)
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("Nonfinite modeled mouse foreground")
    positive = (x > 0) & (y > 0)
    return {"max_abs": float(np.max(np.abs(x-y), initial=0)),
            "max_abs_log10_both_positive": float(np.max(np.abs(np.log10(x[positive])-np.log10(y[positive])), initial=0)),
            "zero_disagreements": int(np.count_nonzero((x == 0) != (y == 0)))}


def merged_comparison(original, tested):
    left = pd.read_csv(original, sep="\t", float_precision="round_trip")
    right = pd.read_csv(tested, sep="\t", float_precision="round_trip")
    if not list(left.columns) == list(right.columns) or left.shape != right.shape or left.shape[1] != 15:
        raise ValueError(f"Merged table shape/columns differ for {tested}")
    same = [c for c in left.columns if c not in TEST[-2:]]
    counts = {c: int(np.count_nonzero(left[c].to_numpy() != right[c].to_numpy())) for c in same}
    pq = {c: numeric_errors(left[c], right[c]) for c in TEST[-2:]}
    return {"rows": len(left), "unequal_numeric_or_text_fields_except_pq": sum(counts.values()),
            "probability_errors": pq, "sha256": digest(tested)}


def failure(root,label,category):
    log=(root/label/"run.log").read_text(errors="replace")
    if list((root/label/"results").glob("FitHiChIP_"+category+"_b*/**/"+STEM+".bed")):
        return None
    if "smoothing parameter value too small" in log and "Execution halted" in log:
        return {"panel":label,"foreground":category,"status":"UPSTREAM_FIT_FAILED",
                "error":"R smooth.spline: smoothing parameter value too small",
                "action":"Use adequate regional or genome-wide depth for this foreground; keep this missing fit excluded.",
                "direct_log_sha256":digest(root/label/"run.log")}
    raise ValueError(f"Unexplained missing direct fit {label}/{category}")


def native(args):
    args.out.mkdir(parents=True, exist_ok=False)
    def one(task):
        label, category = task
        failed=failure(args.direct,label,category)
        if failed: return failed
        work = args.out / (label + "_" + category)
        work.mkdir()
        full, selected, original_merge = folders(args.direct, label, category)
        stem = ["java", "-Xmx2g", "-jar", args.jar, "fit-hichip"]
        scored = work / "scores" / "scored.tsv"
        run(stem + ["score-expected", "--interactions", full, "--out", scored.parent], work / "score.log")
        merges = {}
        for source, data in (("source_q", full), ("native_q", scored)):
            directory = work / source
            run(stem + ["merge", "--interactions", data, "--resolution", 1000, "--fdr", ".01", "--out", directory],
                work / (source + ".log"))
            merges[source] = merged_comparison(original_merge, directory / "loops.tsv")
        def read(path):
            return pd.read_csv(path, sep="\t", usecols=KEYS+TEST, float_precision="round_trip")
        expected, actual = read(full), read(scored)
        if not expected[KEYS].equals(actual[KEYS]):
            raise ValueError(f"Input order, coordinates or raw counts differ for {label}/{category}")
        source_q = expected[TEST[-1]].to_numpy()
        java_q = actual[TEST[-1]].to_numpy()
        errors = {c: numeric_errors(expected[c],actual[c]) for c in TEST}
        result = {"panel": label, "foreground": category, "tested": len(expected),
                  "finite_pq": int(np.sum(np.isfinite(expected[TEST[-2]]) & np.isfinite(source_q))),
                  "significant": int(np.sum(source_q < .01)),
                  "q01_decision_mismatches": int(np.count_nonzero((source_q < .01) != (java_q < .01))),
                  "source_full_sha256": digest(full), "source_significant_sha256": digest(selected),
                  "source_merged_sha256": digest(original_merge), "native_scored_sha256": digest(scored),
                  "probability_errors": errors, "merged_using": merges}
        (work / "comparison.json").write_text(json.dumps(result, indent=2)+"\n")
        return result
    tasks = [(s+"-"+p, t) for p in PEAKS for s in ("MEF", "mESC") for t in TYPES]
    with ThreadPoolExecutor(args.workers) as pool:
        rows = list(pool.map(one, tasks))
    failures=[r for r in rows if r.get("status")=="UPSTREAM_FIT_FAILED"]
    rows=[r for r in rows if "tested" in r]
    accepted = all(r["q01_decision_mismatches"] == 0 and
        all(e["max_abs"] < 5e-10 for e in r["probability_errors"].values()) and
        all(m["unequal_numeric_or_text_fields_except_pq"] == 0 and
            all(e["max_abs"] < 5e-10 for e in m["probability_errors"].values())
            for m in r["merged_using"].values()) for r in rows)
    report = {"status": "PASS" if accepted else "REVIEW", "jar_sha256": digest(args.jar),
              "driver_sha256": digest(Path(__file__)), "panels": 8, "requested_foregrounds":32, "full_foregrounds": len(rows), "upstream_failures":failures,
              "tested": sum(r["tested"] for r in rows), "significant": sum(r["significant"] for r in rows),
              "merged": sum(r["merged_using"]["source_q"]["rows"] for r in rows),
              "warning": "Overlapping foregrounds and repeated peak masks reuse contacts. Totals count software comparisons.",
              "cases": rows}
    (args.out / "STUDY-NATIVE.json").write_text(json.dumps(report, indent=2)+"\n")


def compared_table(left_path,right_path):
    """Require scientific equivalence while retaining every nonidentical original byte stream."""
    left_hash=digest(left_path);right_hash=digest(right_path)
    record={"direct_sha256":left_hash,"package_sha256":right_hash,"identical":left_hash==right_hash}
    if record["identical"]:
        record["scientific_agreement"]=True
        return record
    a,b=(pd.read_csv(path,sep="\t",float_precision="round_trip") for path in (left_path,right_path))
    if a.shape!=b.shape or not list(a.columns)==list(b.columns):
        raise ValueError("Different table shape or column order in "+str(right_path))
    fitted={"exp_cc_Bias",*TEST}
    details={}
    for column in a:
        if a[column].equals(b[column]):continue
        changes=int(np.count_nonzero(a[column].to_numpy()!=b[column].to_numpy()))
        if column not in fitted:
            raise ValueError(f"Unanticipated difference in {right_path} column {column}")
        err=numeric_errors(a[column],b[column])
        details[column]={"different_values":changes,**err}
    decisions=int(np.count_nonzero((a["Q-Value_Bias"].to_numpy()<.01)!=(b["Q-Value_Bias"].to_numpy()<.01)))
    record.update({"rows":len(a),"columns":len(a.columns),"numeric_differences":details,
                   "cutoff_decision_mismatches":decisions,"scientific_agreement":decisions==0 and
                   all(error["max_abs"]<1e-10 and error["zero_disagreements"]==0 for error in details.values())})
    return record


def packaged(args):
    rows=[]
    runs=json.loads((args.packaged/"runs.json").read_text())
    statuses={r["run"]:r["status"] for r in runs}
    missing=[]
    for peak in PEAKS:
        for sample in ("MEF","mESC"):
            label=sample+"-"+peak
            for category in TYPES:
                name=label if statuses[label]=="PASS" else label+"--"+category
                failed=failure(args.direct,label,category)
                if failed is not None:
                    if statuses[name]!="FAIL2":
                        raise RuntimeError("Direct/package failure state differs for "+name)
                    missing.append(failed)
                    continue
                if statuses[name]!="PASS":
                    raise RuntimeError("Direct/package success state differs for "+name)
                loc=args.packaged/name
                with (loc/"products.tsv").open() as handle:
                    row,=[r for r in csv.DictReader(handle,delimiter="\t") if r["foreground"]==category]
                record={"panel":label,"foreground":category,"packaged_run":name}
                record.update({k:int(row[k]) for k in ("tested_rows","finite_p_q_rows","significant_rows","merged_rows")})
                for original,key in zip(folders(args.direct,label,category),("full","significant","merged"),strict=True):
                    record[key]=compared_table(original,loc/row[key])
                rows.append(record)
    identical=sum(r[k]["identical"] for r in rows for k in ("full","significant","merged"))
    agreement=sum(r[k]["scientific_agreement"] for r in rows for k in ("full","significant","merged"))
    report={"status":"PASS" if agreement==3*len(rows) and len(rows)+len(missing)==32 else "REVIEW",
            "scientifically_matching_tables":agreement,"numeric_absolute_tolerance_on_fitted_fields":1e-10,
            "required_exact":"All columns other than fitted expected-count/probability fields, all row order and Q < 0.01 decisions",
            "jar_sha256":digest(args.jar),"driver_sha256":digest(Path(__file__)),"packaged_runs":runs,
            "foregrounds":len(rows),"source_failures":missing,"byte_identical_tables":identical,
            "full_significant_merged_tables":3*len(rows),
            "tested":sum(r["tested_rows"] for r in rows),"finite_p_q":sum(r["finite_p_q_rows"] for r in rows),
            "significant":sum(r["significant_rows"] for r in rows),"merged":sum(r["merged_rows"] for r in rows),
            "cases":rows}
    args.out.write_text(json.dumps(report,indent=2)+"\n")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation",choices=["native","packaged"])
    for key in ("jar","direct","out"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--packaged",type=Path)
    parser.add_argument("--workers",type=int,default=3)
    args=parser.parse_args()
    if args.operation=="native":
        native(args)
    elif args.packaged is None:
        parser.error("Provide --packaged pointing to study_package.py outputs")
    else:
        packaged(args)


if __name__=="__main__":
    main()
