"""Compare a public OmicsMatic JAR with independent original SciPy calls."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def numeric(observed, expected):
    actual = float(observed)
    reference = float(expected)
    if not math.isfinite(reference):
        equal = math.isnan(actual) if math.isnan(reference) else actual == reference
        return equal, None, None
    if not math.isfinite(actual):
        return False, None, None
    difference = abs(actual - reference)
    relative = difference / abs(reference) if reference else None
    return difference <= 2e-12, difference, relative


def run_case(case, version, matrix, output, jar, java):
    outdir = output / (case["case"] + "-" + case["method"] + "-" + case["alternative"] + "-" + case["nan_policy"])
    args = [str(java), "-XX:ActiveProcessorCount=1", "-Xmx256m", "-jar", str(jar),
            "scipy-stats", "correlate", "--matrix", str(matrix), "--method", case["method"],
            "--reference-version", version, "--out", str(outdir), "--no-config", "--no-log"]
    if case["alternative"] != "two-sided":
        args.extend(["--alternative", case["alternative"]])
    if case["method"] == "spearman":
        args.extend(["--nan-policy", case["nan_policy"]])
    proc = subprocess.run(args, capture_output=True, text=True)
    stderr = proc.stderr.strip()
    record = {key:case[key] for key in ("case","method","alternative","nan_policy","n")}
    record.update(reference=case["status"], source_warnings=case["warnings"], exit=proc.returncode)
    if case["status"] == "exception":
        record["expected_exception"] = case["exception"]
        record["upstream_message"] = case["message"]
        ok = proc.returncode == 2 and not (outdir / "correlations.tsv").exists()
    elif proc.returncode == 0:
        with (outdir / "correlations.tsv").open(newline="") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        assert len(rows)==1, (record,rows)
        row = rows[0]
        ok = row["feature_a"]=="X" and row["feature_b"]=="Y" and int(row["n"])==case["n"]
        record["output_n"] = int(row["n"])
        for name in ["statistic","pvalue"]:
            matches, delta, relative = numeric(row[name],case[name])
            if name=="pvalue" and 0 < float(case[name]) < 1e-6:
                matches = matches and relative is not None and relative <= 5e-6
            if name=="pvalue" and float(case[name])==0:
                matches = matches and float(row[name])==0
            ok = ok and matches
            record[name] = {"source":case[name],"native":row[name],"delta":delta,"relative":relative,"passed":matches}
    else:
        ok = False
    # Logs can contain private paths; keep short portable warning classes only.
    categories = [w["category"] for w in case["warnings"]]
    record["source_constant_warning"] = any("ConstantInputWarning" in c for c in categories)
    record["native_reported_constant"] = "constant" in (stderr + proc.stdout).lower()
    record["native_warning_signal"] = "warn" in (stderr + proc.stdout).lower()
    if record["source_constant_warning"]:
        ok = ok and record["native_reported_constant"]
    record["passed"] = bool(ok)
    if not ok:
        (output / (outdir.name+".log")).write_text(proc.stdout+"\n"+proc.stderr)
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar",required=True,type=Path)
    parser.add_argument("--java",default="java")
    parser.add_argument("--reference",nargs="+",required=True,type=Path,
                        help="One original_correlations.py output directory per version.")
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--workers",type=int,default=2)
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    suites={}
    for refdir in args.reference:
        suite=json.loads((refdir/"results.json").read_bytes())
        version=suite["scipy"]
        out=args.out/version
        out.mkdir()
        def one(case):
            return run_case(case,version,refdir/(case["case"]+".tsv"),out,args.jar,args.java)
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            checks=list(pool.map(one,suite["pairs"]))
        suites[version]={"total":len(checks),"passed":sum(c["passed"] for c in checks),"cases":checks}
        print(version,suites[version]["passed"],"/",len(checks),flush=True)
    case_count = sum(v["total"] for v in suites.values())
    passed_count = sum(v["passed"] for v in suites.values())
    expected_exceptions = sum(c["reference"] == "exception" for v in suites.values() for c in v["cases"])
    result={"case_count": case_count, "passed_count": passed_count,
            "failure_count": case_count-passed_count, "expected_source_exceptions": expected_exceptions,
            "status":"passed" if all(v["passed"]==v["total"] for v in suites.values()) else "differences",
            "jar_sha256":hashlib.sha256(args.jar.read_bytes()).hexdigest(),
            "source_script_sha256":suite["source_script_sha256"],
            "comparison_script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "absolute_tolerance":2e-12,"relative_tolerance_for_pvalues_below_1e-6":5e-6,
            "zero_pvalues_exact":True,"suites":suites}
    (args.out/"comparison.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    if result["status"]!="passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
