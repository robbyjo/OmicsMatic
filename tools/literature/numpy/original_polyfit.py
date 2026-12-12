"""Compare the packaged degree-one fit with both public NumPy polyfit result modes."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import warnings

import numpy as np


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_points(path, cases):
    with path.open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("series","x","y"))
        for name,(x,y) in cases.items():
            writer.writerows((name,a,b) for a,b in zip(x,y))


def test_sets():
    nan, inf = math.nan, math.inf
    return {
        "age": ([3.4,6.6,12.9,21.4,30.9],[5,8,12,24,27]),
        "negative": ([-3,-2,-1,0,1,2,3],[9,4,1,0,2,5,11]),
        "zero_slope": ([-2,-1,0,1,2],[1,1,1,1,1]),
        "identity": ([1,2,3,4],[1,2,3,4]),
        "balanced_duplicates": ([-2,-2,2,2],[-3,-1,2,4]),
        "two_points": ([-1,2],[3,-2]),
        "one_point": ([2],[6]),
        "negative_one": ([-2],[8]),
        "constant_pos": ([3,3,3],[1,2,6]),
        "constant_neg": ([-4,-4,-4],[9,-1,7]),
        "rank_cutoff": ([2,2+2**-50,2-2**-50,2],[2,4,3,1]),
        "source_scale_large": ([1e80,2e80,3e80,4e80],[5,3,7,9]),
        "source_scale_small": ([1e-80,2e-80,3e-80,4e-80],[5,3,7,9]),
        "large_y": ([1,2,3,4],[1e295,2e295,-1e295,4e295]),
        "small_y": ([1,2,3,4],[1e-310,2e-310,-1e-310,4e-310]),
        "nan_response": ([1,2,3],[1,nan,3]),
        "infinite_response": ([1,2,3],[1,inf,3]),
        "negative_infinite_response": ([1,2,3],[1,-inf,3]),
        "nonfinite_single": ([-2],[inf]),
        "nonfinite_constant": ([2,2,2],[1,2,inf]),
        "nonfinite_two": ([1,2],[nan,3]),
    }


def original(x, y):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        coeff = np.polyfit(x, y, 1)
    diagnostic, residual, rank, singular, cutoff = np.polyfit(x, y, 1, full=True)
    if not np.array_equal(coeff,diagnostic,equal_nan=True):
        raise ValueError("Full and default upstream coefficients differ")
    return dict(slope=coeff[0], intercept=coeff[1], rank=int(rank), singular_1=singular[0],
                singular_2=singular[1] if len(singular)>1 else None, rcond=cutoff,
                residual_ss=residual[0] if len(residual) else None), [w.category.__name__ for w in caught]


def as_number(value):
    if value is None: return None
    return float(value) if math.isfinite(value) else str(float(value))


def close(a,b,scale):
    if a is None or b is None: return a is None and b is None
    if math.isnan(a) or math.isnan(b): return math.isnan(a) and math.isnan(b)
    if math.isinf(a) or math.isinf(b): return a == b
    return abs(a-b) <= 4e-12*max(abs(a),scale) + 5e-323


def compare(x,y,ref,row):
    max_y=max((abs(v) for v in y if math.isfinite(v)),default=0)
    max_x=max(abs(v) for v in x)
    # Absolute floors reflect the units of a near-zero fit coefficient.
    scales=dict(slope=max_y/max_x,intercept=max_y,rank=0,singular_1=1,singular_2=1,rcond=0,
                residual_ss=min(max_y,1e150)**2*1e-12)
    report={}
    for name,a in ref.items():
        b=float(row[name]) if row[name] else None
        report[name]=dict(original=as_number(a),native=as_number(b),passed=bool(close(a,b,scales[name])))
    return report


def run(args):
    if np.__version__ != args.version: raise ValueError("Select the requested NumPy version")
    root=args.out
    root.mkdir(parents=True,exist_ok=False)
    cases=test_sets()
    if args.points:
        cases={}
        with args.points.open() as stream:
            for row in csv.DictReader(stream,delimiter="\t"):
                x,y=cases.setdefault(row["series"],([],[]))
                x.append(float(row["x"])); y.append(float(row["y"]))
    points=root/"points.tsv"
    write_points(points,cases)
    prefix=["java","-jar",str(args.jar),"numpy","polyfit","--reference-version",args.version]
    def packaged(input_path,name):
        return subprocess.run(prefix+["--input",str(input_path),"--out",str(root/name),"--no-config","--no-log"],
                              capture_output=True,text=True)
    done=packaged(points,"native")
    if done.returncode: raise RuntimeError(done.stderr)
    with (root/"native"/"fits.tsv").open() as stream:
        native={r["series"]:r for r in csv.DictReader(stream,delimiter="\t")}
    if list(native)!=list(cases):raise ValueError("Output series/order changed")
    result={}
    for name,(x,y) in cases.items():
        ref,notes=original(x,y)
        row=native[name]
        values=compare(x,y,ref,row)
        rank_agrees=("RankWarning" in notes)==("RankWarning for "+name+"." in done.stderr)
        result[name]=dict(n=len(x),values=values,source_warnings=notes,rank_warning_agrees=rank_agrees,
                          passed=int(row["n"])==len(x) and rank_agrees and all(v["passed"] for v in values.values()))
    failures={}
    if not args.points:
        for name,x in {"all_zero":[0,0,0],"nonfinite_design":[1,math.nan,3],"subnormal_column":[1e-200,2e-200,3e-200]}.items():
            y=list(range(len(x)))
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    np.polyfit(x,y,1)
            except Exception as e: original_error=type(e).__name__
            else:raise ValueError("Expected original error for "+name)
            bad=root/(name+".tsv")
            write_points(bad,{name:(x,y)})
            run=packaged(bad,name)
            failures[name]=dict(source_exception=original_error,native_exit=run.returncode,
                actionable_series_diagnostic=name in run.stderr,passed=run.returncode==2 and name in run.stderr)
    response=dict(status="PASS" if all(v["passed"] for v in [*result.values(),*failures.values()]) else "FAILED",
                  numpy=np.__version__,jar_sha256=digest(args.jar),cases=result,expected_errors=failures,
                  input_sha256=digest(points),native_table_sha256=digest(root/"native"/"fits.tsv"))
    (root/"comparison.json").write_text(json.dumps(response,indent=2,allow_nan=False)+"\n")
    print(response["status"],np.__version__,sum(x["passed"] for x in result.values()),"of",len(result))
    return response["status"]!="PASS"


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--version",required=True)
    parser.add_argument("--points",type=Path,help="Compare real series from a series/x/y table")
    raise SystemExit(run(parser.parse_args()))
