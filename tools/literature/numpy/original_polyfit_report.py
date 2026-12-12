"""Combine three independently generated original/native NumPy comparisons after checking their scope."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path


VERSIONS = ("1.21.6","1.22.4","1.24.4")


def checked(path, version, jar_sha, expected):
    content=path.read_bytes()
    d=json.loads(content)
    if d["status"]!="PASS" or d["numpy"]!=version or d["jar_sha256"]!=jar_sha or len(d["cases"])!=expected:
        raise ValueError("Unexpected release, JAR or results: "+str(path))
    for row in d["cases"].values():
        if not row["passed"] or not row["rank_warning_agrees"] or not all(p["passed"] for p in row["values"].values()):
            raise ValueError("Incomplete fit or warning match")
    return d,sha256(content).hexdigest()


def all_controls(root,jar):
    releases={}
    for v in VERSIONS:
        data,h=checked(root/("control-"+v)/"comparison.json",v,jar,21)
        if set(data["expected_errors"])!={"all_zero","nonfinite_design","subnormal_column"} or not all(
                r["passed"] for r in data["expected_errors"].values()):
            raise ValueError("Missing invalid-design coverage")
        releases[v]=dict(comparison_sha256=h,numeric_series=21,expected_error_count=3,
            rank_warnings=sum("RankWarning" in c["source_warnings"] for c in data["cases"].values()),
            cases=data["cases"],expected_errors=data["expected_errors"])
    return dict(status="PASS",jar_sha256=jar,versions=list(VERSIONS),numeric_series_across_versions=63,
                expected_failure_cases_across_versions=9,case_release_comparisons=72,
                numeric_fields_per_fit=7,independently_compared_fields=["slope","intercept","rank","singular_1","singular_2","rcond","residual_ss"],
                releases=releases)


def study(root,jar,figure,panels):
    drawn=json.loads(figure.read_bytes())
    expected=set(drawn["panels"])
    if len(expected)!=18 or drawn["age_medians"]!=360:raise ValueError("Incomplete figure")
    releases={}
    for v in VERSIONS:
        data,h=checked(root/("figure-"+v)/"comparison.json",v,jar,18)
        if set(data["cases"])!=expected or any(r["n"]!=20 for r in data["cases"].values()):
            raise ValueError("Different plotted panel or denominator")
        diffs={key:max(abs(r["values"][key]["native"]-r["values"][key]["original"])
                        for r in data["cases"].values()) for key in ("slope","intercept","residual_ss")}
        releases[v]=dict(comparison_sha256=h,full_rank_series=18,points=360,maximum_absolute_error=diffs,
                         native_results_sha256=data["native_table_sha256"],points_sha256=data["input_sha256"])
    direct={}
    for name in panels:
        replay=json.loads((root/name/"replay.json").read_bytes())
        data,h=checked(root/(name+"-native")/"comparison.json","1.22.4",jar,1)
        kind=replay["celltype"]
        if kind not in expected or set(data["cases"])!={kind} or data["cases"][kind]["n"]!=20:
            raise ValueError("Original held-out panel mismatch")
        fit=data["cases"][kind]["values"]
        if any(not math.isclose(fit[k]["original"],replay["original_polyfit"][i],rel_tol=1e-12,abs_tol=1e-12) for i,k in enumerate(("slope","intercept"))):
            raise ValueError("Different original fit for unchanged training script")
        direct[kind]=dict(replay,packaged_fit={k:fit[k] for k in ("slope","intercept")},comparison_sha256=h)
    return dict(status="PASS",jar_sha256=jar,article_numpy="1.21.6",archived_environment_numpy="1.22.4",
                doi="10.1038/s41586-024-08334-8",figure="2b",mice=20,cell_types=18,
                plotted_medians=360,printed_median_correlations_matched=18,
                figure_measurements_sha256=sha256(figure.read_bytes()).hexdigest(),results_by_release=releases,
                maximum_slope_difference_from_plotted_line=drawn["maximum_slope_difference"],
                maximum_intercept_difference_months_from_plotted_line=drawn["maximum_intercept_difference_months"],
                original_heldout_clock_replays=direct)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,required=True)
    parser.add_argument("--jar-sha256",required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--figure",type=Path)
    parser.add_argument("--clock-panels",nargs="*",default=[])
    args=parser.parse_args()
    data=(study(args.root,args.jar_sha256,args.figure,args.clock_panels) if args.figure
          else all_controls(args.root,args.jar_sha256))
    with args.out.open("x") as f:
        json.dump(data,f,indent=2,allow_nan=False)
        f.write("\n")
