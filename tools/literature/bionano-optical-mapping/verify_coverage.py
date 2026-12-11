"""Independent comparison of pooled, relative and normalized depth for every reference label."""
import argparse
import csv
from pathlib import Path
from statistics import median, fmean
import json
import math
from verify_cnv import records, digest

MISSING = {"","NA","NaN","."}

def number(text):
    return float("nan") if text in MISSING else float(text)

def key(row):
    return row["CMapId"], int(row["SiteID"]), int(row["LabelChannel"]), float(row["Position"])

def coverage(path):
    return {key(row):number(row["Coverage"]) for row in records(path,"CMapId") if int(row["LabelChannel"]) != 0}

def same(actual, expected):
    if math.isnan(expected):
        return actual == "NA"
    return math.isclose(float(actual),expected,rel_tol=1e-12,abs_tol=1e-12)

def verify(query, controls, output):
    sample = coverage(query)
    reported = {key(row):number(row["NormalizedCoverage"]) for row in records(query,"CMapId")
                if "NormalizedCoverage" in row and int(row["LabelChannel"]) != 0}
    differences = []
    pooled = dict.fromkeys(sample,0.0)
    for control in controls:
        depth = coverage(control)
        assert depth.keys() == sample.keys(), "Mismatched chromosome, site, channel or coordinate"
        for site, observed in depth.items():
            pooled[site] += observed
    baseline = median(x for x in pooled.values() if math.isfinite(x))
    assert baseline > 0
    checked = values = omitted = 0
    with output.open(encoding="utf8",newline="") as stream:
        for row in csv.DictReader(stream,delimiter="\t"):
            site = key(row)
            raw = sample.pop(site)
            total = pooled[site]
            scale = total / baseline
            status = ("missing-control" if math.isnan(total) else "zero-control" if total == 0
                      else "missing-query" if math.isnan(raw) else "ok")
            expected = raw * baseline / total if status == "ok" else float("nan")
            assert row["status"] == status and same(row["Coverage"],raw)
            assert same(row["pooled_control_depth"],total) and same(row["relative_control_depth"],scale)
            assert same(row["normalized_query_depth"],expected),site
            if status == "ok" and math.isfinite(reported.get(site,float("nan"))):
                differences.append(abs(expected-reported[site]))
            checked += 1
            values += status == "ok"
            omitted += status != "ok"
    assert not sample
    return dict(query_sha256=digest(query),controls_sha256=[digest(path) for path in controls],
                output_sha256=digest(output),median_pooled_depth=baseline,
                sites=checked,defined_normalized_depths=values,undefined_normalized_depths=omitted,
                deposited_comparison=dict(matched_finite_sites=len(differences),
                    mean_absolute_depth_difference=fmean(differences) if differences else None,
                    median_absolute_depth_difference=median(differences) if differences else None,
                    scope="The supplied two-cell-line technical panel differs from the deposited Solve control panel."))

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--query",required=True,type=Path)
    parser.add_argument("--control",action="append",required=True,type=Path)
    parser.add_argument("--output",required=True,type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.query,args.control,args.output)))
