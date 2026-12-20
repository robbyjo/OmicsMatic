"""Compare the Java implementation with REMETA 0.9.0 and P127 Supplementary Table 1."""
import argparse
from collections import Counter
import csv
from decimal import Decimal
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
import original


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def invoke(args, folder, flags):
    subprocess.run([args.java, "-jar", args.jar, "remeta", *flags, "--out", folder], check=True)
    assert json.loads((folder/"analysis-status.json").read_text())["exit_code"] == 0
    with (folder/"results.tsv").open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def controls(args, tmp, ref):
    flags = original.inputs(tmp)
    rows = invoke(args, tmp/"controls", flags + ["true"])
    expected = {(g,k,m):(Decimal(p),float(lp)) for g,k,m,p,lp in ref["rows"]}
    assert len(rows) == len(expected) == len(ref["rows"]) == 99
    logerr, relerr = [], []
    for r in rows:
        p, lp = expected.pop((r["gene"],r["group"],r["model"]))
        logerr.append(abs(lp-float(r["log10p"])))
        relerr.append(float(abs(Decimal(r["p"])/p-1)))
    assert not expected and max(logerr) < 5.1e-7 and max(relerr) < 5.1e-6, (max(logerr),max(relerr))
    with gzip.open(tmp/"controls/merged.htp.tsv.gz","rt") as f:
        merged = list(csv.DictReader(f, delimiter="\t"))
    assert len(merged) == ref["merged_rows"] == 178
    assert all(len(row) == 22 for row in merged)
    assert [int(r["Pos"]) for r in merged] == sorted(int(r["Pos"]) for r in merged)
    return dict(tests=len(rows),merged_rows=len(merged),max_log10_error=max(logerr),
                max_relative_error=max(relerr),result_sha256=sha(tmp/"controls/results.tsv"))


def study(args, tmp, ref):
    rows = invoke(args, tmp/"published", ["merge","--p127",args.table])
    with args.table.open() as f:
        data = list(csv.DictReader(f))
    reported = {(r["Name"],r["Trait"],k):r["Pval."+k] for r in data if r["Model"] == "GENE_P"
                for k in ("remeta","standard")}
    order = list(dict.fromkeys((r["Name"],r["Trait"],k) for r in data if r["Model"] != "GENE_P"
                               for k in ("remeta","standard")))
    original_results = dict(zip(order,map(float,ref["table_log10p"]),strict=True))
    assert len(data) == 588 and len(rows) == len(original_results) == len(reported) == 294
    errors = []
    stats = {}
    for source in ("remeta","standard"):
        subset = [r for r in rows if r["cohort"] == source]
        assert len(subset) == 147
        delta, changes = [], []
        for r in subset:
            key = (r["gene"],r["trait"],source)
            assert r["model"] == "GENE_P" and r["reported_p"] == reported.pop(key)
            lp = float(r["log10p"])
            errors.append(abs(lp-original_results.pop(key)))
            diff = lp+math.log10(float(r["reported_p"]))
            assert abs(diff-float(r["delta_log10p"])) < 1e-10
            delta.append((abs(diff),r["gene"],r["trait"]))
            if (float(r["p"]) < 2.5e-6) != (float(r["reported_p"]) < 2.5e-6):
                changes.append([r["gene"],r["trait"]])
        stats[source] = dict(pairs=len(subset),max_difference=max(delta),
                             differences_above_1e_4=sum(x[0] > 1e-4 for x in delta),
                             threshold_changes=changes,
                             reported_significant=sum(float(r["reported_p"]) < 2.5e-6 for r in subset),
                             calculated_significant=sum(float(r["p"]) < 2.5e-6 for r in subset))
    assert not original_results and not reported
    assert max(errors) <= 5.1e-7, max(errors)
    return dict(original_comparisons=len(errors),max_log10_error=max(errors),published=stats,
                result_sha256=sha(tmp/"published/results.tsv"))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--java",default="java")
    for key in ("jar","table","original","report"):
        parser.add_argument("--"+key,type=Path,required=True)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Use Python without -O to enable checks")
    ref = json.loads(args.original.read_text())
    assert ref["executable_sha256"] == original.SHA256
    assert sha(args.table) == original.PAPER_SHA256
    with tempfile.TemporaryDirectory() as d:
        result = dict(jar_sha256=sha(args.jar),table_sha256=sha(args.table),
                      original_sha256=sha(args.original),controls=controls(args,Path(d),ref),
                      study=study(args,Path(d),ref))
    with args.report.open("x") as f:
        json.dump(result,f,indent=2,sort_keys=True)
        f.write("\n")
    print(result["study"])


if __name__ == "__main__":
    main()
