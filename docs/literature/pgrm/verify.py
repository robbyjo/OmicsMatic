# SPDX-License-Identifier: GPL-3.0-or-later
"""Run PGRM package comparisons in a new directory. Optional TPMI Table S3 audit."""
import argparse
import collections
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

if not __debug__:
    raise SystemExit("Run without -O to enable all comparisons.")


def sha(path):
    with path.open("rb") as fd:
        return hashlib.file_digest(fd, "sha256").hexdigest()


def rows(path):
    with path.open("r", newline="", encoding="utf-8-sig") as fd:
        return list(csv.DictReader(fd, delimiter="\t"))


def audit_table(path):
    """Audit published marginal counts and rates. No study participants are inferred."""
    import openpyxl
    digest = sha(path)
    assert digest == "40854e9ee36bdce7ed60e923180addc21fa514eaeaa328e28ce7ebdc361001f7"
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        data = list(book["Table.S3"].iter_rows(values_only=True))
    finally:
        book.close()
    assert len(data) == 92 and data[1][2] == "EAS" and data[1][7] == "ALL"
    assert data[2][0] == "Phecode" and data[3][1] == "Total"
    categories, phenotypes = data[4:17], data[17:]
    assert {x[0] for x in categories} == {None} and len({x[1] for x in categories}) == 13
    assert len({x[0] for x in phenotypes}) == 75 and phenotypes[0][0] == "010"
    audit = {"article": "10.1038/s41586-025-09350-y", "sheet": "Table.S3", "sha256": digest,
             "scope": "Published aggregates only. Individual power estimates and powered counts are unavailable.",
             "categories": len(categories), "phecodes": len(phenotypes)}
    for col, key, headline in [(2,"EAS",(563,430,0.764,0.782,0.7817)),
                               (7,"ALL",(1911,992,0.519,0.6052,0.6237))]:
        assert data[3][col:col+5] == headline
        tested, replicated, rr, powered_rr, aer = headline
        assert abs(replicated/tested-rr) <= 0.0005
        for block in (categories, phenotypes):
            assert tuple(sum(r[k] for r in block) for k in [col,col+1]) == (tested, replicated)
        empty = 0
        for row in categories+phenotypes:
            n, k, rate, powered, ratio = row[col:col+5]
            assert int(n) == n and int(k) == k and 0 <= k <= n
            assert 0 <= powered <= 1 and math.isfinite(ratio) and ratio >= 0
            if n == 0:
                assert rate == powered == ratio == 0
                empty += 1
            else:
                assert abs(k/n-rate) <= 1e-12, (key,row[0],row[1],k,n,rate)
        audit[key] = dict(tested=tested, replicated=replicated, unadjusted_rr=replicated/tested,
                          displayed_rr=rr, reported_powered_rr=powered_rr, reported_aer=aer,
                          zero_tested_rows=empty, checked_nonempty_subgroups=88-empty)
    # The article highlights these three category AERs as percentages.
    highlighted = {"endocrine":88.68,"metabolic/heme":84.62,"respiratory":23.53}
    for name, percent in highlighted.items():
        ratio, = [row[6] for row in categories if row[1] == name]
        assert round(100*ratio,2) == percent
    audit["reported_eas_category_aer_pct"] = highlighted
    return audit


def keyed(path, keys):
    data = rows(path)
    by_id = {tuple(row[k] for k in keys):row for row in data}
    assert data and len(data) == len(by_id), ("empty or duplicate rows", path)
    return by_id


def check_number(got, expected, key, col, *, absolute=2e-13):
    if expected in ("NA", "NaN"):
        assert got in ("NA", "NaN"), (key, col, expected, got)
        return 0.
    observed, target = float(got), float(expected)
    assert math.isfinite(observed) and math.isfinite(target), (key, col, got, expected)
    assert math.isclose(observed, target, rel_tol=2e-13, abs_tol=absolute), (key, col, got, expected)
    return abs(observed-target)


def annotations(observed, reference):
    keys = ["assoc_ID","SNP","phecode"]
    ref = keyed(reference, keys)
    actual = keyed(observed, keys)
    assert actual.keys() == ref.keys(), ("association IDs, variant or phenotype changed",
                                         len(actual), len(ref))
    errors = collections.defaultdict(float)
    for key, row in ref.items():
        a = actual[key]
        for col in ["category_string","ancestry","risk_allele_dir","rep","powered","CI_overlap"]:
            assert a[col] == row[col], (key, col, a[col], row[col])
        for col in ["Power","rOR","rL95","rU95"]:
            errors[col] = max(errors[col], check_number(a[col], row[col], key, col))
    return dict(associations=len(ref),
                input_pairs=len({key[1:] for key in ref}),
                ci_class_counts=dict(collections.Counter(row["CI_overlap"] for row in ref.values())),
                matched_ancestries=dict(collections.Counter(row["ancestry"] for row in ref.values())),
                missing_power=sum(row["Power"] == "NA" for row in ref.values()),
                max_abs_error=dict(errors))


def rates(observed, reference):
    keys = ["level","group"]
    ref = keyed(reference, keys)
    actual = keyed(observed, keys)
    assert actual.keys() == ref.keys(), ("rate groups changed", actual.keys() ^ ref.keys())
    maximum = 0.
    for key, row in ref.items():
        a = actual[key]
        for col in ["tested","replicated","powered","powered_replicated","with_power","actual"]:
            assert int(a[col]) == int(row[col]), (key, col, a[col], row[col])
        for col in ["rr","powered_rr","powered_rate","expected","aer"]:
            maximum = max(maximum, check_number(a[col], row[col], key, col))
    return dict(groups=dict(collections.Counter(k[0] for k in ref)),
                undefined_powered_rates=sum(row["powered_rr"] in ("NA","NaN") for row in ref.values()),
                overall={k:float(v) for k,v in ref[("overall","all")].items() if k not in keys},
                max_abs_error=maximum)


def run(label, *options, expect=0):
    out = root/label
    proc = subprocess.run([args.java, "-jar", args.jar, "pgrm", *options,
                           "--out", out, "--no-log", "--no-config"],
                          check=False, capture_output=True, text=True, timeout=600)
    assert proc.returncode == expect, (label, proc.returncode, proc.stderr[-1200:])
    assert json.loads((out/"analysis-status.json").read_text())["exit_code"] == expect
    if expect:
        assert ("SKIP3" if expect == 3 else "FAIL2") in proc.stderr
        assert not list(out.glob("*.tsv"))
    return out


parser = argparse.ArgumentParser(description=__doc__)
for key in ("java","jar","rscript","work","receipt","table"):
    parser.add_argument("--"+key, type=lambda x:Path(x).resolve(), required=key!="table")
args = parser.parse_args()
root = args.work
assert not args.receipt.exists()
root.mkdir(parents=True)
os.chdir(root)
os.environ.update(TEMP=str(root), TMP=str(root), TMPDIR=str(root), LANG="C", LC_ALL="C")
reference = Path(__file__).resolve().with_name("reference.R")
report = dict(tool="pgrm", jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)),
              reference_sha256=sha(reference), build="hg19", comparisons={},
              source="pgrm::results_BBJ", r_seed_per_ancestry=440, exits=[0,2,3])
if args.table:
    report["TPMI"] = audit_table(args.table)
subprocess.run([args.rscript,"--vanilla",reference], check=True, timeout=900)
bbj = root/"BBJ.tsv"
source = keyed(bbj, ["SNP","phecode"])
assert len(source) == 854
assert list(next(iter(source.values()))) == ["SNP","phecode","cases","controls","odds_ratio","P","L95","U95"]
report.update(input_rows=len(source), input_sha256=sha(bbj), versions=(root/"versions.txt").read_text().splitlines())

for pop, count in [("EAS",854), ("all",855)]:
    evaluated = run("evaluated-"+pop, "evaluate", "--input",bbj, "--ancestry",pop, "--build","hg19",
                    "--rscript",args.rscript)
    annotated = evaluated/"annotated.tsv"
    matched = annotations(annotated,root/(pop+"-associations.tsv"))
    # In all ancestries one BBJ SNP/phecode pair matches two distinct association IDs.
    assert matched["associations"] == count and matched["input_pairs"] == 854
    assert {(r["SNP"],r["phecode"]) for r in rows(annotated)} == source.keys()
    ordered = list(source)
    for row in rows(annotated):
        index = int(row["input_row"])
        assert 1 <= index <= len(ordered) and ordered[index-1] == (row["SNP"],row["phecode"])
    assert rows(evaluated/"unmatched.tsv") == []
    reference_rates = root/(pop+"-rates.tsv")
    full = rates(evaluated/"rates.tsv",reference_rates)
    native = run("native-"+pop,"summarize","--input",annotated)
    rescored = rates(native/"rates.tsv",reference_rates)
    report["comparisons"][pop] = dict(annotation=matched, evaluate=full, summarize=rescored)
    print(pop, matched["associations"], "annotated associations", full["groups"], flush=True)

run("unavailable","evaluate","--input",bbj,"--ancestry","EAS","--build","hg19",
    "--rscript",root/"absent-Rscript",expect=3)
run("invalid","summarize","--input",bbj,expect=2)
with args.receipt.open("x", encoding="utf-8") as fd:
    print(json.dumps(report,indent=2,allow_nan=False), file=fd)
print("PGRM reference comparison passed for both ancestry settings.")
