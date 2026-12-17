# SPDX-License-Identifier: GPL-3.0-or-later
"""P103 gene tables, count-only sensitivity analysis and independent weighted controls."""
import argparse
import csv
from hashlib import sha256
from io import BytesIO
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from openpyxl import load_workbook

NAME = "41588_2025_2400_MOESM3_ESM.xlsx"
URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12695638.1/" + NAME
DIGEST = "b96a8377080ee66d777120e2bebe794d0c2773c9c77eb9cad016a7b1674473d1"


def tsv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(fields.split())
        w.writerows(rows)
    return path


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def published(source):
    path = source / NAME
    if path.is_file():
        b = path.read_bytes()
    else:
        with urlopen(URL, timeout=120) as r:
            b = r.read(21000000)
    if sha256(b).hexdigest() != DIGEST:
        raise ValueError("Restore the pinned P103 Supplementary Tables workbook")
    book = load_workbook(BytesIO(b), read_only=True, data_only=True)
    try:
        def table(n, keep):
            rows = book[f"SuppTable{n:02d}"].iter_rows(min_row=2, values_only=True)
            header = next(rows)
            cols = {key:header.index(key) for key in keep.split()}
            return [{key:v[col] for key,col in cols.items()} for v in rows]

        data = table(6, "gene min_score collapse_pvalue ukbb_flag pathogenic_flag constraint_flag known "
                        "collapse_sig threshold_sig sig controls_n controls_n_exp controls_pvalue")
        direct = {r["gene"] for r in table(7, "gene denovo_min_score") if r["denovo_min_score"] is not None}
        marked = sum(bool(r["denovo_novel"]) for r in table(8, "denovo_novel"))
        return data, direct, marked
    finally:
        book.close()


def benchmark(args, d):
    def run(key, op, src, *extra):
        dest = d / key
        subprocess.run([args.java, "-jar", args.jar, "cohort-burden", op, "--input", src, *extra,
                        "--out", dest, "--no-log", "--no-config"], check=True, timeout=120)
        return dest

    records, direct, marked = published(args.source)
    assert len({r["gene"] for r in records}) == len(records) == 18394
    cols = "min_score collapse_pvalue ukbb_flag pathogenic_flag constraint_flag known"
    inputs = tsv(d / "table.tsv", "gene "+cols,
                 ([f"g{i}"]+[r[k] if r[k] is not None else "NA" for k in cols.split()]
                  for i,r in enumerate(records)))
    audit = run("audit", "review", inputs, "--missing", "published")
    result = read(audit / "decisions.tsv")
    assert len(result) == len(records)
    raw, included, unfamiliar, hit = set(), set(), set(), set()
    for i, (reported, actual) in enumerate(zip(records, result)):
        assert actual["gene"] == f"g{i}"
        for col, ref in (("threshold_hit","threshold_sig"),("collapse_hit","collapse_sig"),("included","sig")):
            assert actual[col] == ("YES" if reported[ref] else "NO")
        key = reported["gene"]
        if actual["either"] == "YES":
            raw.add(key)
        if actual["included"] == "YES":
            included.add(key)
        if actual["included_without_known"] == "YES":
            unfamiliar.add(key)
            if actual["threshold_hit"] == "YES":
                hit.add(key)
    summary = {r["criterion"]: int(r["yes"]) for r in read(audit / "summary.tsv")}
    assert summary["threshold_hit"] == 384 and summary["collapse_hit"] == 265
    assert len(included) == 442 and len(unfamiliar) == 124
    assert len(direct) == 119 and direct == hit and marked == 0
    # A sensitivity analysis assigns equal unit magnitude to every control event.
    # No claim that the unavailable per-gene score distributions are homogeneous.
    controls = [r for r in records if r["controls_pvalue"] is not None]
    ctrl = tsv(d / "controls.tsv", "gene s_obs n_exp",
               ((f"g{i}",-r["controls_n"],r["controls_n_exp"]) for i,r in enumerate(controls)))
    simple = tsv(d / "constant.tsv", "gene score weight",
                 [("BACKGROUND",-1,1)]+[(f"g{i}",-1,1) for i in range(len(controls))])
    tails = read(run("control-check","collapse",ctrl,"--null",simple,"--method","exact") / "collapse.tsv")
    assert len(tails) == len(controls) == 2670
    errors, deviations = [], []
    for row in tails:
        ref = controls[int(row["gene"][1:])]
        count, mean = ref["controls_n"], ref["controls_n_exp"]
        expected = 1 - sum(math.exp(-mean)*mean**n/math.factorial(n) for n in range(count))
        value = float(row["collapse_pvalue"])
        errors.append(abs(expected-value))
        deviations.append(abs(ref["controls_pvalue"]-value))
    assert max(errors) < 2e-14 and sum(v<1e-10 for v in deviations) == 2627
    assert not any(r["controls_pvalue"] < .05/18395 for r in controls)

    # At fixed count n the number of nonzero increments is binomial.
    # Sum the direct products of the tails with independent Poisson weights.
    def tail(n, p, k):
        return sum(math.comb(n,j)*p**j*(1-p)**(n-j) for j in range(k,n+1))

    results = {}
    obs, hist = [], [("BACKGROUND",0,2),("BACKGROUND",-1,3)]
    for mean in (.05,.6,1.9,4.5):
        for p in (.25,.75):
            for k in (1,2,3,5):
                key = "s"+str(len(obs))
                obs.append((key,-k,mean))
                hist.extend([(key,-1,p),(key,0,1-p)])
                results[key] = sum(math.exp(-mean)*mean**n/math.factorial(n)*tail(n,p,k)*tail(n,.6,k)
                                   for n in range(65))
    a = tsv(d / "obs.tsv","gene s_obs n_exp",obs)
    b = tsv(d / "null.tsv","gene score weight",hist)
    def compare(method, *flags):
        path = run(method, "collapse", a, "--null", b, "--method", method, *flags)
        measured = {r["gene"]:float(r["collapse_pvalue"]) for r in read(path / "collapse.tsv")}
        assert measured.keys() == results.keys()
        return max(abs(results[k]-v) for k,v in measured.items())
    exact = compare("exact")
    sampled = compare("simulate", "--seed","1203","--draws","10000")
    assert exact < 2e-14 and sampled < .015
    return dict(jar_sha256=sha256(args.jar.read_bytes()).hexdigest(), source=URL, sha256=DIGEST,
                genes=len(records), columns_checked=3, summary=summary, union=len(raw),
                included=len(included), included_without_known=len(unfamiliar), table7_direct=len(direct),
                table8_denovo_novel_true=marked, controls=len(tails), max_poisson_error=max(errors),
                count_only_matches=sum(v<1e-10 for v in deviations), count_only_max_difference=max(deviations),
                weighted_examples=len(results), max_exact_error=exact, max_sampling_error=sampled,
                scope="P103 Table 6 flags, separate control sensitivity and simulated weighted histograms. "
                      "The article gives both 442 and 410. Full null histograms were unavailable.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable verification checks")
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("java","jar","source","out"):
        parser.add_argument("--"+arg, type=Path, required=True)
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        result = benchmark(args,Path(temp))
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
