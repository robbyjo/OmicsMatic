#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare both recurrence sources with exact integer probability sums and R."""
import argparse
import hashlib
import json
import math
import runpy
import subprocess
from collections import Counter
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
prior = runpy.run_path(str(HERE.parent / "aml_recurrence" / "verify.py"))
check, read, write, sheet = (prior[k] for k in ("check", "read", "write", "sheet"))


def fisher(a, b, c, d):
    """Sum conditional probabilities no greater than the observed one, including ties."""
    k = a + c
    observed = math.comb(a+b, a) * math.comb(c+d, c)
    weights = [math.comb(a+b, i) * math.comb(c+d, k-i)
               for i in range(max(0, k-c-d), min(a+b, k)+1)]
    total = math.comb(a+b+c+d, k)
    check(sum(weights) == total, "conditional support")
    return sum(x for x in weights if x <= observed) / total


def contrasts(target, source, rscript):
    # Each upstream count file has already passed a separate check against the original inputs.
    if source == "r006":
        expected = {r["gene"]: (100, int(r["discovery_compatible_count"]), 323,
                    int(r["comparison_compatible_count"]) if r["comparison_status"] != "INCOMPATIBLE" else None, True)
                    for r in read(target / "frequencies.tsv")}
    else:
        pairs = {(r["gene"], r["cohort"]): r for r in read(target / "genes.tsv")}
        expected = {}
        for (gene, group), row in pairs.items():
            if group == "discovery":
                other = pairs[gene, "comparison"]
                expected[gene] = (int(row["patients"]), int(row["carriers"]),
                                  int(other["patients"]), int(other["carriers"]),
                                  int(row["eligible_carriers"]) >= 2)
    records = read(target / "contrasts.tsv")
    check([r["gene"] for r in records] == list(expected), "one contrast per assessed gene in source order")
    codes, counts, probabilities = Counter(), [], {}
    for r in records:
        gene = r["gene"]
        n, a, m, c, recurrent = expected[gene]
        check([int(r[x]) for x in ("discovery_n", "discovery_carriers", "comparison_n")] == [n, a, m]
              and r["comparison_carriers"] == ("NA" if c is None else str(c)), "count " + gene)
        status = ("NOT_RECURRENT" if not recurrent else "BELOW_4_PERCENT" if a/n < .04 else
                  "INCOMPATIBLE" if c is None else "TESTED")
        codes[status] += 1
        check(r["status"] == status, "status " + gene)
        p, diff = r["fisher_two_sided_p"], r["discovery_minus_comparison_pp"]
        if status != "TESTED":
            check(p == diff == "NA", "unreportable " + gene)
            continue
        check(abs(float(diff) - 100*(a/n - c/m)) < 1e-12, "percentage points " + gene)
        counts.append((a, n-a, c, m-c))
        probabilities[gene] = float(p)
    tables = target.parent / (source + "-2x2.tsv")
    write(tables, [list("abcd"), *counts])
    output = subprocess.check_output([rscript, "--vanilla", HERE / "reference.R", tables], text=True)
    rp = [float(x) for x in output.splitlines()]
    check(len(rp) == len(counts) > 0, "R output size")
    exact = {gene: fisher(*cells) for gene, cells in zip(probabilities, counts)}
    for (gene, p), r in zip(probabilities.items(), rp):
        check(all(math.isclose(value, exact[gene], rel_tol=2e-11, abs_tol=0)
                  for value in (p, r)), "two-sided P " + gene)
    report = dict(rows=len(records), status=dict(codes), r_and_integer_comparisons=len(counts))
    if source == "r006":
        check(codes == {"TESTED": 32, "INCOMPATIBLE": 1, "BELOW_4_PERCENT": 129}, "study status")
        report["nominal_below"] = {t: sum(p < float(t) for p in exact.values())
                                   for t in ("0.05", "0.01", "0.001")}
        check(list(report["nominal_below"].values()) == [14, 8, 1], "study cutoffs")
        # Manually transcribed annotations in the publisher's Figure 1c, separate from Table 1.
        labels = {"PHIP": "<0.001", "ASXL2": "<0.001", "INFL3": "0.005", "MN1": "0.005",
                  "MYC": "0.003", "SRSF2": "0.01", "TUBB8B": "0.005", "WNK2": "<0.001"}
        audit = {}
        for figure_gene, label in labels.items():
            # Preserve the printed label. The proposed Table 1 correspondence is unconfirmed.
            gene = "IFNL3" if figure_gene == "INFL3" else figure_gene
            p = exact[gene]
            agrees = p < .001 if label.startswith("<") else format(p, "." + str(len(label)-2) + "f") == label
            audit[gene] = dict(figure_gene=figure_gene, pairing_assumed=gene != figure_gene,
                               figure_label=label, workbook_p=p, compatible=agrees)
        check([g for g, item in audit.items() if item["compatible"]] == ["PHIP"], "figure discrepancy")
        report["figure_annotations"] = audit
    return report


def ch(book, target):
    patients = {r["A"] for r in sheet(book, 5)[2:-1]}
    data = sheet(book, 7)[2:]
    events = {(r["A"], r["C"], r["D"], Decimal(r["B"])) for r in data}
    unique = {(sample, gene, variant) for sample, gene, variant, _ in events}
    check(len(unique) == len(events) == 16 and len(data) == 17 and data[7] == data[9], "duplicate rows 10 and 12")
    samples = Counter(s for s, _, _ in unique)
    check(len(patients) == 100 and len(samples) == 11 and set(samples) <= patients, "Table 5 membership")
    dist = Counter(samples[s] for s in patients)
    genes = Counter(g for _, g in {(s, g) for s, g, _ in unique})
    check(dist == {0:89, 1:8, 2:1, 3:2} and len(genes) == 9, "patient counts")
    for name, key, values in (("counts","events_per_patient",dist), ("genes","gene",genes)):
        expected = [{key:str(k), "patients":str(values[k])} for k in sorted(values)]
        check(read(target / ("ch-" + name + ".tsv")) == expected, name)
    totals = dict(rows=17, events=16, duplicate_rows=1, genes=9, patients=100, patients_listed=11, fraction_listed=.11)
    check(read(target / "ch-summary.tsv") == [{k:str(v) for k, v in totals.items()}], "CH totals")
    return dict(totals=totals, genes=dict(sorted(genes.items())),
                distribution={str(k):dist[k] for k in sorted(dist)})


def run(args):
    out = args.out.resolve()
    workbook = args.workbook.resolve()
    book = workbook.read_bytes()
    check(hashlib.sha256(book).hexdigest() == prior["SOURCES"]["R006.xlsx"][1], "restore the R006 workbook")
    out.mkdir(parents=True, exist_ok=False)

    def invoke(name, code, source, file, *extra):
        dest = out / name
        command = [args.java, "-jar", args.jar.resolve(), "clone-tracking", "recurrence-compare",
                   "--source", source, "--input", file, *extra, "--out", dest, "--no-config", "--no-log"]
        result = subprocess.run(command, cwd=out, capture_output=True)
        check(result.returncode == json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))["exit_code"] == code, name)
        warnings = (dest / "WARNINGS.md").read_text(encoding="utf-8")
        if code:
            label = "SKIP3" if code == 3 else "FAIL2"
            check(label in warnings and label.encode("ascii") in result.stderr and not list(dest.glob("*.tsv")), "failed " + name)
        else:
            for term in ["Churchill execution is skipped", "unadjusted", "independence"]:
                check(term in warnings and term.encode("ascii") in result.stderr, term)
        return dest

    target = invoke("study", 0, "r006", workbook)
    warnings = (target / "WARNINGS.md").read_text(encoding="utf-8")
    check(all(t in warnings for t in ("Duplicate", "323", "762", "FLT3")), "study warnings")
    counts, _ = prior["check_book"](book, target)
    report = dict(frequencies=counts, r006=contrasts(target, "r006", args.rscript), ch=ch(book, target))
    data = prior["synthetic"]()
    for key, header, body in zip(("subjects","genes","events"), ("sample patient cohort frequency_only",
                                "gene exclude panel", "sample event gene vaf protein_altering"), data):
        write(out / (key + ".tsv"), [header.split(), *body])
    cohort = invoke("cohorts", 0, "cohorts", "events.tsv", "--subjects", "subjects.tsv", "--genes", "genes.tsv")
    report["synthetic"] = prior["check_patients"](data, cohort)
    report["cohorts"] = contrasts(cohort, "cohorts", args.rscript)
    invoke("missing", 3, "cohorts", "events.tsv", "--subjects", "subjects.tsv")
    invoke("modified", 2, "r006", "events.tsv")
    invoke("mixed", 2, "r006", workbook, "--genes", "genes.tsv")
    report.update(exit_checks=[3, 2, 2], figure_reproduced=False, patient_assignments_reconstructed=False)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--workbook", required=True, type=Path)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--out", required=True, type=Path)
    print(json.dumps(run(parser.parse_args()), indent=2, sort_keys=True))
