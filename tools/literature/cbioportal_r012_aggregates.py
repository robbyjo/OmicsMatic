"""Recalculate public two-cohort summary results in Amuzu et al. Supplementary Tables 1 and 3."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from collections import defaultdict

from openpyxl import load_workbook

SHA256 = "47e9a7f59f86c223f35a7d19b73dadc45a8898d0dff17d23671d520b7cddfcd6"


def rows(sheet):
    data = iter(sheet.values)
    next(data)
    names = next(data)
    return [dict(zip(names, v)) for v in data if any(x is not None for x in v)]


def bh(pvalues):
    adjusted = [0.0] * len(pvalues)
    minimum = 1.0
    for rank, index in reversed(list(enumerate(sorted(range(len(pvalues)), key=pvalues.__getitem__), 1))):
        minimum = min(minimum, len(pvalues) * pvalues[index] / rank)
        adjusted[index] = minimum
    return adjusted


def compare(sheet, output):
    items = rows(sheet)
    observed = []
    excluded = 0
    strata = defaultdict(list)
    for row in items:
        fields = ("fmi_fraction", "msk_fraction", "fmi_coef", "msk_coef", "fmi_se", "msk_se", "meta_coef", "meta_p", "meta_FDR")
        try:
            wf, wm, bf, bm, sf, sm, beta_ref, p_ref, q_ref = (float(row[k]) for k in fields)
        except (TypeError, ValueError):
            excluded += 1
            continue
        if not all(math.isfinite(v) for v in (wf, wm, bf, bm, sf, sm, beta_ref, p_ref, q_ref)):
            excluded += 1
            continue
        beta = wf * bf + wm * bm
        se = math.hypot(wf * sf, wm * sm)
        p = math.erfc(abs(beta / se) / math.sqrt(2))
        # Table 1 corrects across genes within cancer, ancestry and alteration type.
        # Table 3 corrects across the reported burden tests within a cancer stratum.
        if sheet.title.endswith(" 1"):
            group = (row["ancestry_cancer"], row["cancer type"], row["alteration_type"])
        else:
            group = (row["cancer_type"],)
        strata[group].append(len(observed))
        observed.append((row.get("gene") or "", row.get("ancestry_cancer") or row.get("index"),
                         row.get("alteration_type") or row.get("Regression formula"), beta_ref, beta,
                         p_ref, p, q_ref, abs(1 - wf - wm)))
    q_values = bh([r[6] for r in observed])
    stratified = [0.0] * len(observed)
    from_published_p = [0.0] * len(observed)
    for indices in strata.values():
        calculated = bh([observed[i][6] for i in indices])
        from_table = bh([observed[i][5] for i in indices])
        for i, value, original in zip(indices, calculated, from_table):
            stratified[i] = value
            from_published_p[i] = original
    with output.open("w", newline="", encoding="utf8") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(("gene", "stratum", "test", "published_beta", "recalculated_beta", "published_p",
                         "recalculated_p", "published_fdr", "cohort_weight_sum_error", "within_table_bh", "within_stratum_bh",
                         "within_stratum_bh_from_published_p"))
        writer.writerows((*r, q, qs, qp) for r, q, qs, qp in zip(observed, q_values, stratified, from_published_p))
    return {
        "rows": len(items), "comparable_rows": len(observed), "rows_missing_numerics": excluded,
        "max_absolute_cohort_fraction_sum_error": max(r[8] for r in observed),
        "max_absolute_coefficient_error": max(abs(r[3] - r[4]) for r in observed),
        "max_absolute_p_error": max(abs(r[5] - r[6]) for r in observed),
        "max_absolute_within_table_bh_difference": max(abs(r[7] - q) for r, q in zip(observed, q_values)),
        "number_of_strata": len(strata),
        "max_absolute_stratified_bh_difference_from_recalculated_p": max(abs(r[7] - q) for r, q in zip(observed, stratified)),
        "max_absolute_stratified_bh_difference_from_published_p": max(abs(r[7] - q) for r, q in zip(observed, from_published_p)),
        "stratified_bh_below_0.05": sum(q < .05 for q in stratified),
        "published_fdr_below_0.05": sum(r[7] < .05 for r in observed),
        "within_table_bh_below_0.05": sum(q < .05 for q in q_values),
        "rows_coefficient_within_1e-5": sum(abs(r[3] - r[4]) < 1e-5 for r in observed),
        "rows_p_within_1e-5": sum(abs(r[5] - r[6]) < 1e-5 for r in observed),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("new_output", type=Path)
    args = parser.parse_args()
    if hashlib.sha256(args.workbook.read_bytes()).hexdigest() != SHA256:
        raise ValueError("R012 source digest mismatch")
    args.new_output.mkdir(parents=True, exist_ok=False)
    book = load_workbook(args.workbook, read_only=True, data_only=True)
    try:
        report = {str(i): compare(book[f"Supplementary Table {i}"], args.new_output / f"table{i}.tsv") for i in (1, 3)}
    finally:
        book.close()
    (args.new_output / "aggregate-comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
