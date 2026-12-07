"""Extract the P035 MiXeR Tables 5 and 6, check selection and quantify rounded-parameter reconstructions."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import re
from pathlib import Path

from openpyxl import load_workbook

WORKBOOK_SHA256 = "fd849f24da3744d8a57c40b16fb5afb6e1968d33a68544aa1c548c1509a6d765"
EXCEPTION = "Near-threshold effective sample size times heritability and high univariate AIC in the study."
PAIRED = {"ADHD", "AN", "ANX", "AUD", "BIP", "MD", "PTSD", "SCZ"}
MARGINAL = ["h2", "polygenicity_p9", "discoverability"]
BIVARIATE = ["dice", "unique1", "unique2", "shared", "rho_beta", "rg", "fraction_concordant_within_shared"]
DERIVED = ["dice", "rg", "fraction_concordant_within_shared"]


def estimate_and_se(value):
    match = re.fullmatch(r"([+-]?[\d.eE+-]+)\s+\(([\d.eE+-]+)\)", value)
    if not match:
        raise ValueError(f"Unexpected estimate and SE: {value!r}")
    return match.groups()


def extract_fields(row, start, names):
    out = {}
    for i, field in enumerate(names, start):
        out[field], out[field+"_se"] = estimate_and_se(row[i])
    return out


def write_table(path, rows, header=None):
    with path.open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=header or list(rows[0]), delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def reconstruct(u, v, s, rho):
    # Unique and shared counts in the source all cover 90% of component heritability.
    return dict(dice=2*s/(u+v+2*s), rg=rho*s/math.sqrt((u+s)*(v+s)),
                fraction_concordant_within_shared=0.5+math.asin(rho)/math.pi)


def parse(workbook, out):
    if hashlib.sha256(workbook.read_bytes()).hexdigest() != WORKBOOK_SHA256:
        raise ValueError("The published workbook SHA-256 differs.")
    out.mkdir(exist_ok=False, parents=True)
    book = load_workbook(workbook, read_only=True, data_only=True)
    marginal, pairs, checks = [], [], []
    uni = book["Suppl.Table 5"]
    bi = book["Suppl. Table 6"]
    for i, row in enumerate(uni.iter_rows(min_row=3, max_row=16, values_only=True), 3):
        label = row[0]
        d = dict(workbook_row=i, trait=label, **extract_fields(row, 1, MARGINAL), n_eff=row[4], aic=row[5],
                 reported_product=row[6], n_eff_saturation=row[7], override_reason=EXCEPTION if label=="AN" else "")
        d["computed_product"] = round(d["n_eff"]*float(d["h2"]), 8)
        d["threshold_pass_from_reported"] = int(d["reported_product"] > 12000)
        d["included"] = int(d["threshold_pass_from_reported"] or bool(d["override_reason"]))
        marginal.append(d)
    if len({r["trait"] for r in marginal}) != 14 or {r["trait"] for r in marginal if r["included"]} != PAIRED:
        raise ValueError("Power screen differs from the original eight-disorder set.")
    for i, row in enumerate(bi.iter_rows(min_row=3, max_row=30, values_only=True), 3):
        d = dict(workbook_row=i, trait1=row[0], trait2=row[1], **extract_fields(row, 2, BIVARIATE),
                 aic_vs_min=row[9], aic_vs_max=row[10])
        pairs.append(d)
        u,v,s,rho = (float(d[k]) for k in ("unique1","unique2","shared","rho_beta"))
        predicted = reconstruct(u,v,s,rho)
        # Counts are printed to hundreds; correlations are printed to hundredths.
        bound_inputs = [(max(0,c-50),c+50) for c in (u,v,s)] + [(max(-1,rho-.005),min(1,rho+.005))]
        corners = [reconstruct(*x) for x in itertools.product(*bound_inputs)]
        c = dict(trait1=d["trait1"], trait2=d["trait2"])
        for k in DERIVED:
            recorded = float(d[k]); lo = min(x[k] for x in corners); hi = max(x[k] for x in corners)
            c["published_"+k] = recorded
            c["derived_"+k] = predicted[k]
            c["delta_"+k] = predicted[k]-recorded
            c["rounded_input_lower_"+k], c["rounded_input_upper_"+k] = lo,hi
            c["within_rounding_"+k] = int(lo <= recorded+.005 and hi >= recorded-.005)
        checks.append(c)
    if {frozenset((r["trait1"],r["trait2"])) for r in pairs} != {frozenset(c) for c in itertools.combinations(PAIRED, 2)}:
        raise ValueError("The reported pair rows do not cover the eight-disorder combination set.")
    write_table(out/"univariate.tsv", marginal)
    write_table(out/"bivariate.tsv", pairs)
    write_table(out/"eligibility-input.tsv", marginal, ["trait","n_eff","h2","reported_product","override_reason"])
    write_table(out/"overlap-input.tsv", pairs, ["trait1","trait2","unique1","unique2","shared","rho_beta"])
    write_table(out/"rounded-comparison.tsv", checks)
    report = dict(workbook_sha256=WORKBOOK_SHA256, univariate_rows=len(marginal), bivariate_rows=len(pairs),
        below_or_at_threshold=[r["trait"] for r in marginal if not r["threshold_pass_from_reported"]],
        univariate_aic_positive=sum(r["aic"]>0 for r in marginal), selected=sorted(PAIRED),
        reported_vs_multiplied_screen_disagreements=[r["trait"] for r in marginal if bool(r["threshold_pass_from_reported"])!=(r["computed_product"]>12000)],
        min_and_max_aic_both_positive=sum(r["aic_vs_min"]>0 and r["aic_vs_max"]>0 for r in pairs),
        metrics={k:dict(maximum_absolute_gap=max(abs(c["delta_"+k]) for c in checks),
          matching_reported_rounding=sum(abs(c["delta_"+k])<=.005 for c in checks),
          compatible_with_printed_input_and_output_rounding=sum(c["within_rounding_"+k] for c in checks),
          outside_printed_rounding=[c["trait1"]+"/"+c["trait2"] for c in checks if not c["within_rounding_"+k]]) for k in DERIVED})
    (out/"tables.json").write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    parse(args.workbook,args.out)
