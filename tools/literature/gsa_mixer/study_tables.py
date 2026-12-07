"""Audit P131 supplementary Tables 25–36 without distributing gene membership."""
import argparse
import csv
from collections import Counter
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path

from openpyxl import load_workbook


TRAITS = ["MDD_CVD_Factor", "MDD_Metab_Factor", "MDD_Gastro_Factor", "MDD_Immune_Factor", "MDD"]
SELECT = ["trait", "collection", "set", "ngenes", "enrich", "mixer_aic", "magma_p", "tested_sets"]
EXTRA = ["sheet", "row", "report", "se_enrich", "loglike_diff", "loglike_df", "h2_frac", "se_h2_frac", "h2_base_frac", "magma_rank"]
D = Decimal


def tsv(path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def rounded_ratio(row):
    # The formatter prints fractions to six decimal places and enrichment to two.
    value = D(str(row["h2_frac"]))
    base = D(str(row["h2_base_frac"]))
    reported = D(str(row["enrich"]))
    half = D("0.0000005")
    return (base + half) * (reported + D("0.005")) >= value - half and (base - half) * (reported - D("0.005")) <= value + half


def audit(workbook, output, example):
    out = []
    inputs = load_workbook(workbook, read_only=True, data_only=True)
    for number in range(25, 37):
        sheet = inputs["ST" + str(number)]
        rows = iter(sheet.values)
        next(rows)
        next(rows)
        header = next(rows)
        for index, values in enumerate(rows, 4):
            if values[0] is None:
                continue
            raw = dict(zip(header, values))
            conservative = number >= 35
            kind = "GO-SynGO" if "GO" in raw else "ATC-" + str(raw["ATC_Level"])
            row = {"trait": raw.get("Factor", TRAITS[(number - 25) % 5]), "collection": kind,
                   "set": raw.get("GO", raw.get("ATC_Group")), "ngenes": raw["NGENES"],
                   "enrich": raw["enrich"], "mixer_aic": raw.get("MIXER_AIC", ""),
                   "magma_p": raw.get("MAGMA_P", ""), "tested_sets": "", "sheet": sheet.title,
                   "row": index, "report": "conservative" if conservative else "exploratory",
                   "se_enrich": raw["se_enrich"], "loglike_diff": raw.get("loglike_diff", ""),
                   "loglike_df": raw.get("loglike_df", ""), "h2_frac": raw["h2_frac"],
                   "se_h2_frac": raw["se_h2_frac"], "h2_base_frac": raw["h2_base_frac"],
                   "magma_rank": raw.get("MAGMA_RANK", "")}
            out.append(row)
    inputs.close()
    exp = [x for x in out if x["report"] == "exploratory"]
    cons = [x for x in out if x["report"] == "conservative"]
    key = lambda x: (x["trait"], x["collection"], x["set"])
    keys = {key(x): x for x in exp}
    cons_keys = {key(x) for x in cons}
    if len(keys) != len(exp) or len(cons_keys) != len(cons):
        raise ValueError("Duplicated trait/collection/set within report")
    names = set()
    with example.open() as raw:
        lines = (s for s in raw if s.strip() and not s.startswith("#"))
        idx = next(lines).split().index("FULL_NAME")
        for line in lines:
            names.add(line.split()[idx])
    nonqualifying = [x for x in exp if D(str(x["enrich"])) <= 1 or D(str(x["mixer_aic"])) <= 0]
    bounds = []
    for collection in sorted({x["collection"] for x in cons}):
        sub = [x for x in cons if x["collection"] == collection]
        pmax = max(D(str(x["magma_p"])) for x in sub)
        # Exact conditional bound treating displayed P values as exact.
        bounds.append({"collection": collection, "printed_p_max": str(pmax),
                       "largest_common_family_size_if_treated_as_exact": math.ceil(D("0.05") / pmax) - 1,
                       "displayed_rows": len(sub)})
    lengths = Counter(x["sheet"] for x in out)
    full_col = [x for x in cons if x["collection"] == "GO-SynGO"]
    summary = {
        "study_doi": "10.1038/s41588-026-02735-3",
        "workbook_sha256": hashlib.sha256(workbook.read_bytes()).hexdigest(),
        "source_table_counts": dict(lengths), "exploratory_reported": len(exp),
        "positive_reported_aic": sum(D(str(x["mixer_aic"])) > 0 for x in exp),
        "strict_exploratory_from_printed_values": len(exp) - len(nonqualifying),
        "depleted_published_exploratory": [{k: x[k] for k in ("trait", "sheet", "row", "set", "mixer_aic", "enrich")} for x in nonqualifying],
        "conservative_reported": len(cons), "conservative_printed_enrich_gt_one": sum(D(str(x["enrich"])) > 1 for x in cons),
        "observed_in_both_publications": [dict(zip(SELECT[:3], entry)) for entry in sorted(cons_keys & keys.keys())],
        "delta_aic_compatible_with_rounded_loglik_and_integer_df": sum(
            abs(D(str(x["mixer_aic"])) - 2 * (D(str(x["loglike_diff"])) - D(str(x["loglike_df"])))) <= D("0.015") for x in exp),
        "fold_enrichment_compatible_with_rounded_h2_fractions": sum(rounded_ratio(x) for x in out),
        "fraction_ratio_total_checked": len(out), "unique_example_magma_full_names": len(names),
        "example_sha256": hashlib.sha256(example.read_bytes()).hexdigest(),
        "conditional_GO_passes_using_example_denominator": sum(D(str(x["magma_p"])) < D("0.05") / len(names) for x in full_col),
        "magma_bound_from_displayed_values": bounds,
        "denominator_limit": "No full P131 MAGMA results or per-level tested counts are in the public releases. The GO example denominator belongs to the upstream schizophrenia release."}
    output.mkdir(exist_ok=True, parents=True)
    tsv(output / "STUDY-REPORTED.tsv", out, SELECT + EXTRA)
    tsv(output / "STUDY-EXPLORATORY-INPUT.tsv", exp, SELECT)
    joined = [dict(x, mixer_aic=keys.get(key(x), {}).get("mixer_aic", "")) for x in cons]
    tsv(output / "STUDY-CONSERVATIVE-INPUT.tsv", joined, SELECT)
    conditional = [dict(x, tested_sets=len(names), mixer_aic=keys.get(key(x), {}).get("mixer_aic", "")) for x in full_col]
    tsv(output / "STUDY-GO-CONDITIONAL-INPUT.tsv", conditional, SELECT)
    (output / "STUDY-TABLES.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", required=True, type=Path)
    parser.add_argument("--reference-magma", required=True, type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    audit(args.workbook, args.out, args.reference_magma)
