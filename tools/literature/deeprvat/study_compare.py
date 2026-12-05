"""Reconcile the published P154 population association results and P141 prediction summaries."""
import argparse
import csv
import json
import math
import re
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from study_references import CODE, P141, P154, RESULTS, verified


def table_rows(workbook, sheet):
    with ZipFile(workbook) as archive:
        strings = ["".join(item.itertext()) for item in ET.fromstring(archive.read("xl/sharedStrings.xml"))]
        root = ET.fromstring(archive.read(f"xl/worksheets/sheet{sheet}.xml"))
        for row in root.findall(".//{*}row"):
            fields = {}
            for cell in row.findall("{*}c"):
                value = cell.findtext("{*}v")
                if value is not None:
                    col = re.match(r"[A-Z]+", cell.attrib["r"]).group()
                    fields[col] = strings[int(value)] if cell.get("t") == "s" else value
            if fields:
                yield int(row.get("r")), fields


def compare_population(originals):
    rows = dict(table_rows(verified(originals, P154), 9))
    if [rows[1][c] for c in "ABCDEFGHIJK"] != [
        "Trait", "Gene symbol", "Ensembl ID", "Trait type", "Known from previous UKBB WES studies",
        "pval_AA", "pval_conditional_AA", "pval_Eur", "beta_AA", "beta_conditional_AA", "beta_Eur",
    ]:
        raise ValueError("Unrecognized P154 Table S9 header")
    rename_file = "deeprvat-analysis-main/phenotypes.R"
    with ZipFile(verified(originals, CODE)) as archive:
        text = archive.read(rename_file).decode()
    definitions = text.split("phenotype_renamer = c(", 1)[1].split(")", 1)[0]
    aliases = dict(re.findall(r"""["']([^"']+)["']\s*=\s*["']([^"']+)["']""", definitions))
    applied_aliases = set()
    published = {}
    for index, row in rows.items():
        if index == 1:
            continue
        if row["A"] in aliases:
            applied_aliases.add(row["A"])
        key = aliases.get(row["A"], row["A"]), row["C"]
        if key in published:
            raise ValueError("Duplicate Table S9 trait and gene")
        published[key] = row
    row_counts = Counter()
    traits = defaultdict(Counter)
    significant = defaultdict(set)
    seen = defaultdict(set)
    numeric = defaultdict(Counter)
    corrected_mismatch = Counter()
    flag_mismatch = Counter()
    tested_genes_per_trait = 17984
    with verified(originals, RESULTS).open(encoding="utf-8", newline="") as handle:
        for result in csv.DictReader(handle):
            cohort = result["cohort"]
            if cohort not in {"470k_aa", "470k_eur"}:
                raise ValueError(f"Unexpected cohort {cohort}")
            row_counts[cohort] += 1
            traits[cohort][result["Trait"]] += 1
            key = result["Trait"], result["Ensembl ID"]
            p = float(result["pval"])
            corrected = float(result["pval_corrected"])
            if not math.isclose(corrected, p * tested_genes_per_trait, rel_tol=5e-13, abs_tol=1e-306):
                corrected_mismatch[cohort] += 1
            if result["significant"] not in {"TRUE", "FALSE"}:
                raise ValueError("Unexpected significance label")
            positive = result["significant"] == "TRUE"
            if positive != (corrected < 0.05):
                flag_mismatch[cohort] += 1
            if positive:
                if key in significant[cohort]:
                    raise ValueError("Repeated released positive association")
                significant[cohort].add(key)
            if key not in published:
                continue
            if key in seen[cohort]:
                raise ValueError("Duplicate release row for published key")
            seen[cohort].add(key)
            row = published[key]
            if (row["B"], row["D"]) != (result["Gene symbol"], result["Trait type"]):
                raise ValueError("Gene symbol or trait type differs for shared key")
            pcol, bcol = ("F", "I") if cohort == "470k_aa" else ("H", "K")
            for label, expected, observed in (("nominal_p", float(row[pcol]), p),
                                                ("signed_beta", float(row[bcol]), float(result["beta"]))):
                numeric[cohort][label + "_compared"] += 1
                if math.isclose(expected, observed, rel_tol=5e-13, abs_tol=0.0):
                    numeric[cohort][label + "_concordant"] += 1
    if not all(set(groups.values()) == {tested_genes_per_trait} for groups in traits.values()):
        raise ValueError("Trait denominators differ from the release-wide Bonferroni calculation")
    case_counts = Counter(row["D"] for row in published.values())
    source_conditional = sum(row.get("G") not in (None, "NA") and row.get("J") not in (None, "NA")
                             for row in published.values())
    with ZipFile(verified(originals, CODE)) as archive:
        figure_file = "deeprvat-analysis-main/figure4_regenie_association_testing/figure4.Rmd"
        source = archive.read(figure_file).decode()
        if "pval_corrected < 0.05" not in source:
            raise ValueError("Could not confirm release analysis threshold")
    return {
        "mode": "Population aggregate comparison; UK Biobank participants were not rescored or refitted.",
        "workbook_sheet": "Table S9| 470k DeepRVAT gene di",
        "release_rows": row_counts, "tested_traits": {c: len(t) for c,t in traits.items()},
        "tests_per_trait_in_each_cohort": tested_genes_per_trait,
        "pval_corrected_rule": "nominal p times 17,984, without capping at 1",
        "corrected_p_tolerance": {"relative": 5e-13, "absolute": 1e-306},
        "corrected_p_mismatches": {c: corrected_mismatch[c] for c in row_counts},
        "significance_rule": "released pval_corrected < 0.05", "flag_mismatches": {c: flag_mismatch[c] for c in row_counts},
        "published_positive_keys": len(published), "positive_traits": len({k[0] for k in published}),
        "table_s9_positive_associations_by_type": case_counts,
        "binary_positives_marked_previously_unknown": sum(r["D"] == "binary" and r["E"] == "0" for r in published.values()),
        "release_positives": {c: len(keys) for c, keys in significant.items()},
        "release_to_s9": {c: {"covered_keys":len(seen[c]),"shared_positives":len(keys & published.keys()),
                             "release_positives_outside_s9":len(keys - published.keys()),
                             "s9_keys_below_significance_in_release_or_absent":len(published.keys() - keys)}
                          for c, keys in significant.items()},
        "s9_value_comparison": numeric, "s9_value_tolerance": {"relative":5e-13,"absolute":0},
        "conditional_pairs_present_only_in_workbook": source_conditional,
        "conditional_pairs_absent_from_workbook":len(published)-source_conditional,
        "conditional_scope": "The released CSV has only unconditional results. Published conditional estimates cannot be cross-checked from that release.",
        "author_figure_script":figure_file, "author_label_file": rename_file,
        "applied_author_trait_labels": {key:aliases[key] for key in sorted(applied_aliases)},
    }


def prediction(originals):
    rows = dict(table_rows(verified(originals, P141), 6))
    if rows[5]["G"] != "(B) DeepRVAT" or rows[5]["A"] != "(A) RareEffect":
        raise ValueError("Unrecognized P141 STable 5 comparison layout")
    methods = {"RareEffect":"ABCDE", "DeepRVAT":"GHIJK", "AlphaMissense":"MNOPQ", "PrimateAI-3D":"STUVW"}
    results = {}
    for idx, trait in [(7,"HDL cholesterol"),(23,"LDL cholesterol"),(39,"Triglycerides"),(55,"Height"),(71,"Body mass index")]:
        metrics = {}
        count = 0
        for method, (group, common, score, combined, n) in methods.items():
            if rows[idx+1][common] != "Common" or rows[idx+1][combined] != "Composite" or rows[idx+2][group] != "All":
                raise ValueError("Unexpected study column or full-sample row")
            r = rows[idx+2]
            metrics[method] = {"common":float(r[common]), "method":float(r[score]),
                               "composite":float(r[combined]), "n":int(r[n])}
            observed = [rows[j] for j in range(idx+2, idx+15) if j in rows and group in rows[j]]
            if len(observed) != 13 or any(not row[group].startswith("T/B") for row in observed[1:]):
                raise ValueError("Unexpected subgroup layout")
            for v in observed:
                for field in (common,score,combined,n):
                    if not math.isfinite(float(v[field])):
                        raise ValueError("Missing published performance metric")
                count += 1
        if len({(m["common"],m["n"]) for m in metrics.values()}) != 1:
            raise ValueError("The full-sample denominator or common PRS varies between methods")
        results[trait] = {"full_sample":metrics,"method_by_group_rows_read":count}
    # The manuscript subtracts the SBayesRC-ranked extreme from each method's composite-ranked extreme.
    reference = rows[29]
    composite = rows[37]
    if reference["G"] != "T/B 0.5% SBayesRC score" or composite["G"] != "T/B 0.5% Composite score":
        raise ValueError("Unexpected LDL extreme ranking definition")
    differences = {method: round(float(Decimal(composite[cols[3]]) - Decimal(reference[cols[1]])),4)
                   for method, cols in methods.items()}
    return {"mode":"Published predictions summarized in Supplementary Table 5; no individual scores released.",
            "methods_note_training_count":133125, "methods_note_test_count":33125,
            "table_legend_test_intersection":33515,"per_trait_full_sample":results,
            "ldl_extreme_gains":differences, "extreme_definition":
            "R-squared of each method's composite among that composite's top/bottom 0.5% minus common PRS R-squared among SBayesRC top/bottom 0.5%; selected groups can differ."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("originals", type=Path)
    parser.add_argument("public_receipt", type=Path)
    args = parser.parse_args()
    report = {"P154":compare_population(args.originals),"P141":prediction(args.originals)}
    args.public_receipt.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n",encoding="utf-8")
