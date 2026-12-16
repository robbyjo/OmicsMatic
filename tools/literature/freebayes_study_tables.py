"""Verify published aggregate PAR and clinical data tables without releasing individual records."""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import re
import sys

from emmax_study_tables import Workbook


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def par(path):
    workbook = Workbook(path)
    count = 0
    totals = Counter()
    positions = set()
    for index, row in workbook.rows("Table S2"):
        if index > 1 and row.get("A", "").isdigit():
            count += 1
            positions.add(int(row["A"]))
            total = (sum(int(row[key]) for key in "BCD"), sum(int(row[key]) for key in "EFG"))
            totals[total] += 1
    sperm = set()
    flagged = set()
    events = Counter()
    for index, row in workbook.rows("Table S3"):
        if index > 1 and row.get("C", "").isdigit() and row.get("D", "").isdigit():
            if int(row["D"]) < int(row["C"]) or row["E"] not in ("0", "1"):
                raise ValueError("Unexpected coordinate or flag in crossover table")
            sperm.add(row["A"])
            events[row["E"]] += 1
            if row["E"] == "1":
                flagged.add(row["A"])
    return {"paper": "P198", "source_sha256": sha(path), "table_S2": {"rows": count, "distinct_positions": len(positions),
            "sex_specific_genotype_count_totals": [{"male": k[0], "female": k[1], "sites": v} for k,v in sorted(totals.items())]},
            "table_S3": {"intervals": sum(events.values()), "unique_sperm_with_any_interval": len(sperm),
            "flagged_intervals": events["1"], "unflagged_intervals": events["0"], "unique_flagged_sperm": len(flagged),
            "matches_article_795": len(flagged) == 795}}


def clinical(path):
    import pymupdf
    with pymupdf.open(path) as pdf:
        text = " ".join(" ".join(p.get_text("text", sort=True).split()) for p in pdf)
        dataset_sizes = {}
        for k in "ABCD":
            values = re.findall(r"DATASET " + k + r"\s+(\d{1,3},\d{3})", text)
            unique = set(values)
            if len(unique) != 1:
                raise ValueError("Ambiguous original cohort size")
            dataset_sizes[k] = int(unique.pop().replace(",", ""))
        page = pdf[8]
        if "Table S3." not in page.get_text():
            raise ValueError("Expected Supplementary Table S3 on PDF page 9")
        words = page.get_text("words")
    def cell(l, r, y):
        parts = [w[4] for w in sorted(words, key=lambda w: (round(w[1]),w[0]))
                 if l <= w[0] < r and y-12 < w[1] < y+14 and re.fullmatch(r"-?\d+,\d+|-",w[4])]
        return float("".join(parts).replace(",", "."))
    estimates = []
    for sex, ys in (("paternal", [141.5,181.4,221.2,261.0]), ("maternal", [321.0,360.9,401.0,440.8])):
        for age,y in zip(("35-37","38-40","41-42",">42"),ys):
            beta, se, p, ratio, lower, upper = [cell(a,b,y) for a,b in
                ((200,232),(232,267),(267,300),(300,342),(342,395),(395,455))]
            fitted = math.exp(beta)
            estimates.append({"group": sex, "age_group": age, "beta": beta,"standard_error":se,
                "reported_p":p,"reported_odds_ratio":ratio,"reported_lower":lower,"reported_upper":upper,
                "exp_beta":fitted,"wald_lower":math.exp(beta-1.959963984540054*se),
                "wald_upper":math.exp(beta+1.959963984540054*se),
                "wald_two_sided_p":math.erfc(abs(beta/se)/math.sqrt(2))})
    return {"paper":"P202","source_sha256":sha(path),"table_S1_dataset_sizes":dataset_sizes,
            "table_S3":{"contrasts":len(estimates),"estimates":estimates,
                "max_abs_odds_ratio_difference":max(abs(r["reported_odds_ratio"]-r["exp_beta"]) for r in estimates),
                "max_abs_confidence_limit_difference":max(max(abs(r["reported_lower"]-r["wald_lower"]),
                    abs(r["reported_upper"]-r["wald_upper"])) for r in estimates),
                "max_abs_p_difference":max(abs(r["reported_p"]-r["wald_two_sided_p"]) for r in estimates)},
            "reported_mean_genotyping_error_fraction":0.0042,
            "three_consecutive_errors_probability_under_independence":0.0042**3}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("p198-workbook","p202-pdf","out"):
        p.add_argument("--"+name,required=True,type=Path)
    p.add_argument("--pdf-library",type=Path)
    args=p.parse_args()
    if args.pdf_library:
        sys.path.insert(0,str(args.pdf_library))
    args.out.mkdir(exist_ok=True,parents=True)
    for record in (par(args.p198_workbook),clinical(args.p202_pdf)):
        target=args.out/(record["paper"]+"-TABLES.json")
        target.write_text(json.dumps(record,indent=2,sort_keys=True,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
