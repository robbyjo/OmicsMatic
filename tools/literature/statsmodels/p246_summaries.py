"""Compare the CASR PheWAS logistic directions (S16) with the separately reported SKAT-O tests (S15)."""
import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from decimal import Decimal
from pathlib import Path

from p194_study_table import records


def phecode(value):
    # Excel encodes some decimal identifiers with binary-float artifacts, for example 286.39999999999998.
    raw = Decimal(value)
    code = raw.quantize(Decimal(".01"))
    if abs(code - raw) > Decimal(".00000001"):
        raise ValueError(f"Unexpected phecode precision: {value}")
    return format(code.normalize(), "f")


def index(workbook, sheet, code_column):
    result = {}
    for row in records(workbook, sheet):
        code = phecode(row[code_column])
        if code in result:
            raise ValueError(f"Duplicate phecode {code} in {sheet}")
        result[code] = row
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    logistic = index(args.workbook, "Table S16 UKB pheWAS log reg", "phecode")
    skat = index(args.workbook, "Table S15 UKB pheWAS results", "Phecode")
    if set(logistic) != set(skat):
        raise ValueError("The published logistic/SKAT phecodes differ")
    args.out.mkdir()
    counts = Counter()
    examples = {}
    # The four numbers in the article's Results refer to SKAT-O. Logistic p-values are separate.
    article = {"350.5": "3.94e-27", "426.8": "1.48e-18", "261.41": "7.34e-10", "520.1": "6.26e-17"}
    with (args.out / "paired-phenotypes.tsv").open("w", newline="") as h:
        writer = csv.writer(h, delimiter="\t", lineterminator="\n")
        writer.writerow(["phecode", "phenotype", "logistic_beta", "logistic_direction", "logistic_p", "skat_o_p"])
        for code in sorted(logistic, key=Decimal):
            row = logistic[code]
            other = skat[code]
            if row["phenotype"] != other["D_Phenotype"] or code != phecode(other["A_Phenotype"]):
                raise ValueError(f"Inconsistent phenotype label for {code}")
            beta, logistic_p, skat_p = float(row["beta"]), float(row["p_value"]), float(other["P-Value"])
            if not math.isfinite(beta) or not 0 <= logistic_p <= 1 or not 0 <= skat_p <= 1:
                raise ValueError(f"Invalid coefficient or p-value for {code}")
            direction = "positive" if beta > 0 else "negative" if beta < 0 else "zero"
            counts[direction] += 1
            counts["logistic_p_lt_0.05"] += int(logistic_p < .05)
            for threshold in (1e-5, 5e-8):
                if skat_p < threshold:
                    counts[f"skat_lt_{threshold:g}"] += 1
                    counts[f"skat_lt_{threshold:g}_{direction}"] += 1
            writer.writerow([code, row["phenotype"], beta, direction, logistic_p, skat_p])
            if code in article:
                if float(format(skat_p, ".3g")) != float(article[code]):
                    raise ValueError(f"SKAT-O phenotype {code} disagrees with printed article")
                examples[code] = {"trait": row["phenotype"], "logistic_beta": beta,
                                  "logistic_p": logistic_p, "skat_o_p": skat_p}
    if examples.keys() != article.keys():
        raise ValueError("Missing article phenotype")
    report = {"paper": "P246", "published_screen_phenotypes": 1518,
              "published_matched_phecodes": len(logistic), "article_examples": examples,
              "counts": dict(sorted(counts.items())),
              "workbook_sha256": hashlib.sha256(args.workbook.read_bytes()).hexdigest()}
    (args.out / "audit.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report, sort_keys=True))


if __name__ == "__main__":
    main()
