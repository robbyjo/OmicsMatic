"""Project finite signed t statistics into a one-column enrichment input."""
import argparse
import csv
import math
from pathlib import Path
import sys


def project(source, output, name):
    if not name or name == "gene" or any(c in name for c in "\r\n\t"):
        raise ValueError("Supply a single nonempty signature column name other than gene")
    values = []
    seen = set()
    omitted = 0
    with source.open() as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if reader.fieldnames != ["gene", "statistic", "p_value"]:
            raise ValueError("Expected signature.tsv from viper-activity ttest or ttest-original")
        for row in reader:
            gene = row["gene"]
            if not gene or gene in seen:
                raise ValueError("Missing or repeated gene: " + gene)
            seen.add(gene)
            value = row["statistic"]
            if math.isfinite(float(value)):
                values.append((gene, value))
            else:
                omitted += 1
    if not values:
        raise ValueError("No finite test statistics. Check group sizes, missingness and within-group variance")
    with output.open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene", name])
        writer.writerows(values)
    return len(values), omitted


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("signature", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--name", required=True, help="For example, GLS_minus_MOS")
    args = parser.parse_args()
    kept, omitted = project(args.signature, args.output, args.name)
    print(f"Wrote {kept} finite statistics. Omitted {omitted} nonfinite rows; originals remain in {args.signature}.",
          file=sys.stderr)
