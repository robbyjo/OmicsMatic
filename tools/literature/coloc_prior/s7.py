# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare or audit the published Wilson et al. muscle GWAS colocalizations (Table S7)."""
import argparse
import csv
import json
from pathlib import Path
import sys

from compare import HERE, check_s7, sha, sheet


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, required=True)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--out", type=Path, help="New summary TSV for --mode p212")
    group.add_argument("--check", type=Path, help="Existing p212 result directory")
    args = parser.parse_args()
    item = json.loads((HERE / "inputs.json").read_text(encoding="utf8"))["P212.xlsx"]
    if not args.workbook.is_file():
        sys.exit(quit_missing(item["url"]))
    if sha(args.workbook) != item["sha256"]:
        parser.error("FAIL2. Workbook differs from the pinned supplement. Obtain " + item["url"])
    records = {i: r for i, r in sheet(args.workbook, 8) if 5 <= i <= 4510}
    if args.check is not None:
        if not (args.check / "decisions.tsv").is_file() or not (args.check / "WARNINGS.md").is_file():
            sys.exit(quit_missing("the complete p212 results including decisions.tsv and WARNINGS.md"))
        try:
            summary = check_s7(args.check, records)
        except (OSError, ValueError, KeyError) as error:
            parser.error(f"FAIL2. Check the full S7 input, mode and comparison order. {error}")
        print(f"Matched {summary['call_matches']} calls and {summary['reported_fraction_matches']} fractions.")
        print(f"WARNING. {len(summary['source_only_excel_rows'])} comparisons have invalid probabilities."
              " Read WARNINGS.md and review SOURCE_ONLY rows before interpreting any fraction.")
        return
    try:
        with args.out.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow("comparison nsnps h0 h1 h2 h3 h4 p1 p2 p12 lead_r2".split())
            for i, r in records.items():
                writer.writerow([f"S7-{i}"] + [r[k] for k in "AE AF AG AH AI AJ".split()]
                                + ["1e-4", "1e-4", "1e-5", r["AD"]])
    except OSError as error:
        parser.error(f"FAIL2. Choose a fresh writable output path. {error}")
    print("Prepared 4506 comparisons. WARNING. Priors are reconstructed. Check the study guide.")


def quit_missing(what):
    print("SKIP3. Restore " + what, file=sys.stderr)
    return 3


if __name__ == "__main__":
    main()
