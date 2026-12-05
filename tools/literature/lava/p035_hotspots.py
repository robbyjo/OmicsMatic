"""Check the native LAVA hotspot ranking against all ten published psychiatric hotspot tables."""
import argparse
import csv
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen

NAME = "41586_2025_9820_MOESM3_ESM.xlsx"
URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12779569.1/" + NAME
SHA = "fd849f24da3744d8a57c40b16fb5afb6e1968d33a68544aa1c548c1509a6d765"
SIZE = 3271298
PAPER = "10.1038/s41586-025-09820-3"
TESTS = 24273
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/lava/P035-hotspots-v1/"


def reference(work):
    path = work / NAME
    if path.exists():
        data = path.read_bytes()
    else:
        with urlopen(URL, timeout=90) as response:
            data = response.read()
    if (len(data), hashlib.sha256(data).hexdigest()) != (SIZE, SHA):
        raise ValueError("Supplementary workbook differs from the published original")
    if not path.exists():
        with path.open("xb") as f:
            f.write(data)
    return path


def compare(path, jar, java, work):
    from openpyxl import load_workbook

    tables = {}
    workbook = load_workbook(path, read_only=True, data_only=True)
    try:
        with TemporaryDirectory(dir=work) as temporary:
            tsv = Path(temporary) / "bivariate.tsv"
            with tsv.open("x", encoding="utf-8", newline="") as output:
                writer = csv.writer(output, delimiter="\t", lineterminator="\n")
                writer.writerow(["locus", "phen1", "phen2", "rho", "p"])
                for i in range(14, 24):
                    sheet = workbook["Suppl. Table " + str(i)]
                    rows = iter(sheet.values)
                    title = next(rows)[0]
                    locus = re.search(r"in Locus (\d+)$", title).group(1)
                    region = next(rows)[0]
                    header = ("Phenotype1", "Phenotype2", "Rho", "CI.lower", "CI.upper", "R2", "P")
                    if not any(row[:7] == header for row in rows):
                        raise ValueError("Bivariate columns missing in " + sheet.title)
                    pairs = set()
                    pvalues = []
                    positive = 0
                    for row in rows:
                        if all(value is None for value in row[:7]):
                            continue
                        if (isinstance(row[0], str) and row[0].startswith("Note. Rho = the LAVA local genetic correlation")
                                and all(v is None for v in row[1:7])):
                            continue
                        first, second, rho, lower, upper, r2, p = row[:7]
                        if not isinstance(rho, (int, float)):
                            raise ValueError("Unexpected results footer or missing estimate in " + sheet.title)
                        pair = tuple(sorted((first, second)))
                        if first == second or pair in pairs or not (-1 <= lower <= rho <= upper <= 1 and 0 <= r2 <= 1):
                            raise ValueError("Invalid trait pair or interval in " + sheet.title)
                        pairs.add(pair)
                        prob = Decimal(str(p))
                        pvalues.append(prob)
                        positive += rho > 0
                        writer.writerow([locus, first, second, rho, p])
                    hits = sum(0 <= x * TESTS < Decimal("0.05") for x in pvalues)
                    tables[locus] = dict(table=i, region_hg19=region, rows=len(pairs), positive=positive,
                                         independent_significant=hits, minimum_p=str(min(pvalues)))
            cmd = [str(java), "-jar", str(jar), "lava", "hotspots", "--bivar", str(tsv), "--tests", str(TESTS)]
            run = subprocess.run(cmd, check=True, capture_output=True, text=True)
            results = list(csv.DictReader(run.stdout.splitlines(), delimiter="\t"))
            if len(results) != len(tables) or "Supplied 76 of 24273 tests" not in run.stderr:
                raise ValueError("Wrong locus census or missing partial-cohort warning")
            for row in results:
                values = tables[row["locus"]]
                independent_rank = 1 + sum(other["independent_significant"] > values["independent_significant"]
                                           for other in tables.values())
                if (int(row["rank"]) != independent_rank or int(row["input_pairs"]) != values["rows"]
                        or int(row["significant"]) != values["independent_significant"]
                        or int(row["positive"]) != values["positive"] or int(row["negative"]) != 0
                        or Decimal(row["min_p"]) != Decimal(values["minimum_p"])):
                    raise ValueError("Native comparison differs for locus " + row["locus"])
                values["native_rank"] = int(row["rank"])
    finally:
        workbook.close()
    if sum(r["rows"] for r in tables.values()) != 76 or any(v["rows"] != v["independent_significant"] for v in tables.values()):
        raise ValueError("Published significant-pair population changed")
    with jar.open("rb") as stream:
        h = hashlib.sha256()
        for block in iter(lambda: stream.read(8 * 1024**2), b""):
            h.update(block)
    return dict(paper="P035", doi=PAPER, jar_sha256=h.hexdigest(), source=URL, source_sha256=SHA,
                published_total_tests=TESTS, published_significant_tests=458, published_loci_screened=1093,
                tested_hotspots=tables, supplied_bivariate_rows=76, native_results_match_independent_counts=True,
                partial_table_warning=run.stderr.strip(), historical_scope="Published bivariate results in Tables 14 to 23. "
                "These ten tables cannot reconstruct the complete 24,273-test fit or validate its original LD and screening.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("receipt", type=Path)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--jar", type=Path)
    group.add_argument("--archive-only", action="store_true")
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    if args.receipt.exists():
        parser.error("Select a new receipt")
    args.work.mkdir(parents=True, exist_ok=True)
    source = reference(args.work)
    if args.archive_only:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        from pinned_reference import mirror_original
        item = dict(file=NAME, source=URL, bytes=SIZE, sha256=SHA)
        record = dict(paper="P035", doi=PAPER, objects=[mirror_original(source, NAME, item, PREFIX)])
    else:
        record = compare(source, args.jar, args.java, args.work)
    with args.receipt.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(record, out, indent=2)
        out.write("\n")
