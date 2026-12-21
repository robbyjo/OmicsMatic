"""Verify the Java REVEL operations against pinned public human study tables."""
import argparse
from collections import Counter
import csv
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import urllib.request

import p103
from workbook import sheet


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def transfer(workbook, directory, run):
    rows = sheet(workbook, 13)
    next(rows)
    header = next(rows)
    columns = ["A", "R", "S", "V", "T"]
    check([header[k] for k in columns] == ["ID", "ENSEMBL", "MostSevereConsequence", "REVEL", "CADD_PHRED"],
          "Unexpected ST9 columns")
    unique = {}
    total = 0
    for row in rows:
        if not row:
            continue
        total += 1
        if row["S"] not in ("missense_variant", "synonymous_variant"):
            continue
        record = tuple(row[k] for k in columns)
        prior = unique.setdefault(row["A"], record)
        # Some exact CADD PHRED values have different trailing zeros across associations.
        check(prior[:4] == record[:4] and Decimal(prior[4]) == Decimal(record[4]),
              "Inconsistent annotation for repeated ST9 ID")
    check(total == 4131 and len(unique) == 200, "Check ST9 edition and rows")
    source, dest = directory / "R010.tsv", directory / "R010"
    with source.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow("id gene consequence revel cadd_phred".split())
        writer.writerows(unique.values())
    run("route", ["--input", str(source)], dest)
    with (dest / "route.tsv").open(encoding="utf-8", newline="") as stream:
        results = list(csv.reader(stream, delimiter="\t"))
    check(results[0] == "id gene consequence revel cadd_phred revel_pass cadd_pass route".split(),
          "Wrong route header")
    outcomes = Counter()
    evidence = Counter()
    original = 0
    for fields, row in zip(unique.values(), results[1:], strict=True):
        key, gene, term, r, c = fields
        missense = term == "missense_variant"
        revel = None if r == "-" else Decimal(r)
        cadd = Decimal(c)
        flags = ("NA" if revel is None else str(int(revel >= Decimal("0.773"))),
                 str(int(cadd >= Decimal("28.1"))))
        if missense:
            original += int(cadd > 20 or (revel is not None and revel > Decimal("0.5")))
            evidence["/".join(flags)] += 1
            outcome = "pass" if "1" in flags else "unresolved" if "NA" in flags else "below"
        else:
            outcome = "ineligible"
        outcomes[outcome] += 1
        check(row == [*fields, *flags, outcome], f"Mismatch for ST9 {key}")
    check(outcomes["ineligible"] == 11 and original == 172, "Control count mismatch")
    return dict(status="PASS", experiment="transfer test only", associations=total,
                selected=len(unique), missense=189, missense_flags=evidence,
                route_counts=outcomes, separate_R010_strict_pass=original)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--refs", type=Path, help="Local folder containing P103.xlsx and R010.xlsx")
    parser.add_argument("--out", required=True, type=Path, help="New aggregate report JSON")
    parser.add_argument("--examples", type=Path, help="New private folder for the three study inputs")
    args = parser.parse_args()
    jar = args.jar.resolve(strict=True)
    pins = json.loads(Path(__file__).with_name("references.json").read_text(encoding="utf-8"))
    report = dict(jar_sha256=sha(jar), references=pins)
    with tempfile.TemporaryDirectory() as scratch:
        root = Path(scratch)
        refs = args.refs or root
        for name, pin in pins.items():
            if not args.refs:
                with urllib.request.urlopen(pin["url"], timeout=150) as response:
                    (refs / name).write_bytes(response.read(pin["bytes"] + 1))
            check((refs / name).stat().st_size == pin["bytes"] and sha(refs / name) == pin["sha256"],
                  "Restore the pinned PMC workbook " + name)

        def run(mode, options, dest):
            result = subprocess.run([args.java, "-jar", jar, "revel", mode, *options, "--out", dest],
                                    cwd=root, capture_output=True, timeout=120)
            check(result.returncode == 0, (mode, result.stderr[-700:]))
            check((dest / "WARNINGS.md").is_file() and b"Research only" in result.stderr, mode)
            check(json.loads((dest / "analysis-status.json").read_text())["exit_code"] == 0, mode)
            hashes = {p.name: sha(p) for p in dest.glob("*.tsv")}
            report.setdefault("products", {})[dest.name] = hashes

        report["cases"] = {"P103": p103.verify(refs / "P103.xlsx", root, run),
                           "R010": transfer(refs / "R010.xlsx", root, run)}
        sources = ["P103-odds.tsv", "P103-ap.tsv", "R010.tsv"]
        report["inputs"] = {name: sha(root / name) for name in sources}
        check(report["jar_sha256"] == sha(jar), "JAR changed during verification")
        if args.examples:
            args.examples.mkdir(mode=0o700)
            for name in sources:
                (args.examples / name).write_bytes((root / name).read_bytes())
    with args.out.open("x", encoding="utf-8") as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write("\n")


if __name__ == "__main__":
    main()
