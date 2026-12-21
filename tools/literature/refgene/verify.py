"""Check human RefSeq region calls independently and measure agreement with three studies."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import urllib.request

from oracle import verify

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "revel"))
from workbook import sheet

PINS = Path(__file__).with_name("references.json")
HEADER = ["id", "build", "chrom", "start", "end"]


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def inputs(refs, root, name):
    table = root / (name + ".tsv")
    expected = {}
    build = "GRCh37" if name == "P088" else "GRCh38"
    indels = Counter()
    with table.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(HEADER)

        def emit(key, chrom, start, end, function, gene="", approved=""):
            check(key not in expected and start <= end and function, "Check row identifiers and intervals")
            writer.writerow([key, build, chrom, start, end])
            expected[key] = function, gene, approved

        book = refs / (name + ".xlsx")
        if name == "P088":
            for index, n in [(6, 45), (10, 83)]:
                rows = list(sheet(book, index))
                check("GRCh37" in rows[1]["F"] and rows[1]["N"] == "Function", "P088 headers")
                before = len(expected)
                for line, row in enumerate(rows[3:], 4):
                    if not row.get("D"):
                        continue
                    check(re.fullmatch(r"\d+:\d+:[ACGT]:[ACGT]", row["D"]) and
                          row["D"].split(":")[:2] == [row["E"], row["F"]], "P088 position")
                    pos = int(row["F"])
                    emit(f"S{index}-{line}", row["E"], pos, pos, row["N"])
                check(len(expected) - before == n, "P088 lead counts")
        elif name == "R037":
            anchors = {(row["C"], row["D"], row["E"]) for row in sheet(book, 4)
                       if row.get("C") in ("rs429358", "rs7412")}
            check(anchors == {("rs429358", "chr19", "44908684"), ("rs7412", "chr19", "44908822")},
                  "R037 GRCh38 anchors")
            rows = list(sheet(book, 5))
            check(rows[2]["AA"] == "Funcction of gene" and rows[2]["AB"] == "mapped Gene", "R037 headers")
            for line, row in enumerate(rows[3:], 4):
                # NEA and EA do not identify a reference allele. Compare reported positions only.
                pos = int(row["E"])
                if max(len(row["F"]), len(row["G"])) > 1:
                    indels["anchor_only"] += 1
                emit(f"S5-{line}", row["D"], pos, pos, row["AA"], row["AB"])
            check(len(expected) == 95, "R037 novel association count")
        else:
            rows = list(sheet(book, 1))
            check("hg38" in rows[1]["C"] and rows[1]["J"] == "ExonicFunc.refGene", "P208 headers")
            alleles = set()
            for line, row in enumerate(rows[2:], 3):
                if not row.get("A"):
                    continue
                pos = int(row["C"])
                ref, alt = row["D"], row["E"]
                check(row["A"] == "_".join(row[k] for k in "BCDE") and ref != alt, "P208 allele columns")
                alleles.add(row["A"])
                start = end = pos
                if len(ref) > len(alt):
                    check(ref.startswith(alt), "Unexpected deletion")
                    start, end = pos + len(alt), pos + len(ref) - 1
                    indels["deletion"] += 1
                elif len(alt) > len(ref):
                    check(alt.startswith(ref), "Unexpected insertion")
                    start = end = pos + len(ref) - 1
                    indels["insertion_left_flank"] += 1
                else:
                    check(len(ref) == 1, "Unexpected replacement")
                emit(f"S4-{line}", row["B"], start, end,
                     "splicing" if row["J"] == "splicing" else "exonic", row["F"], row["G"])
            check((len(expected), len(alleles)) == (1101, 1098), "P208 observation and allele counts")
    return table, build, expected, indels


def compare(dest, expected):
    differences = Counter()
    gene_differences = []
    gene_checks = Counter()
    rows = []
    with (dest / "regions.tsv").open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            key = row["id"]
            term, gene, approved = expected[key]
            if term != row["function"]:
                differences[f"{term} -> {row['function']}"] += 1
                rows.append(key)
            if gene:
                actual = row["genes"].split(";")
                if row["function"] == "intergenic":
                    actual = (row["left_genes"] + ";" + row["right_genes"]).split(";")
                if set(actual) == set(gene.split(";")):
                    gene_checks["reported_set"] += 1
                    continue
                gene_differences.append(key)
                if approved and actual == [approved]:
                    gene_checks["approved_symbol_only"] += 1
                elif gene in actual:
                    gene_checks["reported_plus_other"] += 1
                else:
                    gene_checks["unresolved"] += 1
    return dict(function_equal=len(expected) - len(rows), differences=differences, differing_rows=rows,
                gene_sets_compared=sum(bool(g) for _, g, _ in expected.values()), gene_checks=gene_checks,
                different_gene_rows=gene_differences)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path, help="New JSON report")
    parser.add_argument("--refs", type=Path, help="Folder containing all five pinned inputs")
    parser.add_argument("--examples", type=Path, help="New private folder for guide inputs")
    args = parser.parse_args()
    jar = args.jar.resolve(strict=True)
    pins = json.loads(PINS.read_text(encoding="utf-8"))
    report = dict(jar_sha256=sha(jar), references=pins, inputs={}, cases={}, products={})
    with tempfile.TemporaryDirectory() as scratch:
        root = Path(scratch)
        refs = args.refs.resolve() if args.refs else root
        for name, pin in pins.items():
            if not args.refs:
                with urllib.request.urlopen(pin["url"], timeout=180) as response:
                    (refs / name).write_bytes(response.read(pin["bytes"] + 1))
            check((refs / name).stat().st_size == pin["bytes"] and sha(refs / name) == pin["sha256"],
                  "Restore pinned file " + name)
        for name in ["R037", "P088", "P208"]:
            table, build, expected, indels = inputs(refs, root, name)
            reference = refs / ("hg19.refGene.txt.gz" if build == "GRCh37" else "hg38.refGene.txt.gz")
            dest = root / name
            run = subprocess.run([args.java, "-jar", jar, "refgene", "annotate", "--build", build,
                                  "--refgene", reference, "--input", table, "--out", dest],
                                 cwd=root, capture_output=True, timeout=180)
            check(run.returncode == 0, (name, run.stderr[-650:]))
            check(b"Location evidence only" in run.stderr and (dest / "WARNINGS.md").is_file(), "Warning")
            check(json.loads((dest / "analysis-status.json").read_text())["exit_code"] == 0, "Exit code")
            stats = verify(reference, table, dest / "regions.tsv")
            check(stats["rows"] == len(expected), "Observation count")
            report["cases"][name] = dict(independent_check="PASS", build=build, indels=indels, **stats,
                                         **compare(dest, expected))
            case = report["cases"][name]
            # Regression expectations for these exact coordinate releases. Keep the disagreements.
            baseline = {"R037": (95, 12, 1), "P088": (111, 3, 0), "P208": (1090, 1094, 55)}
            check((case["function_equal"], case["coding_or_splice"], len(case["different_gene_rows"]))
                  == baseline[name], "Recheck published annotations and all disagreements in " + name)
            report["inputs"][table.name] = sha(table)
            report["products"][name] = {p.name: sha(p) for p in dest.glob("*.tsv")}
        if args.examples:
            args.examples.mkdir(mode=0o700)
            for filename in report["inputs"]:
                shutil.copyfile(root / filename, args.examples / filename)
            for filename in pins:
                if filename.endswith(".gz"):
                    shutil.copyfile(refs / filename, args.examples / filename)
        check(sha(jar) == report["jar_sha256"], "JAR changed during verification")
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
