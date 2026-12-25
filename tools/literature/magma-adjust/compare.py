#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check supplied MAGMA results against R, three paper supplements and known family choices."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET
import zipfile

import p077
import p150

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
HEADER = "family trait kind results p_column method alpha n_tests".split()
P072_SHA = "5fab8e371bca73367f6cbfb850f310ae812639a4a618ffac6921d832871ea18b"


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def table(path, header, records):
    with path.open("x", encoding="utf-8", newline="") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(header)
        out.writerows(records)


def read_p072(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == P072_SHA
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with zipfile.ZipFile(path) as z:
        strings = ["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet9.xml")).find(ns + "sheetData")
        for i, row in enumerate(sheet, 1):
            if i > 16993:
                break
            assert int(row.attrib["r"]) == i
            fields = {}
            for cell in row:
                key = cell.attrib["r"].rstrip("0123456789")
                value = cell.findtext(ns + "v")
                fields[key] = strings[int(value)] if cell.get("t") == "s" else value
            if i == 1:
                assert [fields[k] for k in "BGIL"] == ["ONTOLOGY_TERM", "P", "P_FDR", "CONDITIONAL"]
                continue
            assert fields["B"]
            yield ("ST9_" + str(i), fields["G"], float(fields["I"]),
                   (fields.get("L") or "").startswith("Discard term."))


def prepare_p072(archive, directory):
    expected = list(read_p072(archive))
    assert len(expected) == 16992
    table(directory / "manifest.tsv", HEADER,
          [["P072", "combined", "set", "terms.tsv", "P", "bh", .05, 16992]])
    table(directory / "terms.tsv", ["VARIABLE", "TYPE", "P"],
          ((k, "SET", p) for k, p, _, _ in expected))
    return expected


def check_p072(expected, output):
    significant = discarded = 0
    errors = []
    for (key, p, published, discard), row in zip(expected, rows(output / "results.tsv"), strict=True):
        assert row["id"] == key and float(row["p"]) == float(p)
        assert (published < .05) == (row["significant"] == "true")
        errors.append(abs(published - float(row["adjusted_p"])))
        significant += published < .05
        if discard:
            assert published < .05
            discarded += 1
    assert (significant, discarded) == (43, 3)
    assert max(errors) < 5.33e-5 and sum(e > 5e-10 for e in errors) == 36
    return dict(sha256=P072_SHA, tested=len(errors), bh_significant=significant,
                max_error_vs_printed_fdr=max(errors), differences_above_5e_10=36,
                author_discard_notes=discarded, retained_after_author_notes=significant-discarded,
                conditional_regression_refitted=False, european_subset_retested=False)


def prepare_fixtures(directory):
    records = []
    def add(family, trait, kind, file, column, method, alpha, n):
        target = directory / file
        if not target.exists():
            shutil.copyfile(ROOT / "src/test/resources/magma" / file, target)
        records.append([family, trait, kind, file, column, method, alpha, n])

    for model in ["summary-mean", "summary-top", "summary-multi", "raw-linreg"]:
        name = model + ".genes.out.txt"
        col = "P_MULTI" if model == "summary-multi" else "P"
        add(model, model, "gene", name, col, "bh", .05, 201)
    for trait in ["summary-mean", "summary-top"]:
        add("pooled", trait, "gene", trait + ".genes.out.txt", "P", "bh", .05, 402)
    add("partial", "A", "gene", "summary-mean.genes.out.txt", "P", "bonferroni", .05, 17674)
    add("fixed", "A", "gene", "summary-mean.genes.out.txt", "P", "fixed", 2.83e-6, 17674)
    for kind, filename in [("set", "sets.gsa"), ("self", "sets.gsa.self"), ("property", "properties.gsa")]:
        file = filename + ".out.txt"
        lines = (ROOT / "src/test/resources/magma" / file).read_text().splitlines()
        n = sum(bool(line.strip()) and not line.startswith("#") for line in lines) - 1
        add(kind, "A", kind, file, "P", "bonferroni", .05, n)
    table(directory / "manifest.tsv", HEADER, records)


def compare_r(args, directory, output):
    reference = directory / "R.tsv"
    subprocess.run([args.rscript, "--vanilla", HERE / "reference.R",
                    directory / "manifest.tsv", reference], check=True, timeout=240)
    count = 0
    error = 0.0
    for ref, result in zip(rows(reference), rows(output / "results.tsv"), strict=True):
        for key in ("family", "trait", "id"):
            assert ref[key] == result[key], (key, ref[key], result[key])
        assert ref["significant"].lower() == result["significant"]
        if ref["adjusted_p"] == "NA":
            assert result["adjusted_p"] == "NA"
        else:
            diff = abs(float(ref["adjusted_p"]) - float(result["adjusted_p"]))
            assert diff < 1e-12
            error = max(error, diff)
        count += 1
    assert count == sum(int(row["supplied"]) for row in rows(output / "families.tsv"))
    return dict(tests=count, max_abs_difference=error, decision_changes=0)


def main():
    if not __debug__:
        raise SystemExit("Use Python with assertions enabled.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--books", type=Path, required=True)
    p.add_argument("--java", default="java")
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--report", type=Path, required=True)
    args = p.parse_args()
    checks = {}
    with tempfile.TemporaryDirectory(prefix="magma-adjust-") as temp:
        for name in ("fixtures", "P150", "P072", "P077"):
            directory = Path(temp) / name
            directory.mkdir()
            output = directory / "output"
            book = args.books / (name + ".xlsx")
            if name == "fixtures":
                prepare_fixtures(directory)
            elif name == "P072":
                expected = prepare_p072(book, directory)
            else:
                module = {"P077": p077, "P150": p150}[name]
                module.prepare(book, directory)
            subprocess.run([args.java, "-jar", args.jar, "magma-tools", "--method", "adjust",
                            "--families", directory / "manifest.tsv", "--out", output], check=True, timeout=240)
            checks[name] = {"R": compare_r(args, directory, output)}
            if name == "P072":
                checks[name]["paper"] = check_p072(expected, output)
            elif name != "fixtures":
                checks[name]["paper"] = module.check(directory, output)
            print(name, checks[name]["R"], flush=True)
    with args.report.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(checks, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
