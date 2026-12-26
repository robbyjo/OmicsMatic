# SPDX-License-Identifier: GPL-3.0-or-later
"""Run P042 R on generated calls and audit the private workbook independently."""
import argparse
import csv
import hashlib
import itertools
import json
import subprocess
import sys
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path

import openpyxl
from fixture import generate

R_SHA = "77478aae9b6a63c95e45ed4455ed324d150b65d3083af0af62f3a1edd55900f2"
BOOK_SHA = "ade8a1ca6d097a05da45531caec534620cbb61b0d26201dfb63337136b1d4888"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def audit(book, result):
    wb = openpyxl.load_workbook(book, read_only=True, data_only=True)
    try:
        clinical = {str(r[0]): (str(r[15]), str(r[16])) for r in wb["ST12"].iter_rows(
            min_row=5, max_row=1368, max_col=17, values_only=True)}
        variants = list(wb["ST2"].iter_rows(min_row=4, max_row=91, max_col=11, values_only=True))
    finally:
        wb.close()
    assert len(clinical) == 1364 and len(variants) == 88
    rows = read(result / "rows.tsv")
    fields = ["source_row", "id", "chrom", "pos", "ref", "alt", "gene", "hgvsc", "hgvsp",
              "consequence", "clinvar", "hrd_score", "pam50", "intclust"]
    assert list(rows[0]) == fields
    for i, (v, row) in enumerate(zip(variants, rows, strict=True), 4):
        raw = [str(i)] + [str(x) if x is not None else "" for x in v] + list(clinical[str(v[0])])
        for name, value in zip(fields, raw, strict=True):
            if name == "hrd_score":
                assert abs(Decimal(value) - Decimal(row[name])) < Decimal("1e-14")
            else:
                assert value == row[name], (i, name)

    def total(batch):
        return (len(batch), len({r["id"] for r in batch}),
                len({(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in batch}))

    def actual(path, length):
        counts = {}
        for row in read(path):
            key = tuple(row.values())[:length]
            assert key not in counts
            counts[key] = tuple(int(row[k]) for k in ("rows", "ids", "alleles"))
        return counts

    labels = ["gene", "consequence", "clinvar", "pam50", "intclust"]
    summary = {("all", "all"): total(rows)}
    cross = {}
    for size, dest in [(1, summary), (2, cross)]:
        for cols in itertools.combinations(labels, size):
            groups = defaultdict(list)
            for row in rows:
                groups[tuple(x for col in cols for x in (col, row[col]))].append(row)
            dest.update({key: total(batch) for key, batch in groups.items()})
    assert actual(result / "summary.tsv", 2) == summary
    assert actual(result / "cross.tsv", 4) == cross
    assert total(rows) == (88, 81, 51)
    return dict(clinical_ids=len(clinical), rows=len(rows), fields_checked=len(rows)*len(fields),
                unique_ids=81, alleles=51, summary_rows=len(summary), pairwise_rows=len(cross),
                gene_rows_ids_alleles={k: summary["gene", k] for k in ["BRCA1", "BRCA2"]},
                blank_clinvar=summary["clinvar", ""][0], unknown_clinvar=summary["clinvar", "Unknown"][0],
                blank_protein=sum(r["hgvsp"] == "" for r in rows))


def compare(oracle, result, inputs):
    def r(name):
        return read(oracle / (name + ".tsv"))

    def java(name):
        return read(result / (name + ".tsv"))

    samples = java("samples")
    expected = r("samples")
    assert len(expected) == 13
    assert Counter((x["tumor_id"], Decimal(x["prop"]), x["pam50"], x["hrd"], x["g"], x["s"])
                   for x in expected) == Counter((x["tumor_id"], Decimal(x["prop"]), x["pam50"],
                                                  x["hrd"], x["germline"], x["somatic"]) for x in samples)
    assert Counter((x["pam50"], x["BIN"], x["n"]) for x in r("subtype")) == Counter(
        (x["pam50"], x["hrd"], x["tumors"]) for x in java("subtype"))
    matrix, genes = Counter(), Counter()
    for source in ("germline", "somatic"):
        for row in r(source + "-calls"):
            symbol = row.pop("SYMBOL")
            matrix.update((k, source, symbol, v) for k, v in row.items() if v != "NA")
        genes.update((source, row["SYMBOL"], row[source[0]], row["n"]) for row in r(source))
    assert matrix == Counter((x["tumor_id"], x["source"], x["gene"], x["events"]) for x in java("calls"))
    assert genes == Counter((x["source"], x["gene"], x["type"], x["tumors"]) for x in java("genes"))
    pins = Counter()
    for row in read(inputs / "pairs.tsv"):
        tumor = row.pop("tumor_id")
        pins.update((tumor, key, sha(inputs / file)) for key, file in row.items())
    assert Counter((x["tumor_id"], x["input"], x["sha256"]) for x in java("inputs")) == pins
    assert "equal 0.20" in (result / "WARNINGS.md").read_text(encoding="utf-8")
    return dict(generated_tumors=len(samples), input_files=sum(pins.values()), collapsed_calls=sum(matrix.values()),
                subtype_groups=len(r("subtype")), gene_groups=sum(genes.values()), events_emitted=len(java("events")),
                original_dplyr_deprecation_warnings=int((oracle / "deprecated.txt").read_text()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "rscript", "source", "workbook", "work"):
        parser.add_argument("--" + key, type=lambda s: Path(s).resolve(), required=True)
    args = parser.parse_args()
    assert sha(args.source) == R_SHA and sha(args.workbook) == BOOK_SHA
    root = args.work
    root.mkdir(exist_ok=False)
    inputs, oracle = root / "input", root / "oracle"
    generate(inputs)
    subprocess.run([args.rscript, "--vanilla", Path(__file__).with_name("reference.R").resolve(),
                    args.source, inputs, oracle], check=True, cwd=root)

    def check(name, code, operation, *options):
        dest = root / name
        run = subprocess.run([args.java, "-jar", args.jar, "p042-somatic-qc", operation, *options,
                              "--out", dest, "--no-log", "--no-config"], cwd=root, capture_output=True)
        assert run.returncode == code, (name, run.returncode)
        status = json.loads((dest / "analysis-status.json").read_text())
        assert status["exit_code"] == code
        if code:
            assert not list(dest.rglob("*.tsv")) and not (dest / "work").exists()
            signal = "FAIL2" if code == 2 else "SKIP3"
            assert signal.encode() in run.stderr and signal in (dest / "WARNINGS.md").read_text()
        return dest

    scores, pairs = inputs / "scores.tsv", inputs / "pairs.tsv"
    native = check("hr-pathway", 0, "hr-pathway", "--scores", scores, "--pairs", pairs)
    result = compare(oracle, native, inputs)
    brca = check("brca", 0, "brca", "--workbook", args.workbook)
    book = audit(args.workbook, brca)
    check("absent", 3, "brca", "--workbook", root / "absent.xlsx")
    check("altered", 2, "brca", "--workbook", scores)
    bad = root / "invalid.tsv"
    bad.write_text(scores.read_text().replace("0.20001", "20.001"), encoding="utf-8")
    check("range", 2, "hr-pathway", "--scores", bad, "--pairs", pairs)
    missing = root / "missing.tsv"
    missing.write_text(pairs.read_text().replace("03_somatic/T12", "missing/T12", 1), encoding="utf-8")
    check("missing", 3, "hr-pathway", "--scores", scores, "--pairs", missing)
    report = dict(hr_pathway=result, workbook=book, missing_input_skips=2, invalid_input_failures=2,
                  partial_tables_on_error=0, openpyxl=openpyxl.__version__)
    (root / "comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report))


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run without -O to enable comparison checks")
    main()
