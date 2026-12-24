#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare Java Wald results with all three published P228 bulk RNA tables (Zenodo 15391244)."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
import zipfile

ARCHIVE_SHA256 = "8ce6a4ea8e1ffe29c1bb2fe3a8a360be346bec2f84961de564c1181a328c17db"
HEADER = "gene baseMean log2FoldChange lfcSE stat pvalue padj".split()
# All rows, missing raw p, ERCC controls, adjusted p below 0.1.
EXPECTED = {"iPSC": (19102, 239, 0, 123), "NPC": (19093, 0, 0, 1393), "Neuron": (20015, 0, 46, 947)}
STAT_ABS = 2e-12
PROB_REL = 2e-11  # No absolute tolerance floor for very small probabilities.


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path, source=False, ranks=False):
    header = ["gene", "stat"] if ranks else HEADER
    if source:
        header = ["", *HEADER[1:]]
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="," if source else "\t", strict=True)
        require(next(reader, None) == header, f"Unexpected header in {path.name}")
        rows = []
        for line, fields in enumerate(reader, 2):
            label = f"{path.name} line {line}"
            require(len(fields) == len(header) and fields[0], f"Malformed {label}")
            values = [None if v == "NA" else float(v) for v in fields[1:]]
            require(all(v is not None and math.isfinite(v) for v in values[:4]), f"Nonfinite estimate in {label}")
            if not ranks:
                p, adj = values[-2:]
                require((p is None and adj is None) or
                        (p is not None and adj is not None and 0 < p <= 1 and 0 < adj <= 1),
                        f"Invalid probability in {label}")
            rows.append((fields[0], *values))
    require(len({row[0] for row in rows}) == len(rows), f"Duplicate identifier in {path.name}")
    return rows


def check_bh(rows, label):
    # R p.adjust excludes missing p values from the effective family size.
    valid = sorted((r for r in rows if r[5] is not None), key=lambda r: r[5])
    best = 1.0
    largest = 0.0
    for rank in range(len(valid), 0, -1):
        row = valid[rank - 1]
        best = min(best, row[5] * len(valid) / rank)
        largest = max(largest, abs(best - row[6]))
        require(math.isclose(best, row[6], rel_tol=1e-13), f"{label} BH discrepancy at rank {rank}")
    return largest


def compare(name, source, directory):
    expected = read(source, source=True)
    actual = read(directory / "results.tsv")
    require(len(expected) == len(actual), f"{name} result length")
    selected = [r for r in actual if r[6] is not None and r[6] < 0.1]
    order = sorted((r for r in actual if r[5] is not None), key=lambda r: -r[4])
    missing = sum(r[5] is None for r in expected)
    ercc = sum(r[0].startswith("ERCC") for r in expected)
    require((len(actual), missing, ercc, len(selected)) == EXPECTED[name], f"{name} unexpected counts")
    errors = dict(stat=0.0, pvalue=0.0, padj=0.0)
    for line, (ref, got) in enumerate(zip(expected, actual), 2):
        require(ref[:4] == got[:4], f"{name} order, identifier or estimate changed at line {line}")
        for index, field in enumerate(errors, 4):
            a, b = ref[index], got[index]
            if a is None or b is None:
                require(a is b, f"{name} changed {field} missingness at line {line}")
                continue
            delta = abs(a - b)
            errors[field] = max(errors[field], delta)
            match = delta <= STAT_ABS if field == "stat" else math.isclose(a, b, rel_tol=PROB_REL)
            require(match, f"{name} {field} difference {delta:.5g} at line {line}")
    require(read(directory / "selected.tsv") == selected, f"{name} inconsistent selection")
    require([r[0] for r in selected] == [r[0] for r in expected if r[6] is not None and r[6] < 0.1],
            f"{name} selection differs from the published adjusted probabilities")
    require(read(directory / "wald-ranks.tsv", ranks=True) == [(r[0], r[4]) for r in order],
            f"{name} invalid signed Wald ranking")
    return dict(rows=len(actual), missing_p=missing, ercc=ercc, selected=len(selected), ranked=len(order),
                max_abs_stat=errors["stat"], max_abs_pvalue=errors["pvalue"], max_abs_padj=errors["padj"],
                max_abs_published_vs_bh=check_bh(expected, name + " published"),
                max_abs_java_vs_bh=check_bh(actual, name + " Java"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("java", "jar", "archive", "report"):
        parser.add_argument("--" + flag, required=True, type=Path)
    args = parser.parse_args()
    require(not args.report.exists(), "Choose a new report path")
    require(args.archive.stat().st_size == 101502369 and sha(args.archive) == ARCHIVE_SHA256,
            "Use the original bulkRNA-seq.zip from Zenodo record 15391244")
    digest = sha(args.jar)
    cases = {}
    with zipfile.ZipFile(args.archive) as archive, tempfile.TemporaryDirectory(prefix="p228-") as tmp:
        root = Path(tmp)
        for stage in EXPECTED:
            member = f"DEG/deseq2/{stage}-control-vs-{stage}-SMS/extended_info/DEG_table_extended_info.csv"
            source = root / (stage + ".csv")
            source.write_bytes(archive.read(member))
            out = root / stage
            subprocess.run([args.java, "-jar", args.jar, "deseq2-tools", "wald", "--input", source,
                            "--format", "csv", "--recompute", "true", "--filtering", "false", "--alpha", "0.1",
                            "--out", out, "--no-config", "--no-log"], check=True)
            cases[stage] = compare(stage, source, out)
    require(sha(args.jar) == digest and sha(args.archive) == ARCHIVE_SHA256, "Inputs changed during validation")
    report = dict(jar_sha256=digest, verifier_sha256=sha(Path(__file__)), archive_sha256=ARCHIVE_SHA256,
                  stat_abs_tolerance=STAT_ABS, probability_rel_tolerance=PROB_REL, cases=cases,
                  scope="Two-sided bulk results from published estimates with source p exclusions and BH over finite p.")
    with args.report.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
