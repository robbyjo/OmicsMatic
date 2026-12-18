# SPDX-License-Identifier: GPL-3.0-or-later
"""Validate both Parse public matrices and the P085 decision rules. No external runtime."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def ranks(path):
    with (path / "cells.tsv").open(encoding="utf-8") as f:
        cells = list(csv.DictReader(f, delimiter="\t"))
    cells.sort(key=lambda row: -int(row["molecules"]))
    with (path / "knee.tsv").open(encoding="utf-8") as f:
        rows = csv.reader(f, delimiter="\t")
        check(next(rows) == ["rank", "barcode", "molecules"], "Rank header")
        for i, row in enumerate(cells):
            check(next(rows) == [str(i), row["barcode"], row["molecules"]], f"Rank {i}")
        check(next(rows, None) is None, "Extra rank")


def subset(inputs, full, result):
    with (full / "cells.tsv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    ids = {i: row["barcode"] for i, row in enumerate(rows, 1) if row["sample"] == "Donor_4"}
    mapping = {i: j for j, i in enumerate(ids, 1)}
    check(len(ids) == 867 and (result / "barcodes.tsv").read_text().splitlines() == list(ids.values()),
          "Sample selection changed barcode order")
    for table in ("genes.tsv", "features.tsv", "cells.tsv", "samples.tsv", "knee.tsv"):
        check(digest(full / table) == digest(result / table), "Selection changed " + table)

    def shape(f):
        return list(map(int, next(line for line in f if not line.startswith("%")).split()))

    with (inputs / "mini-count_matrix.mtx").open() as src, (result / "matrix.mtx").open() as dst:
        ni, ng, _ = shape(src)
        nr, nc, expected = shape(dst)
        check((ni, nr, nc) == (len(rows), ng, len(ids)), "Subset dimensions")
        entries = molecules = 0
        for line in src:
            cell, gene, value = map(int, line.split())
            if cell in mapping:
                check(list(map(int, next(dst).split())) == [gene, mapping[cell], value], "Subset coordinate")
                entries += 1
                molecules += value
        check(entries == expected and next(dst, None) is None, "Subset length")
    return {"donor": "Donor_4", "cells": len(ids), "entries": entries, "molecules": molecules}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    a = parser.parse_args()
    if os.path.lexists(a.out):
        raise FileExistsError(a.out)
    if not a.jar.is_file():
        raise FileNotFoundError(a.jar)
    here = Path(__file__).resolve().parent
    pins = json.loads((here / "sources.json").read_text(encoding="utf-8"))
    for item in pins:
        path = a.inputs / item["name"]
        check(path.stat().st_size == item["bytes"] and digest(path) == item["sha256"], "Changed " + path.name)
    sys.path.insert(0, str(here))
    from reference import verify
    from qc_reference import verify_qc

    def run(*args):
        cmd = [a.java, "-Xmx5g", "-jar", a.jar.resolve(), "splitpipe", *args]
        call = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=1800)
        if call.returncode == 3:
            raise FileNotFoundError(call.stderr[-500:])
        check(call.returncode == 0, call.stderr[-800:])
        dest = Path(args[args.index("--out") + 1])
        check(json.loads((dest / "analysis-status.json").read_text())["status"] == "completed", "Run failed")
        check("WARNING" in (dest / "WARNINGS.md").read_text(encoding="utf-8"), "Missing warnings")

    with TemporaryDirectory(prefix="parse-") as scratch:
        root = Path(scratch)
        legacy, mini, donor, qc = (root / name for name in ["legacy", "mini", "donor", "qc"])
        qc.mkdir()
        control = verify_qc(run, qc)
        for dest, prefix, matrix, genes in [(mini, "mini-", "count_matrix.mtx", "all_genes.csv"),
                                             (legacy, "", "DGE.mtx.gz", "genes.csv")]:
            args = ["dge", "--matrix", a.inputs / (prefix + matrix), "--genes", a.inputs / (prefix + genes),
                    "--cells", a.inputs / (prefix + "cell_metadata.csv")]
            run(*args, "--out", dest)
            ranks(dest)
            if dest == mini:
                run(*args, "--sample", "Donor_4", "--out", donor)
                subset_check = subset(a.inputs, mini, donor)
        result = verify(a.inputs, legacy, mini)
        for key, dest in [("legacy", legacy), ("mini", mini)]:
            with (dest / "summary.tsv").open() as f:
                totals = {row["metric"]: int(row["value"]) for row in csv.DictReader(f, delimiter="\t")}
            for name in ("cells", "genes", "at_least_1000", "molecules"):
                check(totals[name] == result[key][name], "Wrong summary " + name)
            check(totals["positive_entries"] == result[key]["nnz"] and
                  totals["entries"] == result[key]["stored_entries"], "Wrong entry counts")
            check(totals["gene_count_mismatches"] == totals["molecule_count_mismatches"] == 0,
                  "Cells disagree with metadata")
        result.update(status="verified", qc=control, subset=subset_check, jar_sha256=digest(a.jar),
                      scope="Supplied Parse matrices plus synthetic P085 filters. No raw or original pre-QC replay.")
    payload = json.dumps(result, indent=2, allow_nan=False) + "\n"
    with a.out.open("x", encoding="utf-8") as f:
        f.write(payload)
    print("Verified both controls. Review vendor report discrepancies. Raw analysis skipped.")


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, ModuleNotFoundError, PermissionError) as exc:
        print(f"SKIP3. Supply readable pinned files, Java, Python 3.11+ and NumPy. {exc}", file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print(f"FAIL2. Check hashes, outputs, software versions and free space. {type(exc).__name__} {exc}", file=sys.stderr)
        sys.exit(2)
