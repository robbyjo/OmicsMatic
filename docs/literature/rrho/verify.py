# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the packaged RRHO command against the article and study-script implementations."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import tarfile
import urllib.request
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
RRHO2 = "https://raw.githubusercontent.com/RRHO2/RRHO2/9d8de398c01a9ae965c53c92c3f416360c6193ef/R/"
SOURCES = {
    "RRHO_1.46.0.tar.gz": (
        "https://bioconductor.org/packages/3.20/bioc/src/contrib/RRHO_1.46.0.tar.gz",
        "c68fd1b4f10f87de81d9b873d3975978d83647e0f1e92d2004d4f5b0802e3442"),
    "study.R": (
        "https://raw.githubusercontent.com/mjgirgenti/PTSDsnDLPFC/147df49c4551eee49bd2535b056d4efbbabd29ff/RNA/RRHO.R",
        "8feffae7850f0392ba0af4709f6884f05f5e6837fa439b9f0227d7f8754e31d9"),
    "numericListOverlap.R": (
        RRHO2 + "numericListOverlap.R", "8f33267e83199c562be62376c2fd2830ad55678ecd19cdfb56c43a1ee051cc86"),
    "RRHO2_initialize.R": (
        RRHO2 + "RRHO2_initialize.R", "6359394a08c32368262d0793fca070c6ba5444114b05e5ba49e90cfc95966dd3"),
}


def require(condition, detail):
    if not condition:
        raise RuntimeError(detail)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def providers(work, local):
    provider = local or work / "sources"
    if not local:
        provider.mkdir()
    for name, (url, expected) in SOURCES.items():
        source = provider / name
        if not local:
            with urllib.request.urlopen(url, timeout=60) as stream:
                source.write_bytes(stream.read())
        require(digest(source) == expected, f"Incorrect source digest for {name}. Restore {url}")
    with tarfile.open(provider / "RRHO_1.46.0.tar.gz") as archive:
        data = archive.extractfile("RRHO/R/ExpressionAnalysis.R").read()
        (work / "ExpressionAnalysis.R").write_bytes(data)
    return provider


STUDY_TABLE = "ca7d0a03116ca19e672cb421313bc19104d3506545ba6217f14313c071cb9681"


def study_inputs(work, path):
    require(digest(path) == STUDY_TABLE, "Restore R045 Supplementary Data Table 3 (MAST)")
    with path.open(encoding="utf8", newline="") as stream:
        mg = [row for row in csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
              if row["Celltype"] == "MG"]
    require(len(mg) == 5335, "MG input size")
    kept = {}
    for label in ("PTSD", "MDD"):
        with (work / (label.lower() + ".tsv")).open("w", encoding="utf8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["Celltype", "Genename", "FDR", "log2FC"])
            kept[label] = []
            for row in mg:
                fdr, fc = row[label + " MAST FDR"], row[label + " MAST log2FC"]
                if not fdr and not fc:
                    continue
                require(fdr and fc, "Partial pair in MG measurements")
                writer.writerow(["MG", row["Genename"], fdr, fc])
                kept[label].append(row["Genename"])
    require(list(map(len, kept.values())) == [5290, 5331], "condition counts")
    common = set(kept["PTSD"]) & set(kept["MDD"])
    return [gene for label in ("PTSD", "MDD") for gene in kept[label] if gene not in common]


def inputs(work, n):
    rng = random.Random(n)
    for k, label in enumerate(("ptsd", "mdd")):
        rows = []
        for i in range(n):
            # Signed structure in four tails, a noisy centre and two ties.
            fc = rng.uniform(-1, 1)
            fdr = rng.uniform(.01, .95)
            if i < 80:
                sign = ((1, -1, 1, -1), (1, -1, -1, 1))[k][i // 20]
                fc = sign * rng.uniform(2, 4)
                fdr = 0 if i == k else rng.uniform(.0001, .005)
            if i in (90, 91):
                fc, fdr = .5, .01
            if i in (92, 93):
                fdr = 1
            rows.append(["EXN", f"G{i:04}", fdr, fc])
        rng.shuffle(rows)
        rows.extend([["EXN", f"{label}_only", 1e-8, 1], ["other", "G0001", 1e-10, 2]])
        with (work / (label + ".tsv")).open("w", encoding="utf8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["Celltype", "Genename", "FDR", "log2FC"])
            writer.writerows(rows)


def table(p):
    with p.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def compare(work, n, excluded):
    directory = work / "ok"
    errors = {}

    def check(name, a, b):
        error = abs(float(a) - float(b))
        require(error <= 1e-9, f"{name} mismatch {a} vs {b}")
        errors[name] = max(error, errors.get(name, 0))

    ranks = table(directory / "ranks.tsv")
    for source in ("ptsd", "mdd"):
        a = [row for row in ranks if row["list"] == source.upper()]
        b = table(work / (source + "-rank.tsv"))
        require(len(a) == len(b) == n, source + " rank counts")
        for i, (x, y) in enumerate(zip(a, b), 1):
            require(x["gene"] == y["Genename"] and int(x["rank"]) == i, f"{source} rank {i}")
            check("DDE", x["DDE"], y["DDE"])
            if float(x["FDR"]) == 0:
                require(float(x["effective_FDR"]) == 1e-8, "floor before intersection")
    require([x["gene"] for x in table(directory / "excluded.tsv")] == excluded,
            "excluded identifiers")
    grid, ref = table(directory / "grid.tsv"), table(work / "reference.tsv")
    require(len(ref) == len(grid) == ((n - 1) // 20 + 1) ** 2, "grid size")
    for x, y in zip(grid, ref):
        for key in ("row", "column", "forward_overlap"):
            require(int(x[key]) == int(y[key]), f"{key} mismatch {x} vs {y}")
        for key in ("forward_neg_log10_p", "neg_log10_p", "log10_odds"):
            check(key, x[key], y[key])

    peaks = table(directory / "maxima.tsv")
    genes = table(directory / "genes.tsv")
    require(len(peaks) == 8, "peak count")
    gene_count = 0
    for metric, field in (("hyper", "neg_log10_p"), ("fisher", "log10_odds")):
        for q in ("uu", "dd", "ud", "du"):
            peak, = [x for x in peaks if x["metric"] == metric and x["quadrant"] == q]
            best = max((y for x, y in zip(grid, ref) if x["quadrant"] == q), key=lambda y: float(y[field]))
            require((peak["row"], peak["column"]) == (best["row"], best["column"]), f"{metric}/{q} peak")
            check(field, peak["score"], best[field])
            ids = [x["gene"] for x in genes if x["metric"] == metric and x["quadrant"] == q]
            expected = (work / f"{metric}.{q}.txt").read_text().splitlines()
            require(ids == expected and len(ids) == int(peak["genes"]), f"{metric}/{q} overlap {ids[:3]} vs {expected[:3]}")
            gene_count += len(ids)
    require(len(genes) == gene_count, "unexpected rows")
    require(len(ET.parse(directory / "maps.svg").findall(".//{http://www.w3.org/2000/svg}image")) == 2,
            "missing RRHO2 maps")
    return {"shared_genes": n, "rank_rows": len(ranks), "grid_cells": len(grid),
            "peak_lists": len(peaks), "overlap_rows": gene_count, "max_absolute_errors": errors}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "work", "receipt", "rscript", "provider"):
        parser.add_argument("--" + key, type=lambda v: Path(v).resolve(), required=key not in ("rscript", "provider"))
    parser.add_argument("--study-table", type=lambda v: Path(v).resolve(), help="R045 Supplementary Data Table 3")
    args = parser.parse_args()
    require(not args.receipt.exists(), "Use a new receipt path")
    args.work.mkdir(parents=True, exist_ok=False)
    provider = providers(args.work, args.provider)
    results = []
    for n in ([497, 620, 5286] if args.study_table else [497, 620]):
        work = args.work / str(n)
        work.mkdir()
        if n == 5286:
            label = "MG"
            excluded = study_inputs(work, args.study_table)
        else:
            label = "EXN"
            excluded = ["ptsd_only", "mdd_only"]
            inputs(work, n)
        (work / "ExpressionAnalysis.R").write_bytes((args.work / "ExpressionAnalysis.R").read_bytes())
        subprocess.run([args.rscript or "Rscript", "--vanilla", HERE / "reference.R", provider],
                       cwd=work, check=True, timeout=240)

        def execute(ptsd, folder, code):
            cmd = [args.java, "-jar", args.jar, "rrho", "compare", "--ptsd", ptsd, "--mdd", "mdd.tsv",
                   "--celltype", label, "--out", folder, "--no-config", "--no-log"]
            run = subprocess.run(cmd, cwd=work, capture_output=True, timeout=90)
            require(run.returncode == code, f"{folder} got {run.returncode}. {run.stderr[-700:]}")
            dest = work / folder
            require((dest / "WARNINGS.md").is_file() and (dest / "analysis-status.json").is_file(), folder)
            if code:
                marker = b"SKIP3" if code == 3 else b"FAIL2"
                require(marker in run.stderr and not (dest / "grid.tsv").exists(), f"{folder} failure handling")

        execute("ptsd.tsv", "ok", 0)
        execute("missing.tsv", "missing", 3)
        (work / "bad.tsv").write_text(f"Celltype\tGenename\tFDR\tlog2FC\n{label}\tx\t-1\t2\n")
        execute("bad.tsv", "malformed", 2)
        result = compare(work, n, excluded)
        if label == "MG":
            result.update(table_3_sha256=STUDY_TABLE, celltype="MG", original_rows=5335,
                          missing_ptsd=45, missing_mdd=4, model="MAST only")
        results.append(result)
    receipt = {"tool": "rrho compare", "status": "PASS", "jar_sha256": digest(args.jar),
               "r_version": (work / "r-version.txt").read_text().strip(), "sources": SOURCES,
               "checks": results, "exit_codes": [0, 3, 2],
               "scope": "Synthetic signatures and optional public MAST summaries. No clinical or full-study replication."}
    args.receipt.parent.mkdir(parents=True, exist_ok=True)
    args.receipt.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n", encoding="utf8")
    print(json.dumps(results))


if __name__ == "__main__":
    main()
