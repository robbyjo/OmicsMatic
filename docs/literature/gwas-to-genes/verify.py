"""Check independent residual calculations and published G2G signal assignments."""
import argparse
import collections
import csv
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import openpyxl


def verify(ok, message):
    if not ok:
        raise ValueError(message)


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write(path, header, rows):
    with path.open("x", encoding="utf8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(header.split())
        writer.writerows(rows)
    return path


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def residual(x, y):
    design = np.column_stack((np.ones(len(x)), x))
    return y - design @ np.linalg.lstsq(design, y, rcond=None)[0]


def regression(work, run):
    # Precomputed source sums, with coding evidence counted as one source.
    inputs = [
        ("G1", "a", 100, 71, "1 both 1 none 0 .01 damaging 1 1", 8, 5),
        ("G1", "b", 100, 54, "1 none 0 none 0 .05 benign 0 0", 2, 2),
        ("G2", "b", 123, 54, "0 smr 1 coloc 0 .03 none 1 1", 6, 5),
        ("G3", "c", 73, 12, "1 none 0 both 1 .2 damaging 0 1", 6.5, 4),
        ("G4", "d", 135, 84, "0 both 0 smr 1 .1 none 0 0", 3.5, 2),
        ("G5", "e", 98, 90, "1 none 0 none 0 .05 none 0 0", 1.5, 1),
        ("G6", "a", 57, 71, "0 coloc 0 none 0 .001 benign 1 1", 4.5, 4),
    ]
    header = ("stratum gene signal chr start end pos ld_bp closest eqtl eqtl_independent "
              "pqtl pqtl_independent magma_fdr coding abc pops")
    body = [["test", g, s, 3, 1000, 1000+n, 900, ld, *flags.split()] for g, s, n, ld, flags, _, _ in inputs]
    table = write(work / "pairs.tsv", header, body)
    result = run("calculation", 0, "score", "--evidence", table)
    pairs = read(result / "pairs.tsv")
    verify(len(pairs) == len(inputs), "pair count")
    y = np.array([r[5] for r in inputs])
    values = residual([r[3] for r in inputs], y)
    delta = []
    for i, row in enumerate(pairs):
        g, s, n, ld, flags, total, sources = inputs[i]
        verify((row["gene"], row["signal"], float(row["raw"]), int(row["n_sources"])) ==
               (g, s, total, sources), (i, row))
        delta.append(abs(float(row["ld_residual"]) - values[i]))
    second = np.r_[max(values[:2])+1, values[2:]]
    indices = [0, 2, 3, 4, 5, 6]
    reference = residual([inputs[i][2] for i in indices], second)
    expected = {inputs[idx][0]: value for idx, value in zip(indices, reference)}
    actual = read(result / "genes.tsv")
    verify([x["gene"] for x in actual] == sorted(expected, key=expected.get, reverse=True), "residual ranks")
    delta.extend(abs(float(x["score"]) - expected[x["gene"]]) for x in actual)
    verify(max(delta) < 1e-11, delta)
    dup = write(work / "duplicate.tsv", header, [*body, body[0]])
    run("invalid", 2, "score", "--evidence", dup)
    run("missing", 3, "score", "--evidence", work / "absent")
    return dict(pairs=len(pairs), genes=len(actual), max_abs_error=float(max(delta)), invalid=2, missing=3)


def published(work, book, run):
    verify(digest(book) == "785dfae5c6ee635a705317bab5ad671925333d4aa295437441b07b7f0c462465", "workbook hash")
    wb = openpyxl.load_workbook(book, read_only=True, data_only=True)

    def get(i):
        sheet = next(x for x in wb if x.title.startswith("ST" + str(i) + " "))
        it = iter(sheet.values)
        next(it)
        return [r for r in it if r[0] is not None]

    try:
        genes = []
        for i, group in [(13, "European-only"), (14, "ancestry combined")]:
            for r in get(i):
                sources = sum(v not in (None, "NA") for v in r[8:14])
                verify(sources == r[15], ("source count", r[0]))
                genes.append([group, r[0], r[6], sources, r[14], r[7]])
        discovery = [(r[5], r[0]) for r in get(2)]
        targets = {(r[3], r[0]): (r[4], r[5]) for r in get(19)}
        high = {r[0] for r in get(18)}
    finally:
        wb.close()
    verify(len(genes) == 9444 and len(discovery) == 1080 and set(discovery) == targets.keys(), "key sets")
    table = write(work / "scores.tsv", "stratum gene score n_sources percentile signals", genes)
    queries = write(work / "discovery.tsv", "stratum signal", discovery)
    result = run("study", 0, "assign", "--genes", table, "--signals", queries)
    observed = collections.defaultdict(list)
    for r in read(result / "top.tsv"):
        observed[r["stratum"], r["signal"]].append(r)
    missing = {(r["stratum"], r["signal"]) for r in read(result / "unassigned.tsv")}
    verify(missing == {k for k in targets if targets[k][0] == "NA"} and len(missing) == 18, "unassigned")
    verify(set(observed) == set(targets)-missing, "assigned keys")
    for key, rows in observed.items():
        names = ",".join(f"{r['gene']}({r['percentile']}/{r['n_sources']})" for r in rows)
        verify((rows[0]["gene"], names) == targets[key], (key, names, targets[key]))
    selected = read(result / "genes-selected.tsv")
    verify({r["gene"] for r in selected} == high and len(selected) == 665, "high-confidence gene set")
    return dict(scored_gene_rows=len(genes), signals=len(targets), unassigned=len(missing),
                exact_top_lists=len(observed), unique_winners_two_sources=len(selected),
                both_strata=sum(r["discovery_strata"] == "2" for r in selected))


def main():
    parser = argparse.ArgumentParser()
    for key in ("source", "work", "java", "jar", "receipt"):
        parser.add_argument("--" + key, type=Path, required=True)
    opt = parser.parse_args()
    work = opt.work.resolve()
    work.mkdir()
    jar = opt.jar.resolve()
    book = opt.source / "cr18.xlsx"

    def run(name, expected, *args):
        out = work / name
        p = subprocess.run([opt.java.resolve(), "-jar", jar, "gwas-to-genes", *args,
                            "--out", out, "--no-log", "--no-config"], capture_output=True, cwd=work, timeout=120)
        verify(p.returncode == expected, (name, p.stderr[-400:]))
        verify(json.loads((out / "analysis-status.json").read_bytes())["exit_code"] == expected, name)
        if expected:
            verify(not list(out.glob("*.tsv")), "partial output")
            verify(("SKIP3" if expected == 3 else "FAIL2") in (out / "WARNINGS.md").read_text(), name)
        return out

    report = dict(jar_sha256=digest(jar), workbook_sha256=digest(book), synthetic=regression(work, run),
                  published=published(work, book, run))
    with opt.receipt.open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
