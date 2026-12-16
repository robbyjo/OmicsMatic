#!/usr/bin/env python3
"""Check packaged bretigea against BRETIGEA findCells on the package's Allen brain data."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tarfile
from urllib.request import urlopen

COMMIT = "aede355f8a792d196fec557d3eef08075274bb3a"
URL = "https://codeload.github.com/cran/BRETIGEA/tar.gz/" + COMMIT
ARCHIVE_SHA = "5884e26a5ad4715f685da22517abee13da92be57a3ed78ce71d486906f8e8762"
PINS = {
    "R/findCells.R": "ac1d1fcfeb2e280460e245de62400ee570030c4ff7c285e96dc9e42781c31d38",
    "R/brainCells.R": "7e9f9f0234e195e6d941f8200edf61d478ecccadadc63c834fc3f00d6495ddab",
    "data/markers_df_human_brain.rda": "0a99420a8ce5fd493372d4fdc44e505b2aff8924248310a2e7c897b5f646e512",
    "data/aba_marker_expression.rda": "c1db910f60ff03b12438d593256acfe5a8a3719a2a0c02fa37c07dd6b3fa4457",
}


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha(path):
    with path.open("rb") as src:
        h = hashlib.sha256()
        for chunk in iter(lambda: src.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def prepare(work, archive):
    if archive is None:
        archive = work / "BRETIGEA.tar.gz"
        with urlopen(URL, timeout=90) as response:
            archive.write_bytes(response.read())
    require(sha(archive) == ARCHIVE_SHA, "Check the BRETIGEA source archive against the pinned commit")
    with tarfile.open(archive) as source:
        for name, digest in PINS.items():
            entry = source.getmember("BRETIGEA-" + COMMIT + "/" + name)
            require(entry.isfile(), name)
            path = work / Path(name).name
            path.write_bytes(source.extractfile(entry).read())
            require(sha(path) == digest, name)


def check(method, work, result):
    expected = rows(work / (method + ".tsv"))
    actual = rows(result / "scores.tsv")
    require(len(expected) == len(actual) == 377, "sample count")
    cols = list(expected[0])[1:]
    require(len(cols) == 12 and "neu" in cols and "neu_unscaled" in cols, "cell types")
    errors = []
    for a, b in zip(actual, expected):
        require(list(a) == list(b) and a["sample"] == b["sample"], "headers or sample order")
        errors.extend(abs(float(a[c]) - float(b[c])) for c in cols)
    cor = rows(result / "correlations.tsv")
    ref = {(r["score"], pc): float(v) for r in rows(work / (method + "-cor.tsv"))
           for pc, v in r.items() if pc != "score"}
    require(len(cor) == len(ref) == 120 and {(r["score"], r["pc"]) for r in cor} == set(ref),
            "PC identifiers or scores")
    ce = [abs(float(r["pearson_r"]) - ref[r["score"], r["pc"]]) for r in cor]
    require(all(math.isfinite(x) and x < 1e-8 for x in errors + ce), "R comparison " + method)
    audit = rows(result / "selection.tsv")
    selected = [(r["markers"], r["cell"]) for r in audit if r["decision"] == "selected"]
    require(len(audit) == 5500 and selected == [(r["values"], r["ind"]) for r in rows(work / "selected.tsv")],
            "ranked marker selection")
    warning = (result / "WARNINGS.md").read_text(encoding="utf-8")
    require("neu used 49" in warning and "opc used 11" in warning, "insufficient marker warnings")
    return dict(selected=len(selected), scores=len(errors), correlations=len(ce),
                max_score_error=max(errors), max_correlation_error=max(ce))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    for name in ("jar", "work", "receipt", "archive"):
        parser.add_argument("--" + name, type=Path, required=name != "archive")
    args = parser.parse_args()
    require(not args.receipt.exists(), "Use a fresh --receipt")
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    jar = args.jar.resolve(strict=True)
    src = Path(__file__).resolve()
    oracle = src.with_name("reference.R")
    receipt = dict(jar_sha256=sha(jar), verifier_sha256=sha(src), reference_sha256=sha(oracle),
                   upstream=URL, archive_sha256=ARCHIVE_SHA, upstream_files=PINS, version="BRETIGEA 1.0.3")
    prepare(work, args.archive)
    env = dict(os.environ, TEMP=str(work), TMPDIR=str(work), TMP=str(work), LANGUAGE="en", LC_ALL="C")
    r = subprocess.run([args.rscript, "--vanilla", oracle], cwd=work, env=env,
                       capture_output=True, timeout=180)
    require(r.returncode == 0, r.stderr.decode(errors="replace")[-1500:])
    receipt["r_version"] = (work / "version.txt").read_text().strip()

    def invoke(name, expression, expected, *extra):
        result = work / name
        command = [args.java, "-jar", jar, "bretigea", "score", "--input", work / expression,
                   "--markers", work / "markers.tsv", "--pcs", work / "pcs.tsv",
                   "--out", result, *extra, "--no-config", "--no-log"]
        proc = subprocess.run(command, cwd=work, env=env, capture_output=True, timeout=180)
        message = proc.stderr.decode(errors="replace")
        require(proc.returncode == expected, f"{name} exited {proc.returncode}: {message[-1500:]}")
        status = json.loads((result / "analysis-status.json").read_text())
        require(status["exit_code"] == expected, name)
        if expected:
            tag = "SKIP3" if expected == 3 else "FAIL2"
            require(tag in message and tag in (result / "WARNINGS.md").read_text(), "visible diagnostic")
            for file in ("selection.tsv", "scores.tsv", "correlations.tsv"):
                require(not (result / file).exists(), "partial output " + file)
        return result

    receipt["SVD"] = check("SVD", work, invoke("default", "expression.tsv", 0))
    receipt["PCA"] = check("PCA", work, invoke("prcomp", "expression.tsv", 0, "--method", "PCA"))
    (work / "invalid.tsv").write_text("gene\ts1\ts2\nAQP4\tNA\t1\n")
    invoke("invalid", "invalid.tsv", 2)
    invoke("absent", "absent.tsv", 3)
    receipt["exit_codes"] = [0, 2, 3]
    require(sha(jar) == receipt["jar_sha256"], "JAR changed")
    args.receipt.parent.mkdir(parents=True, exist_ok=True)
    with args.receipt.open("x", encoding="utf-8") as file:
        json.dump(receipt, file, indent=2, sort_keys=True)
        file.write("\n")
    print(json.dumps(receipt, sort_keys=True))


if __name__ == "__main__":
    main()
