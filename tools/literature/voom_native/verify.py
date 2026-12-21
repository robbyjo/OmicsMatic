#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Native voom and the author's weighted covariate removal against pinned R sources."""
import argparse
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import runpy
import subprocess
import sys
import tarfile
import urllib.error
import urllib.request
import zipfile

REF = Path(__file__).with_name("reference.R")
ROOT = Path(__file__).resolve().parents[3]
DOCS = ROOT / "docs/literature"
SOURCE = ("https://raw.githubusercontent.com/LiChen1990/lncRNA_circRNA_eQTL/"
          "532bb9334753e4c753ca92c5d8afb34ec6215a97/eQTL_mapping/HBCC.circRNA.eQTL.com.txt")
AUTHOR_SHA = "10aafa985000f87cc2e738f23423bfc76213a8f837e1d001ef31dea66758aa28"
DATA = ("logcpm", "weights", "coefficients", "residuals", "adjusted")
CASES = {"fixture": (180,12), "median": (257,16), "fixed": (257,16),
         "pancreas": (25448,9), "airway": (63677,8)}


def require(condition, hint):
    if not condition:
        raise ValueError(hint)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def digest(b):
    return hashlib.sha256(b).hexdigest()


def read(p):
    return json.loads(p.read_text(encoding="utf-8-sig"))


def save(p, obj):
    p.write_text(json.dumps(obj, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def fetch(url, size, expected):
    with urllib.request.urlopen(url, timeout=100) as response:
        b = response.read(size + 1)
    require(len(b) == size and digest(b) == expected, "Source changed. Check " + url)
    return b


def prepare(args):
    base = args.out
    cmd = fetch(SOURCE, 39392, AUTHOR_SHA)
    # Only the inspected calcResiduals function from the exact published command log.
    lines = cmd.decode().splitlines()[58:106]
    require(lines[0].startswith("calcResiduals <- function") and lines[-1].strip() == "}", "Author function")
    (base / "study.R").write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    archive = ROOT / "src/test/resources/org/jlinalg/cli/limma-workflow-originals.zip"
    with zipfile.ZipFile(archive) as z:
        files = json.loads(z.read("FIXTURE.json"))["cases"]["VOOM"]["files"]
        for name, path in [("counts","inputs/matrix"), ("design","inputs/design"),
                           ("logcpm","results/expression.tsv"), ("weights","results/weights.tsv")]:
            h = files[path]["sha256"]
            b = z.read("blobs/" + h)
            require(h == digest(b), "Original limma fixture changed")
            (base / f"existing-{name}.tsv").write_bytes(b)
    p134 = base / "p134-source"
    p134.mkdir()
    helper = ROOT / "tools/literature/viper-activity/contrast_references.py"
    selection = runpy.run_path(str(helper))["project"](p134)
    require(selection == read(DOCS / "viper-activity/CONTRAST-REFERENCES.json")["selection"], "P134 selection")
    air = {
        "source_url": "https://bioconductor.posit.co/packages/3.23/data/experiment/src/contrib/airway_1.32.0.tar.gz",
        "bytes": 24756071,
        "sha256": "829f654fc8075ac9d810574e8a8d4672e69e847c45fa2ce598d1ffbc30c7fe19",
        "members": {
            "airway/data/airway.RData": {
                "bytes": 5651312,
                "sha256": "98d05e82867ae4bed92295eb8863ab6c1aa694876f2b29b455c30a559f801cd0"
            },
            "airway/inst/extdata/sample_table.csv": {
                "bytes": 941,
                "sha256": "741c0110963fc8f4f07304ecc166f0b32f1fa493004d41500b14364c81fc6f71"
            }
        }
    }
    data = fetch(air["source_url"], air["bytes"], air["sha256"])
    with tarfile.open(fileobj=io.BytesIO(data)) as package:
        for path in ("airway/data/airway.RData", "airway/inst/extdata/sample_table.csv"):
            blob = package.extractfile(path).read()
            pin = air["members"][path]
            require(len(blob) == pin["bytes"] and digest(blob) == pin["sha256"], "Check airway archive")
            (base / Path(path).name).write_bytes(blob)
    version = subprocess.check_output([args.rscript, "--vanilla", REF, base], text=True)
    inputs = {p.relative_to(base).as_posix(): sha(p) for p in base.rglob("*") if p.is_file()}
    save(base / "controls.json", dict(reference_sha256=sha(REF), study_function_sha256=sha(base / "study.R"),
                                      author_source_sha256=AUTHOR_SHA, helper_sha256=sha(helper),
                                      original_sha256=sha(archive), r=version.splitlines(), inputs=inputs))
    print(version)


def matrix(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        source = csv.reader(f, delimiter="\t")
        header = next(source)
        values = {}
        for row in source:
            require(len(row) == len(header) and row[0] not in values, f"Row or key error in {path}")
            values[row[0]] = tuple(map(float, row[1:]))
    return header[1:], values


def compare_table(ref, actual, trend=False):
    cols, expected = matrix(ref)
    names, values = matrix(actual)
    require(names == cols and values.keys() == expected.keys(), f"Identifiers differ for {actual}")
    if not trend:
        require(list(values) == list(expected), f"Row order differs for {actual}")
    worst, total = 0.0, 0
    for feature, row in expected.items():
        for a, b in zip(row, values[feature], strict=True):
            error = abs(a - b)
            require(math.isfinite(error) and error <= 1e-8, f"{actual} {feature} differs: {a} vs {b}")
            worst = max(worst, error)
            total += 1
    return {"fields": total, "max_abs_error": worst, "sha256": sha(actual)}


def compare(args):
    base = args.controls
    meta = read(base / "controls.json")
    require(sha(REF) == meta["reference_sha256"] and meta["author_source_sha256"] == AUTHOR_SHA,
            "Rebuild controls using this revision")
    for name, h in meta["inputs"].items():
        require(sha(base / name) == h, f"Check original control {name}")
    result = dict(jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)), reference_sha256=sha(REF),
                  controls_sha256=sha(base / "controls.json"), cases={})
    for label, (nr, nc) in CASES.items():
        d, dest = base / label, args.out / label
        opts = ["--counts", d / "counts.tsv", "--design", d / "design.tsv"]
        if label == "median":
            opts += ["--zero-library", "median"]
        if label == "fixed":
            opts += ["--span", "0.5", "--keep", "group", "--libraries", d / "libraries.tsv"]
        if label == "airway":
            opts += ["--keep", "dextrt"]
        subprocess.run([args.java, "-Xmx2g", "-jar", args.jar, "limma-tools", "voom", *opts, "--out", dest],
                       check=True)
        require(read(dest / "analysis-status.json")["exit_code"] == 0, label + " failed")
        tables = {name: compare_table(d / (name + ".tsv"), dest / (name + ".tsv"), name == "trend")
                  for name in (*DATA, "trend")}
        require(tables["logcpm"]["fields"] == nr * nc, label + " size")
        if label == "median":
            require("median" in (dest / "WARNINGS.md").read_text(encoding="utf-8"), "No empty library warning")
        result["cases"][label] = dict(features=nr, samples=nc, tables=tables,
                                       fields=sum(v["fields"] for v in tables.values()))
        if label == "fixture":
            # The archived edgeR/limma run used TMMwsp. Supply those effective depths separately.
            archive = ROOT / "src/test/resources/org/jlinalg/cli/limma-workflow-originals.zip"
            require(sha(archive) == meta["original_sha256"], "Original archive changed")
            with zipfile.ZipFile(archive) as z:
                files = json.loads(z.read("FIXTURE.json"))["cases"]["VOOM"]["files"]
                h = files["results/normalization.tsv"]["sha256"]
                b = z.read("blobs/" + h)
                require(h == digest(b), "Original normalization changed")
            depths = args.out / "existing-libraries.tsv"
            with depths.open("w", encoding="utf-8", newline="") as f:
                f.write("sample\tlibrary_size\n")
                for row in csv.DictReader(io.StringIO(b.decode()), delimiter="\t"):
                    f.write(row["sample_id"] + "\t" + row["effective_library_size"] + "\n")
            captured = args.out / "captured"
            subprocess.run([args.java, "-Xmx2g", "-jar", args.jar, "limma-tools", "voom", *opts,
                            "--libraries", depths, "--out", captured], check=True)
            require(read(captured / "analysis-status.json")["exit_code"] == 0, "Original depth run failed")
            result["original_capture"] = {k: compare_table(base / f"existing-{k}.tsv", captured / f"{k}.tsv")
                                          for k in ("logcpm", "weights")}
    require(sha(args.jar) == result["jar_sha256"], "Package changed during comparison")
    save(args.out / "comparison.json", result)
    print("All five comparisons and the original capture passed. Inspect comparison.json.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="operation", required=True)
    pre = sub.add_parser("prepare")
    pre.add_argument("--rscript", default="Rscript")
    pre.add_argument("--out", required=True, type=Path)
    run = sub.add_parser("compare")
    run.add_argument("--java", default="java")
    run.add_argument("--jar", type=Path, required=True)
    run.add_argument("--controls", type=Path, required=True)
    run.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        args.out.mkdir(parents=True, exist_ok=False)
        if args.operation == "prepare":
            prepare(args)
        else:
            compare(args)
    except (FileNotFoundError, PermissionError, urllib.error.URLError) as error:
        print(f"SKIP3. {error}. Restore file access, source availability and runtimes. Retry in a new directory.",
              file=sys.stderr)
        sys.exit(3)
    except Exception as error:
        print(f"FAIL2. {error}. Check input pins, package versions and individual comparisons. "
              "Discard partial comparisons and retry in a new directory.", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()
