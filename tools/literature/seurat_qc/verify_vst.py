# SPDX-License-Identifier: GPL-3.0-or-later
"""Reconstruct two R053 QC scenarios and compare variable and integration features."""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import urllib.request

sys.dont_write_bytecode = True
from verify_qc import records, sha, qc_java, SOURCES as QC_FILES

BASE = "https://raw.githubusercontent.com/satijalab/seurat/v5.1.0/"
SOURCES = {
    "GSE260657_RAW.tar": QC_FILES["GSE260657_RAW.tar"],
    "preprocessing5.R": (BASE + "R/preprocessing5.R",
                         "bea1d204ab3fb59b61d0b6d7bd2cd0b408c0d1aac158cfafe7594bfa8956d6e2"),
    "integration.R": (BASE + "R/integration.R",
                      "943bccfb76353daaaa9269c63904f197f4fcec514c7eb1418f448ee7e5b43f0d"),
}
REFERENCE = Path(__file__).resolve().with_name("vst_reference.R")
FIELDS = ("mean", "variance", "variance_expected", "variance_standardized")
POLICIES = ("include", "exclude")
ENGINES = ("native", "rtrend")


def prepare(src, geo, download):
    src.mkdir(parents=True, exist_ok=True)
    for name, (url, expected) in SOURCES.items():
        p = src / name
        if download and not p.exists():
            with urllib.request.urlopen(url, timeout=180) as result, p.open("xb") as out:
                shutil.copyfileobj(result, out)
        if not p.is_file():
            raise FileNotFoundError(p)
        if sha(p) != expected:
            raise ValueError(f"Unexpected SHA-256 for {p}. Restore the original file")
    geo.mkdir()
    with tarfile.open(src / "GSE260657_RAW.tar", "r:") as archive:
        for i in range(1, 16):
            name = f"GSM{8121893+i}_athero_human_{i}.txt.gz"
            item = archive.getmember(name)
            if not item.isfile():
                raise ValueError(name)
            with archive.extractfile(item) as inp, (geo / name).open("xb") as out:
                shutil.copyfileobj(inp, out)


def ordered(rows):
    ranks = sorted((int(r["rank"]), r["feature"]) for r in rows if r["rank"] != "NA")
    ids = [gene for rank, gene in ranks]
    if len(set(ids)) != 2000 or [rank for rank, gene in ranks] != list(range(1, 2001)):
        raise ValueError("Incomplete or duplicated selected ranks")
    return ids


def movement(expected, actual):
    common = set(expected).intersection(actual)
    return dict(shared=len(common), replacements=len(expected) - len(common),
                changed_positions=sum(x != y for x, y in zip(expected, actual, strict=True)),
                selected_ercc=sum(g.startswith("ERCC-") for g in actual))


def compare_sample(oracle, sample, exact):
    ref = records(oracle)
    obs = records(sample / "statistics.tsv")
    if [r["feature"] for r in obs] != [r["feature"] for r in ref]:
        raise ValueError(f"Different measured features or order in {sample}")
    native = ordered(obs)
    if native != ordered(records(sample / "features.tsv")):
        raise ValueError("Selected feature order differs from the statistics")
    errors = dict.fromkeys(FIELDS, 0.)
    for a, b in zip(ref, obs, strict=True):
        for k in FIELDS:
            x, y = float(a[k]), float(b[k])
            e = abs(x-y) / max(1., abs(x))
            if not math.isfinite(e) or ((exact or k in FIELDS[:2]) and e != 0):
                raise ValueError(f"{sample.name} {k} differs for {a['feature']} by {e}")
            errors[k] = max(errors[k], e)
    change = movement(ordered(ref), native)
    if exact and change["changed_positions"]:
        raise ValueError("R trend ranks differ from Seurat")
    return dict(features=len(ref), max_scaled_error=errors, **change)


def compare(qc, oracle, actual, exact):
    expected = [r["dataset"] for r in records(qc / "retained.tsv")]
    layers = records(actual / "sample-summary.tsv")
    if len(expected) != 15 or [r["dataset"] for r in layers] != expected:
        raise ValueError("Incomplete sample list")
    counts = {r["dataset"]: int(r["retained"]) for r in records(qc / "sample-qc.tsv")}
    if any(int(r["cells"]) != counts[r["dataset"]] for r in layers):
        raise ValueError("Cell count differs from the QC export")
    sample = {}
    for name in expected:
        sample[name] = compare_sample(oracle / (name + ".tsv"), actual / "samples" / name, exact)
    for f in ("features.tsv", "candidates.tsv"):
        if sha(actual / f) != sha(actual / "replay" / f):
            raise ValueError(f"Replayed panel differs in {f}")
    joint = movement(ordered(records(oracle / "features.tsv")), ordered(records(actual / "features.tsv")))
    if exact and joint["changed_positions"]:
        raise ValueError("R trend integration ranks differ from Seurat")
    return dict(cells=sum(counts.values()), evaluated=sum(r["features"] for r in sample.values()),
                replacements=sum(r["replacements"] for r in sample.values()),
                changed_positions=sum(r["changed_positions"] for r in sample.values()),
                max_scaled_error={k: max(r["max_scaled_error"][k] for r in sample.values()) for k in FIELDS},
                panel=joint, samples=sample)


def summarize(folder, prefix):
    summary = {}
    for policy in POLICIES:
        for engine in ENGINES:
            label = policy + "-" + engine
            summary[label] = compare(folder / "qc" / policy, folder / ("oracle-" + policy),
                                     folder / (prefix + label), engine == "rtrend")
    for engine in ENGINES:
        panels = [ordered(records(folder / (prefix + policy + "-" + engine) / "features.tsv"))
                  for policy in POLICIES]
        summary["exclude_vs_include_" + engine] = movement(*panels)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--sources", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    opt = parser.parse_args()
    if not opt.jar.is_file():
        raise FileNotFoundError(opt.jar)
    java = Path(shutil.which(opt.java) or opt.java).resolve()
    r = Path(shutil.which(opt.rscript) or opt.rscript).resolve()
    if not java.is_file() or not r.is_file():
        raise FileNotFoundError("Both Java and Rscript are required for this comparison")
    root = opt.out.resolve()
    root.mkdir(parents=True)
    src = opt.sources.resolve()
    jar = opt.jar.resolve()
    os.environ.update(LC_ALL="C", LANG="C", OPENBLAS_NUM_THREADS="1")
    prepare(src, root / "geo", opt.download)
    qc_java(java, jar, root / "geo", root / "qc")
    for policy in POLICIES:
        retained = root / "qc" / policy / "retained.tsv"
        subprocess.run([r, "--vanilla", REFERENCE, src / "preprocessing5.R", src / "integration.R",
                        retained, root / ("oracle-" + policy), "2000", "2000"], check=True, timeout=1800)
        for engine in ENGINES:
            dest = root / (policy + "-" + engine)
            cli = [java, "-Xmx1600m", "-jar", jar, "seurat-groups"]
            extra = ["--rscript", r] if engine == "rtrend" else []
            subprocess.run([*cli, "vst-batch", "--datasets", retained, "--seurat-version", "5.1.0",
                            "--out", dest, "--no-config", "--no-log", *extra], check=True, timeout=1800)
            subprocess.run([*cli, "integration-features", "--datasets", dest / "rankings.tsv",
                            "--out", dest / "replay", "--no-config", "--no-log"], check=True, timeout=600)
    results = summarize(root, "")
    with (root / "comparison.json").open("x", encoding="utf8") as out:
        json.dump(results, out, indent=2, allow_nan=False)
    print("Check comparison.json for numerical and rank differences with the native trend.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, subprocess.SubprocessError, tarfile.TarError) as ex:
        if isinstance(ex, FileNotFoundError) or getattr(ex, "returncode", None) == 3:
            print("SKIP3. Restore inputs and install Java, Rscript and Matrix where permitted.",
                  ex, file=sys.stderr)
            sys.exit(3)
        print("FAIL2. Check source hashes, counts and R diagnostics. Retry in a fresh directory.",
              ex, file=sys.stderr)
        sys.exit(2)
