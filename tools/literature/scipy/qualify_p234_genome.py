"""Run the packaged command for each P234 chromosome and compare the entire ordered upper triangle."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np


def sha(path):
    with path.open("rb") as stream:
        h = hashlib.sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
        return h.hexdigest()


def match(path, source, sample_count):
    with np.load(source, allow_pickle=False) as original:
        genes = original["genes"].astype(str).tolist()
        rho, pvalue = original["rho"], original["pvalue"]
    count = len(genes) * (len(genes)-1) // 2
    if rho.shape != (count,) or pvalue.shape != (count,):
        raise ValueError("Incorrect original upper-triangle dimensions")
    maximum = dict(statistic=0.0, probability=0.0, relative_probability_above_1e_300=0.0)
    cursor = 0
    with path.open(encoding="utf8", newline="") as f:
        rows = csv.reader(f, delimiter="\t")
        if next(rows) != ["feature_a","feature_b","n","statistic","pvalue"]:
            raise ValueError("Invalid native table header")
        for i, first in enumerate(genes[:-1]):
            size = len(genes)-i-1
            rs, ps = np.empty(size), np.empty(size)
            for j, second in enumerate(genes[i+1:]):
                row = next(rows)
                if (row[0], row[1], row[2]) != (first, second, str(sample_count)):
                    raise ValueError("Native gene order or sample count differs at " + first + "/" + second)
                rs[j], ps[j] = float(row[3]), float(row[4])
            rr, pp = rho[cursor:cursor+size], pvalue[cursor:cursor+size]
            if not (np.all(np.isfinite(rr)) and np.all(np.isfinite(pp)) and np.all(np.isfinite(rs)) and np.all(np.isfinite(ps))):
                raise ValueError("Nonfinite source or native value in " + first)
            dr, dp = np.abs(rs-rr), np.abs(ps-pp)
            ordinary = pp >= 1e-300
            rel = dp[ordinary]/pp[ordinary]
            if np.any(dr > 2e-12) or np.any(rel > 2e-8) or np.any(dp[~ordinary] > 1e-307):
                raise ValueError("Original and native values differ for pairs beginning at " + first)
            maximum["statistic"] = max(maximum["statistic"], float(np.max(dr)))
            maximum["probability"] = max(maximum["probability"], float(np.max(dp)))
            maximum["relative_probability_above_1e_300"] = max(maximum["relative_probability_above_1e_300"], float(np.max(rel, initial=0)))
            cursor += size
        if next(rows, None) is not None or cursor != count:
            raise ValueError("Native upper triangle length mismatch")
    return dict(genes=len(genes), pairs=count, maximum_error=maximum, native_sha256=sha(path),
                original_sha256=sha(source))


def run(args):
    records = []
    saved=json.loads((args.study/"ready.json").read_bytes())
    if saved["samples"] != args.samples or len(saved["panels"]) != 22:
        raise ValueError("Require the complete 22-chromosome, sample-matched original study")
    by_name={r["chromosome"]:r for r in saved["panels"]}
    args.out.mkdir(exist_ok=False)
    for c in range(1,23):
        name = "chr"+str(c)
        base = args.study / name
        matrix, original = base / "matrix.tsv.gz", base / "original-all-pairs.npz"
        expected=by_name[name]
        if sha(matrix) != expected["matrix_sha256"] or sha(original) != expected["original_sha256"]:
            raise ValueError("Frozen source input or oracle differs on " + name)
        out = args.out / name
        with (args.out/(name+".log")).open("x") as log:
            subprocess.run(["java","-Xmx2g","-XX:ActiveProcessorCount=2","-jar",str(args.jar),
                            "scipy-stats","correlate","--method","spearman","--reference-version","1.10.1",
                            "--matrix",str(matrix),"--out",str(out),"--no-config","--no-log"],
                           stdout=log,stderr=subprocess.STDOUT,check=True)
        result=match(out/"correlations.tsv", original, args.samples)
        result.update(chromosome=name, matrix_sha256=sha(matrix))
        if (result["genes"], result["pairs"]) != (expected["genes"],expected["all_pairs"]):
            raise ValueError("Original gene or pair count mismatch on " + name)
        records.append(result)
        print(name, result["genes"], result["pairs"], result["maximum_error"], flush=True)
    maxima = {k:max(r["maximum_error"][k] for r in records) for k in records[0]["maximum_error"]}
    return dict(status="PASS",reference_version="1.10.1",method="spearman",alternative="two-sided",
                samples=args.samples, chromosomes=len(records), genes=sum(r["genes"] for r in records),
                distinct_pairs=sum(r["pairs"] for r in records), maximum_error=maxima, panels=records,
                jar_sha256=sha(args.jar), source_ready_sha256=sha(args.study/"ready.json"))


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study",type=Path,required=True)
    parser.add_argument("--jar",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--samples",type=int,required=True)
    args=parser.parse_args()
    result=run(args)
    with (args.out/"comparison.json").open("x") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
