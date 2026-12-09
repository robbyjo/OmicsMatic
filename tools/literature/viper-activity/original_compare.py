"""Compare packaged commands with direct viper 1.6.1 B-cell analyses."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_table(path):
    with path.open() as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader)
        rows = {}
        for key, *values in reader:
            if key in rows or len(values) != len(header) - 1:
                raise ValueError(f"Invalid result table: {path}")
            rows[key] = values
    return header, rows


def compare(expected, actual):
    h1, target = read_table(expected)
    h2, got = read_table(actual)
    if h1 != h2 or target.keys() != got.keys():
        raise ValueError(f"Output identifiers differ: {expected.name}, {actual.name}")
    worst = 0.0
    beyond = cells = undefined = undefined_disagree = 0
    special = {"NA", "NaN", "Inf", "-Inf", "Infinity", "-Infinity"}
    for gene, row in target.items():
        for left, right in zip(row, got[gene]):
            cells += 1
            if left in special or right in special:
                undefined += 1
                undefined_disagree += left.replace("Infinity", "Inf") != right.replace("Infinity", "Inf")
                continue
            a, b = float(left), float(right)
            if not (math.isfinite(a) and math.isfinite(b)):
                raise ValueError("Invalid nonfinite encoding")
            err = abs(a-b)
            worst = max(worst, err)
            beyond += err > 1e-8 * max(1, abs(a))
    return dict(rows=len(target), numeric_cells=cells, nonfinite_cells=undefined,
                nonfinite_label_differences=undefined_disagree, outside_tolerance=beyond, max_absolute_error=worst,
                expected_sha256=sha(expected), actual_sha256=sha(actual),
                status="PASS" if beyond + undefined_disagree == 0 else "DISCREPANCY")


def cases(data):
    yield "ttest", "ttest", ["--groups", data/"groups.tsv", "--group1", "CB", "--group2", "CC"], {
        "signature.tsv":"ttest-signature.tsv"}
    for net in ("full", "small"):
        path = data/("regulon.tsv" if net == "full" else "small-regulon.tsv")
        yield net+"-area", "area", ["--regulon", path, "--minsize", "20"], {
            "activity.tsv":net+"-area-nes.tsv", "enrichment.tsv":net+"-area-es.tsv"}
    for label in ("none","scale","rank","mad","ttest","adaptive"):
        adaptive = label == "adaptive"
        flags = ["--regulon", data/"small-regulon.tsv", "--method", "none" if adaptive else label, "--minsize", "25",
                 "--adaptive-size", str(adaptive).lower(), "--eset-filter", str(not adaptive).lower()]
        yield label+"-viper", "viper", flags, {"activity.tsv":label+"-viper.tsv"}


def run(args):
    args.work.mkdir()
    env = dict(os.environ, R_LIBS_USER=str(args.library), OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    report = dict(engine=args.engine, r_release="1.6.1", package_sha256=sha(args.jar),
                  profiles={}, status="PASS")
    for name, op, flags, tables in cases(args.data):
        dest = args.work/name
        cmd = [args.java,"-Xmx2g","-jar",args.jar,"viper-activity",
               op+"-original" if args.engine=="original" else op,
               "--expression",args.data/"expression.tsv",*flags,"--out",dest]
        if args.engine=="original":
            cmd += ["--library",args.library,"--release","1.6.1"]
        log = args.work/(name+".log")
        with log.open("xb") as stream:
            ret = subprocess.run([str(s) for s in cmd],stdout=stream,stderr=subprocess.STDOUT,env=env,timeout=1200)
        if ret.returncode:
            raise RuntimeError(f"{name} exited {ret.returncode}. Inspect {log}")
        results = {key:compare(args.data/value,dest/key) for key,value in tables.items()}
        if any(r["status"] != "PASS" for r in results.values()):
            report["status"] = "DISCREPANCY"
        report["profiles"][name] = results
        print(name, results[next(iter(results))]["numeric_cells"], flush=True)
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--engine", choices=["original","native"], default="original")
    p.add_argument("--java", default="java")
    for key in ("data","library","work","out","jar"):
        p.add_argument("--"+key,type=lambda s:Path(s).resolve(),required=True)
    a = p.parse_args()
    result = run(a)
    with a.out.open("x") as stream:
        json.dump(result,stream,indent=2,allow_nan=False)
        stream.write("\n")
