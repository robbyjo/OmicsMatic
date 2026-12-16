"""Deterministic two-stratum controls for MPH binary GRM and variance estimation."""
import csv
import math
from pathlib import Path
import random
import struct


def fixture(path, n=96, seed=17, bins=2):
    path.mkdir(parents=True)
    rng = random.Random(seed)
    ids = [f"p{i:04d}" for i in range(n)]
    x = [rng.gauss(0, 1) for _ in ids]
    y = [1.5 + 0.3 * c + 0.6 * rng.gauss(0, 1) for c in x]
    strata = [("rare", 40, 0.5, 0.04), ("common", 80, 0.65, 0.4)]
    if bins in (6, 8):
        # Six or eight pre-partitioned kernels, without using any participant genotypes.
        strata = [(f"bin{j+1}", 16, 0.8 / math.sqrt(bins), (0.04, 0.08, 0.20, 0.35)[j//2])
                  for j in range(bins)]
    for name, m, weight, f in strata:
        matrix = [[0.] * n for _ in ids]
        for k in range(m):
            g = [int(rng.random() < f) + int(rng.random() < f) for _ in ids]
            p = sum(g) / (2*n)
            sd = math.sqrt(2*p*(1-p))
            z = [(c-2*p) / sd for c in g]
            effect = weight * rng.gauss(0, 1) / math.sqrt(m)
            for i in range(n):
                y[i] += effect*z[i]
                for j in range(i+1):
                    matrix[i][j] += z[i]*z[j]
        (path / (name+".grm.iid")).write_text("\n".join(ids)+"\n", encoding="ascii")
        with (path / (name+".grm.bin")).open("wb") as stream:
            stream.write(struct.pack("<if", n, m))
            for j in range(n):
                for i in range(j,n):
                    stream.write(struct.pack("<f", matrix[i][j]))
    names = [s[0] for s in strata]
    (path / "grms.tsv").write_text("name\tprefix\n"+"".join(f"{s}\t{s}\n" for s in names),encoding="ascii")
    (path / "grm.txt").write_text("".join(s+"\n" for s in names),encoding="ascii")
    for filename, sep in [("traits.tsv","\t"),("traits.csv",",")]:
        with (path / filename).open("w", newline="", encoding="ascii") as stream:
            writer = csv.writer(stream, delimiter=sep, lineterminator="\n")
            writer.writerow(["id","trait","age"])
            writer.writerows(zip(ids,y,x))

import argparse
import hashlib
import json
import subprocess
import sys


def require(value, message):
    if not value:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def read(path, sep="\t"):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream,delimiter=sep))


def run(cmd, cwd, expected=0):
    p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=480)
    log = p.stdout + p.stderr
    if p.returncode == 3 and expected != 3:
        raise FileNotFoundError(log[-700:])
    require(p.returncode == expected, f"Expected {expected}, got {p.returncode}. {log[-700:]}")
    return log


def analyze(args, d, mode, dest, *extra, status=0):
    cmd = [args.java,"-jar",args.jar,"study-stats",mode,"--input",d/"traits.tsv","--outcome","trait",
           "--adjust","age","--grms",d/"grms.tsv","--out",dest,"--no-config","--no-log",*extra]
    log = run(cmd,d,status)
    result = dest/"results.tsv"
    if status:
        require(not result.exists() and ("FAIL2" if status==2 else "SKIP3") in log, "Failed analysis admitted")
        return []
    require(result.is_file(), "Missing summary output")
    return read(result)


def native(args):
    reference = Path(__file__).with_name("mph_reference.R").resolve()
    report = {}
    for bins,n in [(2,96),(6,168),(8,168)]:
        d = args.out/f"strata{bins}"
        fixture(d,n=n,bins=bins)
        run([args.rscript,"--vanilla",reference,d],d)
        for mode in ["he","greml-ldms"]:
            actual = analyze(args,d,mode,d/mode)
            ref = read(d/(mode+".tsv"))
            require(len(ref)==len(actual)==bins+2, "Unexpected component count")
            error = 0
            for x,y in zip(actual,ref):
                require(x["component"]==y["component"], "Order changed")
                for col in ("variance","fraction","se_variance","se_fraction"):
                    delta = abs(float(x[col])-float(y[col]))
                    require(math.isfinite(delta), "Non-finite estimate")
                    error = max(error,delta)
            require(error < (1e-9 if mode=="he" else 1e-5), f"{bins} {mode} differs by {error}")
            report[f"{bins}-{mode}"] = dict(max_abs_error=error,values=len(actual)*4,
                                            sha256=sha(d/mode/"results.tsv"))
    return dict(reference=sha(reference),comparisons=report)

def original(args):
    report = {}
    for binary in args.binary:
        version = {"66644e449f692a572fba16fd792fcf5bb63d83e11ec949e357a162e1d6ee996b":"0.53.2",
                   "d08e28a026baf6ccda9696a71a53230e656998c897bd073f798b7f51e570a06b":"0.54.0"}.get(sha(binary))
        require(version is not None,"Use an unmodified official x86-64 Linux MPH release")
        d = args.out/version
        fixture(d)
        cmd = [binary,"--reml","--grm_list","grm.txt","--phenotype_file","traits.csv","--trait_names","trait",
               "--covariate_file","traits.csv","--covariate_names","age","--num_random_vectors","5000",
               "--seed","42","--tolerance","0.000001","--num_threads","1"]
        zero = run(cmd+["--num_iterations","1","--heritability","0","--output_file","zero"],d)
        require("Error: --heritability" in zero and not (d/"zero.mq.vc.csv").exists(),
                "The zero-start diagnostic changed")
        direct = run(cmd+["--num_iterations","40","--heritability","0.5","--output_file","direct"],d)
        require("Completed REML/MINQUE." in direct and "not converged" not in direct, "Original fit failed")
        params = ["--binary",binary,"--release",version,"--vectors","5000","--seed","42",
                  "--tolerance","0.000001"]
        actual = analyze(args,d,"mph-original",d/"adapter",*params,"--iterations","40")
        original = read(d/"direct.mq.vc.csv",",")
        require(len(actual)==len(original)==3,"Incomplete original output")
        for row,ref in zip(actual,original):
            require(row["component"]==ref["vc_name"], "Original component name changed")
            for name,key in zip(("variance","se_variance","fraction","se_fraction"),("var","seV","pve","seP")):
                require(float(row[name])==float(ref[key]), f"Original output changed at {name}")
        analyze(args,d,"mph-original",d/"zero-adapter",*params,"--start","0",status=2)
        analyze(args,d,"mph-original",d/"nonconverged",*params,"--iterations","1",status=2)
        analyze(args,d,"mph-original",d/"unavailable","--binary",d/"missing","--release",version,status=3)
        report[version] = dict(binary=sha(binary),zero_start_returned_success_with_error=True,
                               exact_values=12,diagnostics={"SKIP3":1,"FAIL2":2},reference=sha(d/"direct.mq.vc.csv"),
                               summary=sha(d/"adapter/results.tsv"))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--java",default="java")
    parser.add_argument("--rscript",default="Rscript")
    parser.add_argument("--binary",type=Path,action="append",
                        help="Compare an official Linux release instead of running the native R controls")
    args = parser.parse_args()
    try:
        args.jar = args.jar.resolve(strict=True)
        args.out = args.out.resolve()
        args.out.mkdir(parents=True,exist_ok=False)
        if args.binary:
            args.binary = [path.resolve(strict=True) for path in args.binary]
        checks = original(args) if args.binary else native(args)
        print(json.dumps(dict(jar_sha256=sha(args.jar),checker=sha(Path(__file__)),checks=checks),indent=2))
    except FileNotFoundError as exc:
        print("SKIP3. Supply the JAR and install the required Java, R or MPH runtime.",exc,file=sys.stderr)
        sys.exit(3)
    except (OSError,ValueError,KeyError,ArithmeticError,subprocess.SubprocessError) as exc:
        print("FAIL2. Check the inputs and versions and retry in a new directory.",exc,file=sys.stderr)
        sys.exit(2)
