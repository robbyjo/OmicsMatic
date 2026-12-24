#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Generate a synthetic two-cohort reference with the original REMETA 0.9.0 Linux release."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
from fixture import BINS, COHORTS, GENES, HEADER, MASKS, N, RHOS, TRAIT, prepare, text

ASSET = "https://github.com/rgcgithub/remeta/releases/download/v0.9.0/remeta_v0.9.0_x86_64_ubuntu22"
SHA256 = "6cb2b0155fecee89a007890d66e3eb33e251b0600e879f961fc9cc97c24d88b7"
BURDEN = "REMETA-BURDEN-META"
SKATO = "REMETA-SKATO-ACAT-META"
SKAT = "REMETA-SKAT-META"
ACATV = "REMETA-ACATV-META"


def check(condition, detail):
    if not condition:
        raise ValueError(detail)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def inspect_htp(path):
    with gzip.open(path, "rt", encoding="ascii", newline="") as stream:
        table = csv.DictReader(stream, delimiter="\t")
        check(table.fieldnames == HEADER, (path.name, "HTPv4 columns", table.fieldnames))
        rows = list(table)
    keys = set()
    for row in rows:
        key = row["Name"], row["Model"]
        check(key not in keys and None not in row and None not in row.values(), ("repeated or malformed", key))
        keys.add(key)
        check(row["Trait"] == TRAIT and row["Chr"] == "1" and row["Ref"] == "ref", key)
        check(0 < float(row["Pval"]) <= 1, ("invalid p-value", key))
        info = dict(v.split("=", 1) for v in row["Info"].split(";") if "=" in v)
        check("LOG10P" in info and math.isfinite(float(info["LOG10P"])), ("missing LOG10P", key))
    return keys


def run(executable, root):
    check(sha(executable) == SHA256, "Supply the official REMETA v0.9.0 Ubuntu 22 release from " + ASSET)
    root.mkdir(parents=True, exist_ok=False)
    inputs = prepare(root)
    env = dict(os.environ, LC_ALL="C", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1", TMPDIR=str(root))
    commands = []
    warnings = []

    def execute(label, *args):
        commands.append(list(args))
        proc = subprocess.run([str(executable), *args], cwd=root, env=env, timeout=90,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        text(root / (label + ".txt"), proc.stdout.splitlines())
        check(proc.returncode == 0, (label, proc.returncode, proc.stdout[-1200:]))
        for line in proc.stdout.splitlines():
            if "WARNING" in line.upper() or "ERROR" in line.upper():
                warnings.append(line)
                print(line, file=sys.stderr)
        return proc.stdout.strip()

    version = execute("version", "--version")
    check("0.9.0" in version, ("wrong REMETA version", version))
    execute("index", "index-anno", "--file", "annotation.gz")
    for cohort in COHORTS:
        execute("deflate-" + cohort, "ld-deflate", "--ld-file", cohort + ".ld.txt",
                "--sample-size", str(N), "--sparsity-threshold", "0", "--out", cohort)
        for suffix in (".rg.ld", ".rg.ld.idx.gz"):
            check((root / (cohort + suffix)).stat().st_size > 0, "missing LD output " + cohort + suffix)
    execute("analysis", "gene", "--htp", *[c + ".htp.gz" for c in COHORTS], "--cohorts", *COHORTS,
            "--ld-prefixes", *COHORTS, "--anno-file", "annotation.gz", "--set-list", "sets",
            "--mask-def", "masks", "--trait-name", TRAIT, "--trait-type", "qt", "--threads", "1",
            "--af-strategy", "overall", "--burden-singleton-def", "across",
            "--burden-weight-strategy", "uniform", "--burden-aaf-bins", *BINS,
            "--skato-max-aaf", BINS[-1], "--skato-rho-values", *RHOS, "--skato-min-aac", "1",
            "--skato-weight-strategy", "beta", "--acatv-max-aaf", BINS[-1],
            "--acatv-min-aac", "5", "--acatv-weight-strategy", "beta",
            "--write-mask-snplist", "--out", "original")
    gene = root / "original.gene.remeta.gz"
    check(gene.is_file(), ("missing gene result", sorted(p.name for p in root.glob("original*"))))
    expected = set()
    for name in GENES:
        for mask in MASKS:
            prefix = f"{name}.{mask}."
            expected.update((prefix + b, BURDEN) for b in ("singleton", *BINS))
            expected.update((prefix + BINS[-1], m) for m in (SKATO, SKAT, ACATV))
    observed = inspect_htp(gene)
    check(observed == expected, ("unexpected gene keys", sorted(observed ^ expected)))
    execute("omnibus", "merge", "--htp", gene.name, "--genep-def", "groups", "--out", "original")
    merge = root / "original.merge.remeta.gz"
    combined = inspect_htp(merge)
    additions = {(g, m + "_ALL") for g in GENES for m in (BURDEN, SKATO, ACATV, "GENE_P")}
    check(combined == expected | additions, ("unexpected merge keys", sorted(combined ^ (expected | additions))))

    for path, name in [(gene, "gene.tsv"), (merge, "merge.tsv")]:
        with gzip.open(path, "rb") as inp, (root / name).open("xb") as out:
            out.write(inp.read())
    outputs = ("scores.tsv", "ld.tsv", "sets", "groups", "masks", "gene.tsv", "merge.tsv",
               "A.htp.gz", "B.htp.gz", "A.ld.txt", "B.ld.txt", "annotation.gz")
    report = dict(executable_sha256=SHA256, source=ASSET, version=version, inputs=inputs, commands=commands,
                  gene_rows=len(observed), merged_rows=len(combined), aggregate_rows=len(additions),
                  gene_p=len(GENES), warnings=warnings, hashes={k: sha(root / k) for k in outputs})
    text(root / "original.json", [json.dumps(report, sort_keys=True, indent=2)])
    print("Validated", len(observed), "original mask tests and", len(additions), "aggregate rows")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--remeta", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if not args.remeta.is_file() or not os.access(args.remeta, os.X_OK):
        print("SKIP3. Supply an executable REMETA v0.9.0 Ubuntu 22 release.", file=sys.stderr)
        return 3
    try:
        run(args.remeta.resolve(), args.out.resolve())
    except (OSError, ValueError, KeyError, subprocess.SubprocessError, csv.Error) as error:
        print("FAIL2. Inspect the command logs and inputs. Retry in a new output directory.", error, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
