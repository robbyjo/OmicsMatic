#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Replay dosage regressions against PLINK 2 with an independently selected cohort."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import tempfile

N = 150
USED = 148
IDS = ["separated", "below_info", "at_info", "below_mac", "at_mac", "constant",
       "partial", "flipped"] + [f"v{i}" for i in range(12)]
P107_EXCLUDED = {"below_info", "below_mac", "constant"}


def require(test, message):
    if not test:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def run(cmd, folder):
    result = subprocess.run(cmd, cwd=folder, capture_output=True, timeout=300)
    if result.returncode:
        raise RuntimeError(f"{cmd[0]} exited {result.returncode}\n"
                           f"{result.stdout[-800:]!r}\n{result.stderr[-1200:]!r}")


def iid(i):
    return f"S{i:03d}"


def covariates(i):
    return 22+(17*i % 47), (i//2) % 2


def phenotype(i, binary):
    if binary:
        return i % 2
    age, sex = covariates(i)
    return (2*age - 5*sex + 3*(i % 2) + (i*i+7*i) % 31) / 16.0


def make_vcf(path):
    rng = random.Random(10701)
    with path.open("w", encoding="ascii", newline="\n") as f:
        f.write('##fileformat=VCFv4.2\n##contig=<ID=1,length=1000000>\n'
                '##INFO=<ID=R2,Number=1,Type=Float,Description="Imputation quality">\n'
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                '##FORMAT=<ID=DS,Number=1,Type=Float,Description="Alternate dosage">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                + "\t".join(map(iid, range(N))) + "\n")
        for j, key in enumerate(IDS):
            r2 = {"below_info": "0.2999", "at_info": "0.3"}.get(key, "0.91")
            calls = []
            for i in range(N):
                if key == "separated":
                    value = i % 2
                elif key == "below_mac":
                    value = 0.5 if i == 1 else 0
                elif key == "at_mac":
                    value = int(i == 3)
                elif key == "constant":
                    value = 0
                elif key == "partial" and i in (3, 8, 92):
                    calls.append("./.:.")
                    continue
                else:
                    # A small perturbation on an exact binary grid separates dosage from GT.
                    g = int(rng.random() < .29) + int(rng.random() < .29)
                    value = g + (1 if g < 2 else -1)*rng.randint(1, 6)/64
                    if key == "flipped":
                        value = 2-value
                gt = ("0/0", "0/1", "1/1")[int(value+.5)]
                calls.append(f"{gt}:{value}")
            f.write(f"1\t{1000+j*10}\t{key}\tA\tG\t.\tPASS\tR2={r2}\tGT:DS\t"
                    + "\t".join(calls) + "\n")


def tables(folder, binary):
    # Reverse the user input and withhold the last subject. The preceding subject lacks age.
    with (folder/"cohort.tsv").open("w", encoding="ascii", newline="\n") as f:
        f.write("#FID\tIID\tTRAIT\tage\tsex\n")
        for i in reversed(range(N-1)):
            age, sex = covariates(i)
            f.write(f"0\t{iid(i)}\t{phenotype(i, binary)}\t{'NA' if i == USED else age}\t{sex}\n")
    # Build the control inputs directly in genotype order, independent of Java's joined files.
    with (folder/"external.keep").open("w", encoding="ascii", newline="\n") as keep, \
         (folder/"external.pheno").open("w", encoding="ascii", newline="\n") as pheno, \
         (folder/"external.covar").open("w", encoding="ascii", newline="\n") as cov:
        keep.write("#FID\tIID\n")
        pheno.write("#FID\tIID\tTRAIT\n")
        cov.write("#FID\tIID\tC1\tC2\n")
        for i in range(USED):
            pair = "0\t" + iid(i)
            age, sex = covariates(i)
            keep.write(pair + "\n")
            pheno.write(f"{pair}\t{phenotype(i, binary) + int(binary)}\n")
            cov.write(f"{pair}\t{age}\t{sex}\n")


def read_tsv(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def compare(folder, binary):
    out = folder/"java"
    suffix = ".TRAIT.glm." + ("logistic.hybrid" if binary else "linear")
    original = folder/("direct"+suffix)
    wrapped = out/("result"+suffix)
    require(original.read_bytes() == wrapped.read_bytes(), "Raw PLINK 2 reports differ")
    raw = read_tsv(original)
    norm = read_tsv(out/"results.tsv")
    variants = [key for key in IDS if not binary or key not in P107_EXCLUDED]
    require([r["ID"] for r in raw] == variants, f"Unexpected PLINK variant selection: {[r['ID'] for r in raw]}")
    require([r["ID"] for r in norm] == variants, "Unexpected normalized variant order")
    require(list(norm[0]) == "ID REF ALT A1 A1_FREQ OBS_CT BETA SE P FIRTH STATUS".split(),
            "Unexpected normalized columns")
    ledger = read_tsv(out/"sample-ledger.tsv")
    require([r["IID"] for r in ledger] == list(map(iid, range(N))), "Changed sample ledger order")
    require([r["status"] for r in ledger] == ["INCLUDED"]*USED + ["MISSING_COVARIATE", "NOT_IN_COHORT"],
            "Wrong complete-case selection")
    require((out/"WARNINGS.md").is_file(), "Cohort exclusions need a warning")
    failures, fallback = {}, []
    max_error = 0.
    for a, b in zip(raw, norm):
        key = a["ID"]
        require(a["TEST"] == "ADD", "Unexpected covariate or nonadditive result")
        for k in ["REF", "ALT", "A1", "OBS_CT"]:
            require(a[k] == b[k], f"{key}: changed {k}")
        code = a["ERRCODE"]
        if code != ".":
            failures[key] = code
            require(b["STATUS"] == code, f"{key}: missing error status {code}")
            require(all(b[k] == "NA" for k in ("BETA", "SE", "P")), f"{key}: provisional effect retained")
            continue
        require(b["STATUS"] == "PASS", f"{key}: expected a successful row")
        require(int(b["OBS_CT"]) == USED-(3 if key == "partial" else 0), f"{key}: wrong count")
        if binary:
            require(a["FIRTH?"] == b["FIRTH"], f"{key}: changed Firth indicator")
            if b["FIRTH"] == "Y":
                fallback.append(key)
        else:
            require(b["FIRTH"] != "Y", "Unexpected Firth flag for linear fit")
        reference = dict(BETA=math.log(float(a["OR"])) if binary else float(a["BETA"]),
                         SE=float(a["LOG(OR)_SE"] if binary else a["SE"]),
                         P=float(a["P"]), A1_FREQ=float(a["A1_FREQ"]))
        for k, expected in reference.items():
            actual = float(b[k])
            require(math.isclose(actual, expected, rel_tol=2e-14, abs_tol=1e-15), f"{key}: wrong {k}")
            max_error = max(max_error, abs(actual-expected))
    if binary:
        require("at_mac" in fallback and len(fallback) < len(raw)-len(failures), "Need both Firth and ordinary fits")
        # The pinned executable prints an OR even for this unfinished fit. It must stay masked.
        separated = next(row for row in raw if row["ID"] == "separated")
        require(failures.get("separated") == "UNFINISHED" and separated["FIRTH?"] == "Y"
                and math.isfinite(float(separated["OR"])), "Expected provisional OR from failed fallback")
        require(next(row for row in norm if row["ID"] == "separated")["FIRTH"] == "Y",
                "Failed Firth attempt was lost")
    else:
        require("constant" in failures, "Monomorphic control should be unreportable")
    require(failures == ({"separated": "UNFINISHED"} if binary else {"constant": "CONST_OMITTED_ALLELE"}),
            f"Unexpected missing estimates {failures}")
    require(not set(failures).intersection(("partial", "flipped", "at_info")),
            "Key dosage controls were unreportable")
    return dict(rows=len(raw), passed=len(raw)-len(failures), failures=failures, firth=fallback,
                excluded=sorted(set(IDS)-set(variants)), used=USED, raw_identical=True,
                raw_sha256=sha(original), max_abs_error=max_error)


def check(work, command, plink, binary):
    model = "firth-fallback" if binary else "linear"
    folder = work/model
    folder.mkdir()
    tables(folder, binary)
    src = work/"src"
    flags = (["--pfile", src, "--profile", "p107"] if binary
             else ["--vcf", work/"panel.vcf", "--dosage", "DS"])
    run([*command, *flags, "--cohort", folder/"cohort.tsv", "--model", model,
         "--binary-coding", "0/1" if binary else "none", "--covariates", "age,sex",
         "--out", folder/"java", "--no-log", "--no-config"], folder)
    glm = ["--glm", "hide-covar", "pheno-ids"]
    if binary:
        glm += ["firth-fallback", "cols=+a1freq,+a1freqcc,+a1count,+totallele,+a1countcc,+totallelecc",
                "--exclude-if-info", "R2 < 0.3", "--mac", "1"]
    else:
        glm += ["cols=chrom,pos,ref,alt,a1freq,test,nobs,orbeta,se,tz,p,err"]
    run([plink, "--pfile", src, "--threads", "1", "--no-psam-pheno", "--no-categorical",
         "--no-input-missing-phenotype", "--keep", "external.keep", "--pheno", "external.pheno",
         "--pheno-name", "TRAIT", "--covar", "external.covar", "--covar-name", "C1,C2",
         *glm, "--out", "direct"], folder)
    return compare(folder, binary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "home", "repo", "report"):
        parser.add_argument("--"+key, required=True, type=Path)
    a = parser.parse_args()
    require(not a.report.exists(), "Choose a new report path")
    java, jar, home, repo = (p.resolve(strict=True) for p in (a.java, a.jar, a.home, a.repo))
    plink = home/"plink2/plink2.exe"
    lock = json.loads((repo/"tools/literature/plink-runtime-lock.json").read_text(encoding="utf8"))
    phash = lock["archives"]["plink2"]["members"]["plink2.exe"]
    require(sha(plink) == phash, "Unexpected PLINK 2 executable")
    jhash = sha(jar)
    command = [java, "-jar", jar, "plink-tools", "--task", "dosage", "--operation", "glm", "--home", home]
    with tempfile.TemporaryDirectory(prefix="dosage GLM ") as tmp:
        work = Path(tmp)
        make_vcf(work/"panel.vcf")
        fixture_hash = sha(work/"panel.vcf")
        run([plink, "--vcf", "panel.vcf", "dosage=DS", "--make-pgen", "--autosome", "--threads", "1",
             "--out", "src"], work)
        cases = {"p107": check(work, command, plink, True), "linear": check(work, command, plink, False)}
    require(sha(jar) == jhash and sha(plink) == phash, "Runtime changed")
    report = dict(status="PASS", jar_sha256=jhash, plink_sha256=phash, fixture="synthetic",
                  plink_version=lock["engines"]["plink2"]["version_stdout"], cases=cases,
                  vcf_sha256=fixture_hash, samples=N, variants=len(IDS), used=USED,
                  rows=sum(c["rows"] for c in cases.values()))
    with a.report.open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, sort_keys=True, indent=2, allow_nan=False)
        f.write("\n")
    print("PASS", report["rows"], cases["p107"]["firth"], cases["linear"]["failures"])


if __name__ == "__main__":
    main()
