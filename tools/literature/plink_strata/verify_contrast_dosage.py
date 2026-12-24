#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare overlapping binary dosage contrasts with three independent PLINK 2 fits."""
import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile

CONTRASTS = ("before11", "after10", "before9")
PCS = tuple(f"pc{i}" for i in range(1, 11))
SAMPLES = 360
MARKERS = ("common", "major_alt", "partial", "partial2", "continuous", "constant")
RAW = "result.TRAIT.glm.logistic"
COLUMNS = "stratum ID REF ALT A1 A1_FREQ OBS_CT BETA SE P FIRTH STATUS"


def require(test, message):
    if not test:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write_table(path, fields, rows):
    with path.open("x", newline="", encoding="ascii") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def read_table(path, fields=None):
    with path.open(encoding="utf8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if fields is not None:
            require(reader.fieldnames == fields.split(), f"Unexpected header in {path.name}")
        rows = list(reader)
        require(rows and all(None not in r and None not in r.values() for r in rows),
                f"Empty or malformed {path.name}")
        return rows


def run(args, work):
    proc = subprocess.run(args, cwd=work, capture_output=True, text=True,
                          errors="replace", timeout=300)
    if proc.returncode:
        raise RuntimeError(f"{args[0]} exited {proc.returncode}\n"
                           f"{proc.stdout[-900:]}\n{proc.stderr[-1200:]}")


def fixture(work):
    # Synthetic integer ages. The study did not release its iPSYCH membership lists.
    # Include controls shared by all contrasts and others shared by just two.
    groups = ("000", "000", "00.", ".00", "0.0", ".0.")
    rng = random.Random(39001)
    people = {}
    for i in range(SAMPLES):
        age = (7, 8, 9, 10, 13, 18)[i % 6]
        y = list(groups[i % 6]) if i < SAMPLES // 2 else [
            "1" if include else "." for include in (age < 11, age > 10, age < 9)]
        pcs = [rng.randint(-1000, 1000) / 512 for _ in PCS]
        if i == 2:
            y[0] = "NA"       # still a control in after10
        if i == 181:
            y[2] = "NA"       # still a case in before11
        if i == 184:
            y[1] = "NA"
        if i in (0, 13):
            pcs[i % 10] = "NA"
        people[f"S{i:03d}"] = (y, pcs)
    write_table(work / "cohort.tsv", ["fid", "iid", *CONTRASTS, *PCS],
                ((0, iid, *y, *pcs) for iid, (y, pcs) in reversed(people.items())))

    # All nonconstant dosages are fractional and exact on the PLINK 2 dosage grid.
    dosages = {}
    with (work / "panel.vcf").open("x", encoding="ascii", newline="\n") as f:
        f.write('##fileformat=VCFv4.2\n##contig=<ID=1,length=1000000>\n'
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                '##FORMAT=<ID=DS,Number=1,Type=Float,Description="Alternate dosage">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                + "\t".join(people) + "\n")
        for j, marker in enumerate(MARKERS):
            values = dosages[marker] = {}
            calls = []
            for i, iid in enumerate(people):
                if ((marker == "partial" and i % 13 == 1)
                        or (marker == "partial2" and i % 12 == 4)):
                    calls.append("./.:.")
                    continue
                gt = int(rng.random() < .31) + int(rng.random() < .31)
                ds = gt + (-1 if gt == 2 else 1) * rng.randint(1, 6) / 64
                if marker == "major_alt":
                    ds = 2 - ds
                elif marker == "continuous":
                    ds = (2 * rng.randrange(16) + 1) / 16
                elif marker == "constant":
                    ds = 0
                values[iid] = ds
                calls.append(("0/0", "0/1", "1/1")[round(ds)] + f":{ds}")
            f.write(f"1\t{1000 + j}\t{marker}\tA\tG\t.\tPASS\t.\tGT:DS\t"
                    + "\t".join(calls) + "\n")
    return people, dosages


def direct(work, plink, people, j):
    folder = work / CONTRASTS[j]
    folder.mkdir()
    eligible = {iid: int(y[j]) for iid, (y, pcs) in people.items()
                if y[j] in ("0", "1") and "NA" not in pcs}
    write_table(folder / "keep.tsv", ["#FID", "IID"], ((0, k) for k in eligible))
    write_table(folder / "pheno.tsv", ["#FID", "IID", "TRAIT"],
                ((0, k, y + 1) for k, y in eligible.items()))
    write_table(folder / "covar.tsv", ["#FID", "IID", *PCS],
                ((0, k, *people[k][1]) for k in eligible))
    run([plink, "--vcf", work / "panel.vcf", "dosage=DS", "--threads", "1",
         "--no-psam-pheno", "--no-categorical", "--no-input-missing-phenotype",
         "--keep", "keep.tsv", "--pheno", "pheno.tsv", "--pheno-name", "TRAIT",
         "--covar", "covar.tsv", "--covar-name", ",".join(PCS),
         "--glm", "omit-ref", "hide-covar", "no-firth", "pheno-ids",
         "cols=chrom,pos,ref,alt,a1freq,test,nobs,orbeta,se,tz,p,err",
         "--out", "result"], folder)
    return eligible


def compare_fit(work, j, eligible, dosages, normalized):
    name = CONTRASTS[j]
    reference = work / name / RAW
    folder = work / "java" / f"contrast-{j + 1}"
    pairs = [(r["#FID"], r["IID"]) for r in read_table(folder / "keep.tsv", "#FID IID")]
    require(pairs == [("0", iid) for iid in eligible], f"{name}: wrong eligible IDs or order")
    for path in (reference, folder / RAW):
        with Path(str(path) + ".id").open(encoding="ascii") as f:
            fields = f.readline().lstrip("#").split()
            ids = [dict(zip(fields, line.split(), strict=True)) for line in f]
        require([(r.get("FID", "0"), r["IID"]) for r in ids] == pairs,
                f"{name}: GLM sample IDs differ")
    require(reference.read_bytes() == (folder / RAW).read_bytes(),
            f"{name}: raw PLINK report differs")
    raw = read_table(reference)
    require([row["ID"] for row in raw] == list(MARKERS), f"{name}: unexpected variant selection")
    errors = {}
    delta = 0.
    for src in raw:
        marker = src["ID"]
        key = name, marker
        row = normalized[key]
        require(src["TEST"] == "ADD" and src["REF"] == "A" and src["ALT"] == src["A1"] == "G",
                f"{key}: wrong model or effect allele")
        require(row["FIRTH"] == "N" and all(row[k] == src[k] for k in
                ("REF", "ALT", "A1", "A1_FREQ", "OBS_CT")), f"{key}: changed allele/count/method")
        if src["ERRCODE"] != ".":
            errors[marker] = src["ERRCODE"]
            require(row["STATUS"] == src["ERRCODE"] and all(row[k] == "NA" for k in ("BETA", "SE", "P")),
                    f"{key}: failed estimate not masked")
            continue
        ds = [dosages[marker][iid] for iid in eligible if iid in dosages[marker]]
        require(int(row["OBS_CT"]) == len(ds), f"{key}: wrong marker-specific sample count")
        require(math.isclose(float(src["A1_FREQ"]), sum(ds) / (2 * len(ds)), abs_tol=5.1e-7),
                f"{key}: expected ALT dosage frequency")
        beta = math.log(float(src["OR"]))
        require(row["STATUS"] == "PASS" and float(row["SE"]) == float(src["LOG(OR)_SE"])
                and float(row["P"]) == float(src["P"]) and math.isclose(float(row["BETA"]), beta,
                rel_tol=1e-13, abs_tol=1e-15), f"{key}: unexpected status, effect, SE or P")
        delta = max(delta, abs(float(row["BETA"]) - beta))
    require(errors == {"constant": "CONST_OMITTED_ALLELE"}, f"{name}: unexpected failures {errors}")
    return dict(eligible=len(eligible), raw_sha256=sha(reference), raw_identical=True,
                ids_identical=True, max_abs_beta_error=delta, errors=errors,
                passed=len(raw) - len(errors))


def compare(work, people, dosages, selected):
    out = work / "java"
    warnings = (out / "WARNINGS.md").read_text(encoding="utf8")
    require("overlap.tsv" in warnings and "membership.tsv" in warnings,
            "Expected warnings directing users to the shared-sample and membership checks")
    membership = []
    overlap = []
    for j, (name, ids) in enumerate(selected.items()):
        outside = sum(y[j] == "." for y, _ in people.values())
        cases = sum(ids.values())
        membership.append(dict(stratum=name, panel="base", outside=outside,
                               missing=len(people) - outside - len(ids), cases=cases,
                               controls=len(ids) - cases))
    for left, right in itertools.combinations(selected, 2):
        a, b = selected[left], selected[right]
        shared = a.keys() & b.keys()
        require(all(a[k] == b[k] for k in shared), "Conflicting roles in fixture")
        cases = sum(a[k] for k in shared)
        overlap.append(dict(panel="base", left=left, right=right, shared_cases=cases,
                            shared_controls=len(shared) - cases))
    for filename, expected in (("membership", membership), ("overlap", overlap)):
        rows = read_table(out / (filename + ".tsv"), " ".join(expected[0]))
        require(rows == [{k: str(v) for k, v in row.items()} for row in expected],
                f"{filename}: wrong counts or order {rows}")
    rows = read_table(out / "results.tsv", COLUMNS)
    normalized = {(r["stratum"], r["ID"]): r for r in rows}
    require(len(rows) == len(normalized) == len(CONTRASTS) * len(MARKERS), "Duplicate or absent results")
    fits = {name: compare_fit(work, j, ids, dosages, normalized)
            for j, (name, ids) in enumerate(selected.items())}
    return dict(rows=len(rows), fits=fits, membership=membership, overlap=overlap)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("jar", "home", "out"):
        parser.add_argument("--" + option, type=Path, required=True)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    require(not args.out.exists(), "Select a new --out JSON file")
    java = shutil.which(args.java)
    home, jar = args.home.resolve(), args.jar.resolve()
    plink = home / "plink2/plink2.exe"
    if not java or not jar.is_file() or not plink.is_file():
        print("SKIP3. Supply Java, a built --jar and a sealed --home with plink2/plink2.exe.",
              file=sys.stderr)
        return 3
    lock = json.loads((Path(__file__).resolve().parents[1] / "plink-runtime-lock.json").read_text())
    phash, jhash = sha(plink), sha(jar)
    require(phash == lock["archives"]["plink2"]["members"]["plink2.exe"],
            "Restore the locked PLINK 2 executable before comparison")
    with tempfile.TemporaryDirectory(prefix="plink-contrasts-") as tmp:
        work = Path(tmp)
        people, dosages = fixture(work)
        selected = {name: direct(work, plink, people, j) for j, name in enumerate(CONTRASTS)}
        run([java, "-jar", jar, "plink-tools", "--task", "dosage", "--operation", "glm",
             "--home", home, "--vcf", work / "panel.vcf", "--dosage", "DS",
             "--cohort", work / "cohort.tsv", "--model", "logistic", "--binary-coding", "0/1",
             "--contrasts", ",".join(CONTRASTS), "--covariates", ",".join(PCS),
             "--missing", "exclude", "--out", work / "java", "--no-log", "--no-config"], work)
        report = compare(work, people, dosages, selected)
        report.update(status="PASS", fixture="synthetic", samples=len(people), markers=len(MARKERS),
                      jar_sha256=jhash, plink_sha256=phash, vcf_sha256=sha(work / "panel.vcf"),
                      cohort_sha256=sha(work / "cohort.tsv"))
    require(sha(jar) == jhash and sha(plink) == phash, "Runtime changed during verification")
    with args.out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print("PASS", report["rows"], "synthetic rows across", len(CONTRASTS), "contrasts")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, KeyError, RuntimeError, OSError, subprocess.TimeoutExpired) as e:
        print(f"FAIL2. Contrast dosage verification failed. {e}", file=sys.stderr)
        sys.exit(2)
