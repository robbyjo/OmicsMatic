#!/usr/bin/env python3
"""Compare native PrediXcan with unmodified Predict.py on R015 weights and synthetic dosages."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
from collections import Counter
from contextlib import closing
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys

MODEL = "c413baf116c62c90b0f025fba8f5fb0949e038900bac90ff34929d67d1a578e5"
PREDICT = "7dae9ddf2eaa711673d0a1e55fb718ab7e082471cb21c5b4a8271e3659697c61"
SAMPLES = tuple((f"F{i // 2}", f"I{i}") for i in (6, 1, 5, 0, 3, 4, 2))
COMPLEMENT = str.maketrans("ACGT", "TGCA")
RENAMES = {"refAllele": "ref_allele", "effectAllele": "eff_allele"}
ATOL = RTOL = 1e-12


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_only(path):
    return closing(sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True))


def prepare_model(source, target):
    """Only the original Python reader needs the two historical column names adapted."""
    shutil.copyfile(source, target)
    require(sha(target) == MODEL, "Model copy differs")
    with closing(sqlite3.connect(target)) as db, db:
        db.execute("ALTER TABLE weights RENAME COLUMN refAllele TO ref_allele")
        db.execute("ALTER TABLE weights RENAME COLUMN effectAllele TO eff_allele")

    variants, sizes = {}, Counter()
    with read_only(source) as original, read_only(target) as adapted:
        for table, expected in (("weights", 57815), ("extra", 4732)):
            query = f"SELECT rowid, * FROM {table} ORDER BY rowid"
            a, b = original.execute(query), adapted.execute(query)
            headers = [c[0] for c in a.description]
            require([RENAMES.get(k, k) for k in headers] == [c[0] for c in b.description],
                    "Unexpected changes to model columns")
            count = 0
            for left, right in zip(a, b, strict=True):
                require(left == right and all(type(x) is type(y) for x, y in zip(left, right)),
                        "Model values, storage types or row order changed")
                count += 1
            require(count == expected, "Unexpected number of model rows")

        for chrom, pos, key, a, b, gene in original.execute(
                "SELECT chr,pos,rsid,refAllele,effectAllele,gene FROM weights ORDER BY rowid"):
            pair = a + b
            entry = variants.setdefault(key, (chrom, pos, pair, []))
            require(entry[:3] == (chrom, pos, pair) and gene not in entry[3],
                    "Inconsistent or duplicate variant weight")
            entry[3].append(gene)
            sizes[gene] += 1
        annotated = dict(original.execute('SELECT gene,"n.snps.in.model" FROM extra'))
        require(len(variants) == 51815 and len(sizes) == 4732 and sizes == annotated,
                "Model inventory disagrees with annotations")
    return variants, sizes


def scenario(pair, index, mixed):
    if not mixed:
        return "direct", pair
    if pair[::-1] == pair.translate(COMPLEMENT):
        return "palindromic", pair  # Supply it so both programs must exclude it.
    if index % 11 == 0:
        return "omitted", None
    if index % 13 == 0:
        # Choose the other non-palindromic SNP class, even after complementing or swapping.
        incompatible = "AG" if pair in ("AC", "CA", "TG", "GT") else "AC"
        return "incompatible", incompatible
    return (("direct", pair), ("swapped", pair[::-1]),
            ("complemented", pair.translate(COMPLEMENT)),
            ("complemented_swapped", pair.translate(COMPLEMENT)[::-1]))[index % 4]


def generate(folder, variants, mixed, hardcalls):
    used, modes, missing = Counter(), Counter(), set()
    with (folder / "ids.tsv").open("x", encoding="ascii", newline="\n") as ids:
        for fid, iid in SAMPLES:
            ids.write(f"{fid}\t{iid}\n")
    with (folder / "genotypes.txt").open("x", encoding="ascii", newline="\n") as out:
        for i, (key, (chrom, pos, alleles, genes)) in enumerate(variants.items(), 1):
            mode, pair = scenario(alleles, i, mixed)
            modes[mode] += 1
            if pair is None:
                continue
            # Fractional synthetic ALT dosage, bounded by 0 and 2, no random generator.
            values = [f"{((971 * i + 523 * j + 113 * i * j) % 2001) / 1000:.3f}"
                      for j in range(len(SAMPLES))]
            if hardcalls:
                values = [str((i + j * j + 2 * j) % 3) for j in range(len(SAMPLES))]
            if mode not in ("palindromic", "incompatible"):
                used.update(genes)
                if mixed and i % 271 == 0:
                    sample = i % len(SAMPLES)
                    values[sample] = "NaN"
                    missing.update((sample, gene) for gene in genes)
            out.write(f"{chrom} {key} {pos} {pair[0]} {pair[1]} 0.5 " + " ".join(values) + "\n")
    require(not mixed or (len(modes) == 7 and missing), "Mixed test lacks expected cases")
    return used, modes, missing


def execute(folder, label, command):
    # The prepared Python environment may supply PYTHONPATH. Keep its dependencies intact.
    env = dict(os.environ, PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               TEMP=str(folder), TMP=str(folder), TMPDIR=str(folder), MPLCONFIGDIR=str(folder))
    with (folder / (label + ".log")).open("xb") as log:
        status = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT,
                                env=env, stdin=subprocess.DEVNULL, timeout=600).returncode
    require(status == 0, f"{label} exited with {status}. Inspect {label}.log in {folder.name}")


def check_coverage(folder, sizes, used):
    statuses = {g: "NO_OVERLAP" if not used[g] else "FULL" if used[g] == n else "PARTIAL"
                for g, n in sizes.items()}
    for file, total, count, native in (
            ("summary.tsv", "n_snps_in_model", "n_snps_used", False),
            ("native/coverage.tsv", "model_variants", "used_variants", True)):
        seen = set()
        with (folder / file).open(encoding="utf-8", newline="") as f:
            table = csv.DictReader(f, delimiter="\t")
            fields = table.fieldnames or []
            require(len(fields) == len(set(fields)) and {"gene", total, count} <= set(fields)
                    and (not native or "status" in fields), "Invalid coverage header")
            for row in table:
                gene = row["gene"]
                require(None not in row and None not in row.values() and gene in sizes and gene not in seen,
                        "Malformed, duplicate or unexpected coverage row")
                seen.add(gene)
                # Upstream merges by gene and reports NA for a gene with no matching SNPs.
                n = 0 if not native and row[count] == "NA" else float(row[count])
                require(float(row[total]) == sizes[gene] and n == used[gene], "Coverage count differs")
                if native:
                    require(row["status"] == statuses[gene], "Coverage status differs")
        require(seen == sizes.keys(), "Coverage table omitted model genes")
    return dict(Counter(statuses.values()))


def predictions(path, genes):
    with path.open(encoding="utf-8", newline="") as f:
        rows = csv.reader(f, delimiter="\t")
        header = next(rows, [])
        require(header[:2] == ["FID", "IID"] and len(header) == len(genes) + 2
                and set(header[2:]) == genes, "Wrong, duplicate or missing prediction columns")
        samples = []
        for pair, row in zip(SAMPLES, rows, strict=True):
            require(tuple(row[:2]) == pair and len(row) == len(header), "Sample order or width differs")
            samples.append(dict(zip(header[2:], row[2:])))
        return samples


def compare(folder, used, missing):
    reference = predictions(folder / "reference.tsv", used.keys())
    native = predictions(folder / "native/predictions.tsv", used.keys())
    worst, finite = 0.0, 0
    for i, (a, b) in enumerate(zip(reference, native, strict=True)):
        for gene in used:
            if (i, gene) in missing:
                require(a[gene] == b[gene] == "NA", "Missing dosage did not propagate")
                continue
            x, y = float(a[gene]), float(b[gene])
            require(math.isfinite(x) and math.isfinite(y), "Unexpected nonfinite prediction")
            require(math.isclose(x, y, rel_tol=RTOL, abs_tol=ATOL), "Prediction outside tolerance")
            worst = max(worst, abs(x - y))
            finite += 1
    require(finite + len(missing) == len(SAMPLES) * len(used), "Incomplete comparison")
    return dict(finite_predictions=finite, missing_predictions=len(missing), max_absolute_error=worst)


def check_vcf(folder, native, mode):
    """Cross-check the same synthetic observations through the Java VCF reader."""
    genotypes = {"0": "0/0", "1": "1|0", "2": "1/1"}
    with (folder / "genotypes.txt").open(encoding="ascii") as src, \
         (folder / "input.vcf").open("x", encoding="ascii", newline="\n") as out:
        out.write("##fileformat=VCFv4.2\n")
        kind = "String" if mode == "gt" else "Float"
        out.write(f'##FORMAT=<ID={mode.upper()},Number=1,Type={kind},Description="Synthetic calls">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                  + "\t".join(iid for _, iid in SAMPLES) + "\n")
        for line in src:
            chrom, key, pos, a, b, _, *d = line.split()
            calls = ([genotypes[x] for x in d] if mode == "gt"
                     else ["." if x == "NaN" else x for x in d])
            out.write("\t".join([chrom, pos, key, a, b, ".", "PASS", ".", mode.upper(), *calls]) + "\n")
    i = native.index("--dosage")
    vcf = native[:i] + ["--vcf", "input.vcf", "--mode", mode, "--out", "vcf"] + native[i + 6:]
    execute(folder, "predixcan-vcf", vcf)
    for name in ("coverage.tsv", "variants.tsv"):
        require(sha(folder / "vcf" / name) == sha(folder / "native" / name), "VCF " + name + " differs")
    with (folder / "native/predictions.tsv").open(encoding="utf-8") as text, \
         (folder / "vcf/predictions.tsv").open(encoding="utf-8") as data:
        require(next(text) == next(data), "VCF header differs")
        for (_, iid), left, right in zip(SAMPLES, text, data, strict=True):
            require(right.split("\t", 2) == [iid, iid, left.split("\t", 2)[2]], "VCF row differs")


def run_case(args, adapted, variants, sizes, mixed, hardcalls=False):
    folder = args.work / ("hardcalls" if hardcalls else "mixed" if mixed else "direct")
    folder.mkdir()
    used, modes, missing = generate(folder, variants, mixed, hardcalls)
    original = [sys.executable, "-B", args.predict, "--model_db_path", adapted,
                "--text_genotypes", "genotypes.txt", "--text_sample_ids", "ids.tsv",
                "--prediction_output", "reference.tsv", "--prediction_summary_output", "summary.tsv",
                "--throw"]
    native = [args.java, "-XX:-UsePerfData", f"-Djava.io.tmpdir={folder}", "-jar", args.jar,
              "predixcan", "--model", args.model, "--schema", "rossi-cis",
              "--dosage", "genotypes.txt", "--samples", "ids.tsv", "--out", "native"]
    if mixed:
        original.append("--skip_palindromic")
        native.extend(["--skip-palindromic", "true"])
    execute(folder, "predict", original)
    execute(folder, "predixcan", native)
    mode = "gt" if hardcalls else "ds"
    check_vcf(folder, native, mode)
    statuses = check_coverage(folder, sizes, used)
    require(not mixed or len(statuses) == 3, "Missing a mixed-case coverage category")
    files = ("genotypes.txt", "ids.tsv", "reference.tsv", "summary.tsv",
             "native/predictions.tsv", "native/coverage.tsv", "native/variants.tsv",
             "input.vcf", "vcf/predictions.tsv", "vcf/coverage.tsv", "vcf/variants.tsv")
    return dict(scenario=folder.name, native_vcf_agrees=mode, skip_palindromic=mixed, variant_categories=dict(modes),
                supplied_variants=len(variants) - modes["omitted"], used_weights=sum(used.values()),
                covered_genes=len(used), coverage=statuses, **compare(folder, used, missing),
                sha256={f: sha(folder / f) for f in files})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("model", "predict", "jar", "work"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--java", required=True)
    args = parser.parse_args()
    args.model, args.predict, args.jar = (p.resolve(strict=True) for p in (args.model, args.predict, args.jar))
    require(sha(args.model) == MODEL and sha(args.predict) == PREDICT, "Unexpected model or Predict.py digest")
    require(not any(Path(str(args.model) + suffix).exists() for suffix in ("-wal", "-shm", "-journal")),
            "Use the standalone, closed R015 model")
    java = shutil.which(args.java)
    require(java and args.jar.is_file(), "Require a Java executable and a packaged JAR")
    args.java = Path(java).resolve(strict=True)
    args.work.mkdir(mode=0o700)
    args.work = args.work.resolve(strict=True)
    adapted = args.work / "upstream.db"
    variants, sizes = prepare_model(args.model, adapted)
    adapted_sha = sha(adapted)
    cases = [run_case(args, adapted, variants, sizes, mixed) for mixed in (False, True)]
    cases.append(run_case(args, adapted, variants, sizes, mixed=False, hardcalls=True))
    require(sha(args.model) == MODEL and sha(args.predict) == PREDICT and sha(adapted) == adapted_sha,
            "Model or upstream script changed during comparison")
    report = dict(status="PASS", model_sha256=MODEL, predict_sha256=PREDICT,
                  upstream_column_renames=RENAMES, upstream_copy_sha256=adapted_sha,
                  row_values_and_order_verified=True, genes=len(sizes), variants=len(variants),
                  weights=sum(sizes.values()), synthetic_samples=len(SAMPLES), cases=cases,
                  absolute_tolerance=ATOL, relative_tolerance=RTOL)
    print(json.dumps(report, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, sqlite3.Error, subprocess.SubprocessError, csv.Error) as error:
        sys.exit(f"FAIL2. {error}. Check the inputs and logs before retrying in a new work directory.")
