#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the packaged original operation with a direct release-level Nextflow execution."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess

from original_references import COMMIT


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def execute(cmd, env, folder):
    with (folder / "console.log").open("wb") as log:
        subprocess.run(list(map(str, cmd)), cwd=folder, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)


def check_products(folder):
    bgz = folder / "GCST1.h.tsv.gz"
    with gzip.open(bgz, "rb") as stream:
        data = stream.read()
    rows = list(csv.DictReader(io.StringIO(data.decode(), newline=""), delimiter="\t"))
    if Counter(r["hm_code"] for r in rows) != Counter(["10", "11", "12", "13"]):
        raise ValueError("Fixture must exercise each of the four nonpalindromic strand and orientation codes")
    if Counter(r["hm_coordinate_conversion"] for r in rows) != Counter(["lo", "lo", "rs", "rs"]):
        raise ValueError("Expected both liftover and rsID-based coordinate recovery")
    indexed = subprocess.check_output(["tabix", str(bgz), "1", "22"])
    if indexed.decode().splitlines() != data.decode().splitlines()[1:]:
        raise ValueError("Tabix query did not return all four coordinate-sorted rows")
    log = (folder / "GCST1.running.log").read_text().splitlines()
    if "Result\tSUCCESS_HARMONIZATION" not in log or "palin_mode: drop" not in log:
        raise ValueError("Original QC or palindrome policy differed")
    meta = (folder / "GCST1.h.tsv.gz-meta.yaml").read_text().splitlines()
    if "genome_assembly: GRCh38" not in meta or "data_file_md5sum: " + hashlib.md5(bgz.read_bytes()).hexdigest() not in meta:
        raise ValueError("Original output metadata differs from data")
    return (rows, data, log, meta)


def main():
    p = argparse.ArgumentParser(__doc__)
    for name in ("runtime", "nextflow", "jar", "out"):
        p.add_argument("--" + name, type=lambda s: Path(s).absolute(), required=True)
    p.add_argument("--java", default="java")
    a = p.parse_args()
    work = a.out
    work.mkdir(exist_ok=False)
    src = a.runtime / "source"
    fixture = src / "test_data"
    python = a.runtime / "python/bin/python"
    env = os.environ.copy()
    env.update(PATH=str(python.parent) + os.pathsep + env["PATH"], NXF_OFFLINE="true",
               NXF_HOME=str(work / "nxf-home"), PYTHONDONTWRITEBYTECODE="1")
    if (a.nextflow.parent / "java/bin/java").is_file():
        env.setdefault("JAVA_HOME", str(a.nextflow.parent / "java"))
    if (a.nextflow.parent / "capsule").is_dir():
        env.setdefault("CAPSULE_CACHE_DIR", str(a.nextflow.parent / "capsule"))
    direct = work / "direct"
    direct.mkdir()
    execute([a.nextflow, "-log", direct / "nextflow.log", "run", src / "main.nf", "-ansi-log", "false", "-with-trace",
             direct / "trace.tsv", "--harm", "--file", fixture / "GCST1.tsv", "--ref", fixture, "--chromlist", "1,22",
             "--threshold", ".99", "--terminate_error", "true", "--version", "v1.1.12"], env, direct)
    packaged = work / "packaged"
    execute([a.java, "-jar", a.jar, "gwas-sumstats-harmoniser", "original", "--stage", "workflow", "--source", src,
             "--sumstats", fixture / "GCST1.tsv", "--metadata", fixture / "GCST1.tsv-meta.yaml",
             "--python", python, "--nextflow", a.nextflow, "--reference", fixture, "--chromosomes", "1,22",
             "--threshold", ".99", "--out", packaged], env, work)
    direct_rows, direct_data, direct_log, direct_meta = check_products(direct / "GCST1/final")
    package_rows, package_data, package_log, package_meta = check_products(packaged)
    if direct_rows != package_rows or direct_data != package_data:
        raise ValueError("The packaged operation differs from direct Nextflow")
    # Only the report date and metadata update day may differ across midnight.
    for left, right, skip in ((direct_log, package_log, "B. Running date"), (direct_meta, package_meta, "date_metadata_last_modified")):
        if [s for s in left if skip not in s] != [s for s in right if skip not in s]:
            raise ValueError("Direct and packaged report or metadata differ")
    def tasks(path):
        with path.open() as stream:
            return sorted((r["name"], r["status"], r["exit"]) for r in csv.DictReader(stream, delimiter="\t"))
    if tasks(direct / "trace.tsv") != tasks(packaged / "trace.tsv"):
        raise ValueError("Original task outcomes differ")
    runtime = json.loads((packaged / "runtime.json").read_text())
    result = dict(source="https://github.com/gwas-catalog/sumstats-harmoniser/tree/" + COMMIT,
                  original_release="v1.1.12", jar_sha256=sha(a.jar), fixture="Original four-row GCST1 test dataset",
                  input_assembly="GRCh37", target_assembly="GRCh38", ref="Ensembl 95, dbSNP 151",
                  coordinates=dict(Counter(r["hm_coordinate_conversion"] for r in package_rows)),
                  codes=dict(Counter(r["hm_code"] for r in package_rows)), tasks=tasks(packaged / "trace.tsv"),
                  decompressed_table_sha256=hashlib.sha256(package_data).hexdigest(), tabix_recovered_rows=len(package_rows),
                  equal_bytes=True, equal_metadata_excluding_update_date=True, equal_report_excluding_date=True,
                  direct_and_packaged_qc="SUCCESS_HARMONIZATION", palindrome_mode="drop", runtime=runtime,
                  nextflow=subprocess.check_output([a.nextflow, "-version"], cwd=work, env=env, text=True).strip().splitlines(),
                  scope="Release control only. The P123 release and independent genotype-count controls have separate study receipts.")
    (work / "ORIGINAL-COMPARISON.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
