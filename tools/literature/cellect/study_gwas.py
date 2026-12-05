"""Prepare the observed Pulit GIANT/UKBB combined WHRadjBMI meta-analysis for CELLECT."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import subprocess


PULIT = "bf92fd4bd348886be172e2bd0832ef6cffe22202b0c3440a30bd420daaf724c8"
HEADER = b"CHR POS SNP Tested_Allele Other_Allele Freq_Tested_Allele BETA SE P N INFO".split()


def digest(path):
    with path.open("rb") as f:
        h = hashlib.sha256()
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def prepare(original, snplist, runtime, output):
    if digest(original) != PULIT:
        raise ValueError("Expected original Pulit combined WHRadjBMI release")
    with snplist.open("rb") as f:
        if next(f).split() != [b"SNP", b"A1", b"A2"]:
            raise ValueError("Expected CELLECT HapMap3 allele list")
        hapmap = {line.split()[0] for line in f}
    output.mkdir(parents=True, exist_ok=False)
    harmonized = output / "Pulit.hm3-rsid.tsv.gz"
    counts, seen = Counter(), set()
    with gzip.open(original, "rb") as f, gzip.open(harmonized, "xb", compresslevel=1) as out:
        if next(f).split() != HEADER:
            raise ValueError("Original variant columns differ")
        out.write(b"\t".join(HEADER) + b"\n")
        for line in f:
            row = line.split()
            if len(row) != len(HEADER):
                raise ValueError("Wrong number of variant fields")
            counts["source_rows"] += 1
            rsid, *suffix = row[2].split(b":")
            if not rsid.startswith(b"rs") or not rsid[2:].isdigit():
                counts["no_rs_identifier"] += 1
                continue
            if rsid not in hapmap:
                counts["rsid_absent_from_hapmap3"] += 1
                continue
            counts["hapmap3_rows_before_official_filters"] += 1
            counts["repeated_hapmap3_rsid_rows"] += rsid in seen
            seen.add(rsid)
            if suffix:
                counts["hm3_suffix_alleles_unordered_match"] += sorted(suffix) == sorted(row[3:5])
                counts["hm3_suffix_alleles_differ"] += sorted(suffix) != sorted(row[3:5])
            else:
                counts["hm3_without_allele_suffix"] += 1
            row[2] = rsid
            out.write(b"\t".join(row) + b"\n")
    prefix = output / "Pulit.WHRadjBMI"
    cmd = [str(runtime/"ldsc-python/bin/python"), str(runtime/"ldsc/mtag_munge.py"),
           "--sumstats", str(harmonized), "--snp", "SNP", "--a1", "Tested_Allele", "--a2", "Other_Allele",
           "--frq", "Freq_Tested_Allele", "--p", "P", "--signed-sumstats", "BETA,0", "--N-col", "N",
           "--info", "INFO", "--merge-alleles", str(snplist), "--out", str(prefix)]
    with (output/"mtag.stdout.log").open("xb") as log:
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
    with gzip.open(str(prefix)+".sumstats.gz", "rt") as f:
        cols = next(f).split()
        counts["final_munged_rows"] = sum(1 for line in f)
    result = {"counts": dict(counts), "hapmap3_unique_identifiers": len(hapmap), "retained_columns": cols,
              "munging_source_sha256": digest(runtime/"ldsc/mtag_munge.py"), "hapmap3_sha256": digest(snplist),
              "allele_basis": "Tested_Allele, Other_Allele and original BETA. No allele inference from suffix.",
              "filtering": "Exact release HM3 rsID preselection, then source mtag_munge defaults including INFO/MAF and sample size."}
    (output/"summary.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for opt in ("original", "snplist", "runtime", "output"):
        p.add_argument("--" + opt, type=Path, required=True)
    prepare(**vars(p.parse_args()))
