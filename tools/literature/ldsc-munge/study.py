#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the three R036 IGF-1 GWAS columns against CBIIT using a fixed BGZF prefix."""

import argparse
import csv
import gzip
import io
import json
from itertools import zip_longest
from pathlib import Path
import struct
import sys
from tempfile import TemporaryDirectory

from probes import COMMIT, PINS, execute, require, sha

URL = ("https://zenodo.org/records/15687116/files/"
       "ukb.phenotype_30770.Hofmeister_Nature_2025.txt.gz")
SIZE = 16 * 1024 * 1024
PREFIX_SHA = "87d28db0df0a5f3ba8e2c38304ff63ddbbfb9466089c15db7bf5a120800844ea"
COLUMNS = ("CHROM GENPOS ID ALLELE0 ALLELE1 N_DIFF P_DIFF BETA_PAT SE_PAT P_PAT "
           "BETA_MAT SE_MAT P_MAT BETA_ADD SE_ADD P_ADD").split()
N = "109385"  # Fixed sensitivity value from the previous public scan, not an inferred N.


def study_rows(source):
    require(source.stat().st_size == SIZE and sha(source) == PREFIX_SHA, "Wrong IGF-1 byte range or checksum")
    raw = source.read_bytes()
    offset = 0
    while offset + 18 <= len(raw):
        require(raw[offset:offset + 4] == b"\x1f\x8b\x08\x04" and raw[offset+12:offset+16] == b"BC\x02\x00",
                "Unexpected BGZF block")
        end = offset + struct.unpack_from("<H", raw, offset + 16)[0] + 1
        if end > len(raw):
            break
        offset = end
    # Check CRC on all complete members and discard any final unterminated row.
    text = gzip.decompress(raw[:offset])
    with io.StringIO(text[:text.rfind(b"\n")+1].decode("ascii")) as stream:
        table = csv.reader(stream, delimiter="\t")
        require(next(table) == COLUMNS, "Unexpected GWAS header")
        for row in table:
            require(len(row) == len(COLUMNS) and row[0] == "1", "Unexpected record or chromosome")
            require(row[2] == "_".join((row[0], row[1], row[3], row[4])), "Changed variant encoding")
            yield row


def compare(reference, native):
    count = 0
    with gzip.open(reference, "rt") as src, gzip.open(native, "rt") as tgt:
        expected = csv.DictReader(src, delimiter="\t")
        actual = csv.DictReader(tgt, delimiter="\t")
        for i, (a, b) in enumerate(zip_longest(expected, actual), 1):
            require(a and b and all(a[k] == b[k] for k in ("SNP", "A1", "A2"))
                    and float(a["N"]) == float(b["N"]) == float(N) and float(a["Z"]) == float(b["Z"]),
                    f"Different identity, order, N or signed three-decimal Z at row {i}")
            count += 1
    require(count > 0, "No usable study rows")
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("java", "jar", "munge_script", "prefix", "newdir"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    java, jar, script, source = (p.resolve(strict=True) for p in
                                 (args.java, args.jar, args.munge_script, args.prefix))
    require(script.name == "munge_sumstats.py", "Wrong program")
    for name, expected in PINS.items():
        require(sha(script.parent / name) == expected, f"Unexpected CBIIT source for {name}")
    out = args.newdir.resolve()
    out.mkdir(parents=True, exist_ok=False)
    profiles = {}
    for index, label in enumerate(("PAT", "MAT", "ADD")):
        with TemporaryDirectory(prefix=label, dir=out) as tmp:
            d = Path(tmp)
            gwas = d / "input.tsv"
            with gwas.open("x", encoding="ascii", newline="\n") as f:
                f.write("SNP\tA1\tA2\tP\tBETA\n")
                for count, r in enumerate(study_rows(source), 1):
                    f.write("\t".join((r[2], r[4], r[3], r[9 + 3*index], r[7 + 3*index])) + "\n")
            opts = ["--sumstats", gwas, "--N", N]
            execute([sys.executable, script, *opts, "--out", "reference"], d)
            execute([java, "-jar", jar, "ldsc-tools", "munge", *opts, "--out", "native"], d)
            native = d / "native"
            with (native / "qc.tsv").open(encoding="utf8") as f:
                qc = {r["metric"]: int(r["rows"]) for r in csv.DictReader(f, delimiter="\t")}
            expected = d / "reference.sumstats.gz"
            kept = compare(expected, native / "munge.sumstats.gz")
            require(kept == compare(expected, native / "complete.sumstats.gz") == qc["complete"]
                    and count == qc["input"], "Inconsistent study totals")
            profiles[label] = dict(input_sha256=sha(gwas), rows_compared=kept, qc=qc)
    result = dict(status="PASS", scope="First 16 MiB, chromosome 1, constant N sensitivity, no LD panel or fit",
                  upstream_commit=COMMIT, source_sha256=PINS, verifier_sha256=sha(Path(__file__)),
                  helpers_sha256=sha(Path(__file__).with_name("probes.py")), jar_sha256=sha(jar),
                  aggregate_url=URL, prefix_bytes=SIZE, prefix_sha256=PREFIX_SHA, constant_n=int(N),
                  profiles=profiles, signed_z_precision_decimals=3,
                  rows_compared=sum(v["rows_compared"] for v in profiles.values()))
    (out / "summary.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
