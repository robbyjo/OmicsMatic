# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify UKB single-cohort locus selection on the public GWAS-SSF file for GCST90474458."""
import argparse
import csv
from decimal import Decimal
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from itertools import zip_longest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_loci import DECISIONS, FIELDS, LOCI, checksum, reference

STUDY = "GCST90474458"
MD5 = "5e0f4018df02f0e3907c7f36e3a7e78f"
CUTOFF = Decimal("5e-8")


def project(source, target):
    with source.open("rb") as f:
        assert hashlib.file_digest(f, "md5").hexdigest() == MD5, "Use the complete deposited GWAS-SSF release."
    candidates = {}
    total = 0
    with gzip.open(source, "rb") as f, target.open("xb") as g:
        headers = f.readline().rstrip(b"\r\n").split(b"\t")
        assert headers[:2] == [b"chromosome", b"base_pair_location"]
        assert headers[7:9] == [b"p_value", b"ID"]
        g.write(FIELDS.replace(" ", "\t").encode() + b"\n")
        for line in f:
            fields = line.rstrip(b"\r\n").split(b"\t")
            assert len(fields) == len(headers), total + 2
            chrom, pos = fields[:2]
            p, variant = fields[7:9]
            row = b"\t".join((b"WBC", chrom, pos, variant, p))
            probability = Decimal(p.decode("ascii"))
            assert 0 <= probability <= 1
            if chrom not in candidates:
                candidates[chrom] = []
            if probability < CUTOFF:
                candidates[chrom].append(tuple(row.decode().split("\t")))
            g.write(row + b"\n")
            total += 1
    assert total > 0
    significant = [r for group in candidates.values() for r in group]
    loci, decisions, counts = reference(significant)
    counts.update(input_rows=total, not_significant=total - len(significant), groups=len(candidates))
    selected = {"\t".join(d[:5]).encode(): "\t".join(d).encode() for d in decisions}
    assert len(selected) == len(significant)
    return loci, selected, counts, checksum(target)


def compare(java, jar, tmp, table, expected):
    loci, selected, counts, input_hash = expected
    result = tmp / "out"
    subprocess.run([java, "-Xmx8g", "-jar", jar, "ukb-loci", "--input", table, "--out", result,
                    "--no-config", "--no-log"], check=True, cwd=tmp)
    assert checksum(table) == input_hash, "The projected association table changed."
    assert json.loads((result / "analysis-status.json").read_bytes()) == {"status": "completed", "exit_code": 0}
    with (result / "summary.tsv").open(encoding="utf8") as f:
        entries = list(csv.DictReader(f, delimiter="\t"))
        assert len(entries) == len(counts), "Missing or repeated summary metric."
        got = {r["metric"]: int(r["value"]) for r in entries}
        assert got == counts, (got, counts)
    with (result / "loci.tsv").open(encoding="utf8") as f:
        assert f.readline().rstrip("\r\n").split("\t") == LOCI.split()
        actual = [tuple(row) for row in csv.reader(f, delimiter="\t")]
        assert actual == loci
    with table.open("rb") as source, (result / "decisions.tsv").open("rb") as decisions:
        next(source)
        assert next(decisions).decode().rstrip("\r\n").split("\t") == DECISIONS.split()
        n = 0
        for n, (original, got) in enumerate(zip_longest(source, decisions), 1):
            assert original is not None and got is not None
            key = original.rstrip(b"\r\n")
            predicted = selected.get(key)
            if predicted is None:
                predicted = key + b"\tnot_significant" + b"\t" * 6
            assert predicted == got.rstrip(b"\r\n"), n
        assert n == counts["input_rows"]
    return dict(status="verified", jar_sha256=checksum(jar), verifier_sha256=checksum(Path(__file__)),
                reference_sha256=checksum(Path(__file__).with_name("verify_loci.py")),
                accession=STUDY, source_md5=MD5, projected_sha256=input_hash, counts=counts, checked_decisions=n,
                loci_sha256=checksum(result / "loci.tsv"), decisions_sha256=checksum(result / "decisions.tsv"),
                loci=[dict(zip(LOCI.split(), row)) for row in actual])


def main():
    if not __debug__:
        raise SystemExit("Run Python with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--jar", required=True, action="append", type=Path)
    parser.add_argument("--out", required=True, action="append", type=Path)
    args = parser.parse_args()
    assert len(args.jar) == len(args.out) and all(not name.exists() for name in args.out)
    with tempfile.TemporaryDirectory(prefix="ukb-wbc-") as folder:
        table = Path(folder) / "associations.tsv"
        expected = project(args.source, table)
        print(expected[2], flush=True)
        for jar, out in zip(args.jar, args.out):
            with tempfile.TemporaryDirectory(dir=folder) as tmp:
                report = compare(args.java, jar.resolve(strict=True), Path(tmp), table, expected)
                report["source_sha256"] = checksum(args.source)
                with out.open("x", encoding="utf8") as f:
                    json.dump(report, f, indent=2)
                    f.write("\n")


if __name__ == "__main__":
    main()
