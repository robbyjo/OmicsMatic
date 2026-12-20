# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify exome-tmb on filtered MuTect2 output and controlled synthetic sites.

Python 3.11+. The original mitochondrial fixture tests only VCF interpretation.
It is unrelated to the R006 exome cohort. No patient data or network required.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile


FIXTURE = (Path(__file__).resolve().parents[3] /
           "src/test/resources/org/jlinalg/sequence/mutect2-original-control")
SUMMARY = ("unit records passed_records filtered_records passed_alleles counted_variants "
           "exome_bases variants_per_mb off_target_pass_records").split()
DETAIL = "chrom pos ref alt filter as_filter_status pass_records pass_alleles counted".split()
HEADER = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=5000>
##contig=<ID=chr2,length=5000>
##FILTER=<ID=strand_bias,Description="Synthetic strand filter">
##FILTER=<ID=base_qual,Description="Synthetic quality filter">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Read depth">
##INFO=<ID=AS_FilterStatus,Number=A,Type=String,Description="Allele filters">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
"""
# Unsorted, overlapping, nested, adjacent and repeated spans. Convert BED positions
# to one-based coordinates in a set instead of merging intervals like the CLI.
INTERVALS = [("chr2", 1400, 1450), ("chr1", 1024, 1025), ("chr1", 0, 32),
             ("chr2", 1, 37), ("chr1", 950, 1024), ("chr2", 100, 1700),
             ("chr1", 15, 1000), ("chr1", 2047, 2048), ("chr2", 2000, 2048),
             ("chr1", 950, 1024)]
TARGETS = {(chrom, pos) for chrom, start, stop in INTERVALS for pos in range(start + 1, stop + 1)}
BED = "".join(f"{chrom}\t{start}\t{stop}\n" for chrom, start, stop in INTERVALS).encode("ascii")


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def site(pos, ref="A", alt="C", status="PASS", allele_filters=None, chrom="chr1"):
    info = "DP=22" if allele_filters is None else "DP=22;AS_FilterStatus=" + allele_filters
    return f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t{status}\t{info}\n"


def vcf(*rows):
    return (HEADER + "".join(rows)).encode("ascii")


def mixed_sites():
    patterns = [
        ("A", "C", "PASS", None),
        ("C", "CA,CAT", "PASS", "SITE|strand_bias"),
        ("T", "G", "strand_bias", "strand_bias"),
        ("G", "A,C,T", "PASS", "base_qual|SITE|PASS"),
        ("C", "T,G", "base_qual", "base_qual|base_qual"),
        ("TC", "T", "PASS", "SITE"),
        ("G", "T", "base_qual;strand_bias", "base_qual,strand_bias"),
        ("A", "G,T", "PASS", "PASS|SITE"),
    ]
    return vcf(*(site(pos, *patterns[(pos - 1) % len(patterns)], chrom=chrom)
                 for chrom in ("chr1", "chr2") for pos in range(1, 2049)))


def expected(data, unit, bases, targeted):
    """Reconstruct record-level decisions and the rate with integer arithmetic."""
    details = []
    passed = 0
    alt_counts = []
    outside = 0
    for line in data.decode("utf8").splitlines():
        if line.startswith("#"):
            continue
        chrom, pos, _, ref, alt, _, flag, info = line.split("\t")[:8]
        annotations = dict(pair.split("=", 1) for pair in info.split(";") if "=" in pair)
        status = annotations.get("AS_FilterStatus", "-")
        keep = int(flag == "PASS")
        n = 0
        if keep:
            passed += 1
            outside += int((chrom, int(pos)) not in TARGETS)
            if status == "-":
                n = None if "," in alt else 1
            else:
                n = sum(s in ("SITE", "PASS") for s in status.split("|"))
            alt_counts.append(n)
        count = keep if unit == "record" else n
        details.append([chrom, pos, ref, alt, flag, status, str(keep),
                        "NA" if n is None else str(n), str(count)])
    alleles = None if None in alt_counts else sum(alt_counts)
    numerator = passed if unit == "record" else alleles
    assert numerator is not None
    # Scale variants per million bases to 12 fractional digits and round ties up.
    scaled, remainder = divmod(numerator * 10**18, bases)
    whole, fraction = divmod(scaled + (2 * remainder >= bases), 10**12)
    summary = [unit, len(details), passed, len(details) - passed,
               "NA" if alleles is None else alleles, numerator, bases,
               f"{whole}.{fraction:012d}", outside if targeted else "NA"]
    return details, dict(zip(SUMMARY, summary, strict=True))


def verify(root, command, name, data, *, unit="record", bases=16569, bed=None,
           status="completed", compress=False):
    case = root / name
    case.mkdir()
    output = case / "result"
    source = case / ("filtered.vcf.gz" if compress else "filtered.vcf")
    target = case / ("target.bed.gz" if compress else "target.bed")
    files = {}
    for path, payload in ((source, data), (target, bed)):
        if payload is not None:
            files[path] = gzip.compress(payload, mtime=0) if compress else payload
            path.write_bytes(files[path])
    targeted = bases is None
    denominator = ["--targets", target] if targeted else ["--bases", str(bases)]
    code = {"completed": 0, "no_result": 0, "skipped": 3, "failed": 2}[status]
    proc = subprocess.run([*command, "--input", source, *denominator, "--unit", unit,
                           "--out", output, "--no-log", "--no-config"],
                          cwd=case, capture_output=True, timeout=180)
    assert proc.returncode == code, (name, "expected exit", code, "got", proc.returncode)
    for path in (source, target):
        assert (path.read_bytes() if path.exists() else None) == files.get(path), (name, "input changed")
    info = json.loads((output / "analysis-status.json").read_bytes())
    assert (info["status"], info["exit_code"]) == (status, code), (name, "analysis status")
    warnings = (output / "WARNINGS.md").read_bytes()
    assert warnings.strip(), (name, "empty warnings")
    marker = {"failed": b"FAIL2", "skipped": b"SKIP3", "no_result": b"NO_RESULT"}.get(status)
    if marker:
        assert marker in warnings, (name, "missing diagnostic")
    summary, records = output / "summary.tsv", output / "records.tsv"
    result = dict(status=status, exit_code=code)
    if status != "completed":
        assert not summary.exists(), (name, "unexpected summary")
        if code:
            assert not records.exists(), (name, "unexpected partial records")
        elif records.exists():
            assert records.read_text(encoding="utf8").splitlines() == ["\t".join(DETAIL)], name
        return result
    rows, wanted = expected(data, unit, len(TARGETS) if targeted else bases, targeted)
    lines = records.read_text(encoding="utf8").splitlines()
    assert lines[0].split("\t") == DETAIL and len(lines) == len(rows) + 1, (name, "record shape")
    for i, (line, expected_row) in enumerate(zip(lines[1:], rows, strict=True), 1):
        assert line.split("\t") == expected_row, (name, "record mismatch", i)
    lines = summary.read_text(encoding="utf8").splitlines()
    assert len(lines) == 2 and lines[0].split("\t") == SUMMARY, (name, "summary shape")
    for field, actual in zip(SUMMARY, lines[1].split("\t"), strict=True):
        assert actual == str(wanted[field]), (name, field, "expected", wanted[field], "got", actual)
    result.update(summary=wanted, records_sha256=sha(records), summary_sha256=sha(summary))
    return result


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if args.out.exists():
        raise SystemExit("Choose a new output JSON.")
    java = shutil.which(args.java)
    if not java:
        raise SystemExit("Supply a Java executable.")
    paths = dict(java=Path(java).resolve(), jar=args.jar.resolve(strict=True), verifier=Path(__file__),
                 filtered=FIXTURE / "filtered.vcf", unfiltered=FIXTURE / "unfiltered.vcf")
    hashes = {key + "_sha256": sha(path) for key, path in paths.items()}
    assert hashes["filtered_sha256"] == "9c94695876a624dc64fd7670011eab4fe3b510923aa4e11b3394c32f2e4676af"
    assert hashes["unfiltered_sha256"] == "698b22e5c52f6088fd41720859691227088e7ff6cfe1e51173c4e06c41298626"
    command = [paths["java"], "-jar", paths["jar"], "exome-tmb"]
    cases = {}
    with tempfile.TemporaryDirectory(prefix="exome-tmb-") as tmp:
        root = Path(tmp)

        def check(name, data, **options):
            cases[name] = verify(root, command, name, data, **options)
            return cases[name].get("summary")

        filtered = paths["filtered"].read_bytes()
        mixed = mixed_sites()
        assert len(TARGETS) == 2710
        for unit, control, synthetic in (("record", 4, 2560), ("allele", 6, 3584)):
            original = check("original_" + unit, filtered, unit=unit)
            assert original["records"] == 8 and original["counted_variants"] == control
            grid = check("mixed_" + unit, mixed, unit=unit, bases=None, bed=BED, compress=True)
            assert grid["records"] == 4096 and grid["counted_variants"] == synthetic
            assert 0 < grid["off_target_pass_records"] < grid["passed_records"]
        check("original_unfiltered", paths["unfiltered"].read_bytes(), status="failed")
        check("zero_pass", vcf(site(1, status="strand_bias")), bases=1000000)
        tie = check("round_half_up", vcf(site(1)), bases=524288)
        assert tie["variants_per_mb"] == "1.907348632813"
        ambiguous = vcf(site(1), site(2, alt="C,T"))
        assert check("missing_as_record", ambiguous)["passed_alleles"] == "NA"
        check("missing_as_allele", ambiguous, unit="allele", status="failed")
        check("header_only", vcf(), status="no_result")
        check("missing_input", None, status="skipped")
        check("missing_target", vcf(site(1)), bases=None, status="skipped")
        for name, bad in [
            ("unfiltered_site", site(3, status=".")),
            ("mixed_pass", site(3, status="PASS;strand_bias")),
            ("duplicate_allele", site(2, alt="C,T", allele_filters="SITE|SITE")),
            ("out_of_order", site(1)),
            ("wrong_as_count", site(3, alt="C,T", allele_filters="SITE")),
            ("short_row", "chr1\t3\t.\tA\tT\n"),
        ]:
            check(name, vcf(site(2), bad), status="failed")
        for name, data in [("empty_bed", b""), ("negative_bed", b"chr1\t-1\t2\n"),
                           ("empty_span", b"chr1\t9\t9\n"), ("reversed_span", b"chr1\t5\t3\n")]:
            check(name, vcf(site(1)), bed=data, bases=None, status="failed")
    assert hashes == {key + "_sha256": sha(path) for key, path in paths.items()}, "Verification input changed"
    report = dict(status="verified", method="R006 exome burden arithmetic and VCF interpretation",
                  fixture_scope="Mitochondrial parser control only. No R006 participant data.",
                  cases=cases, **hashes)
    with args.out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
