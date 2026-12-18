# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the P036 human control outputs with an independent run (Python 3.12, pysam 0.22.1)."""

import argparse
from array import array
import gzip
import hashlib
from itertools import zip_longest
import json
import os
import re
from pathlib import Path
import struct
import sys
import zlib


BAMS = ("clipped.bam", "filtered.bam")
COUNTS = b"CHROM\tPOS\tREF\tALT\tREFS\tA\tC\tG\tT\tN\tDELS\tDEPTH"
VCF_COLUMNS = b"#CHROM POS ID REF ALT QUAL FILTER INFO".split()


class Mismatch(Exception):
    pass


class Missing(Exception):
    pass


def check(condition, problem):
    if not condition:
        raise Mismatch(problem)


def typed_tag(tag, value, kind):
    # Preserve BAM storage types, including signedness and element width of B arrays.
    if isinstance(value, array):
        if sys.byteorder != "little":
            value = value[:]
            value.byteswap()
        value = (value.typecode, value.itemsize, value.tobytes())
    elif isinstance(value, float):
        value = struct.pack("<f" if kind == "f" else "<d", value)
    return tag, kind, value


def alignment(record):
    # Keep all SAM fields in alignment orientation. Reference IDs use the checked SQ order.
    qualities = record.query_qualities
    tags = [typed_tag(*tag) for tag in record.get_tags(with_value_type=True)]
    tags.sort(key=lambda tag: tag[0])  # Optional field order has no biological significance.
    fields = (record.query_name, record.flag, record.reference_id, record.reference_start,
              record.mapping_quality, record.cigartuples, record.next_reference_id,
              record.next_reference_start, record.template_length, record.query_sequence,
              None if qualities is None else qualities.tobytes(), tags)
    return (ascii(fields) + "\n").encode("ascii")


def bam_file(pysam, path):
    index = path.with_name(path.name + ".bai")
    with index.open("rb") as inp:
        check(inp.read(4) == b"BAI\1", f"{path.name} needs its matching BAI index")
    return pysam.AlignmentFile(str(path), "rb", index_filename=str(index), require_index=True)


def verify_index(bam, by_reference, label):
    # Fetch each reference with evidence, including coordinate-placed unmapped mates.
    check(bam.check_index(), f"{label} has an unusable BAI")
    for tid, (expected, expected_n) in by_reference.items():
        digest = hashlib.sha256()
        count = 0
        for record in bam.fetch(tid=tid):
            check(record.reference_id == tid, f"{label} BAI returned a different reference")
            digest.update(alignment(record))
            count += 1
        check(count == expected_n and digest.digest() == expected.digest(),
              f"{label} BAI differs from sequential records on reference ordinal {tid + 1}. Rebuild it")


def compare_bam(pysam, result, source, name):
    with bam_file(pysam, result / name) as actual, bam_file(pysam, source / name) as direct:
        for bam in (actual, direct):
            check(bam.is_bam and bam.header.to_dict().get("HD", {}).get("SO") == "coordinate",
                  f"{name} requires coordinate-sorted BAM with SO:coordinate")
        a, b = actual.header.to_dict(), direct.header.to_dict()
        for key in ("SQ", "RG"):
            check(a.get(key, []) == b.get(key, []), f"{name} {key} header differs")
        check(a.get("SQ"), f"{name} lacks a reference dictionary")
        header = json.dumps([a["SQ"], a.get("RG", [])], sort_keys=True, separators=(",", ":"))
        digest = hashlib.sha256()
        by_reference = {}
        lengths = actual.lengths
        previous = (-1, -1)
        total = mapped = 0
        pairs = zip_longest(actual.fetch(until_eof=True), direct.fetch(until_eof=True))
        for total, (left, right) in enumerate(pairs, 1):
            check(left is not None and right is not None, f"{name} length differs at record {total}")
            encoded = alignment(left)
            check(encoded == alignment(right), f"{name} alignment or typed tags differ at record {total}")
            digest.update(encoded)
            tid, start = left.reference_id, left.reference_start
            placed = 0 <= tid < len(lengths) and 0 <= start < lengths[tid]
            check(placed or (left.is_unmapped and tid == -1 and start == -1),
                  f"{name} has an invalid coordinate at record {total}")
            coordinate = (tid, start) if placed else (len(lengths), -1)
            check(coordinate >= previous, f"{name} is out of coordinate order at record {total}")
            previous = coordinate
            mapped += int(not left.is_unmapped)
            if placed:
                if tid not in by_reference:
                    by_reference[tid] = [hashlib.sha256(), 0]
                by_reference[tid][0].update(encoded)
                by_reference[tid][1] += 1
        verify_index(actual, by_reference, "result " + name)
        verify_index(direct, by_reference, "source " + name)
        return {"alignments": total, "mapped": mapped, "unmapped": total - mapped,
                "references_checked_per_index": len(by_reference),
                "indexed_alignments": sum(group[1] for group in by_reference.values()),
                "sq_rg_sha256": hashlib.sha256(header.encode("ascii")).hexdigest(),
                "alignment_sha256": digest.hexdigest()}


def compare_table(result, source, name, pileup):
    digest = hashlib.sha256()
    rows = 0
    with gzip.open(result / name, "rb") as actual, gzip.open(source / name, "rb") as direct:
        for number, (left, right) in enumerate(zip_longest(actual, direct), 1):
            check(left == right, f"{name} decompressed bytes differ at line {number}")
            digest.update(left)
            fields = left.rstrip(b"\r\n").split(b"\t")
            if pileup:
                if number == 1:
                    check(left.rstrip(b"\r\n") == COUNTS, f"{name} has an unexpected pileup header")
                    continue
                check(len(fields) == 12, f"{name} needs 12 fields at line {number}")
            else:
                if left.startswith((b"#", b"track ", b"browser ")):
                    continue
                if rows == 0 and [f.lower() for f in fields[1:3]] == [b"start", b"end"]:
                    continue
                check(len(fields) >= 3 and fields[1].isdigit() and fields[2].isdigit(),
                      f"{name} needs BED coordinates at line {number}")
            rows += 1
        if pileup:
            check(actual.tell() > 0, f"{name} lacks the pileup header")
    return rows, digest.hexdigest()


def vcf_header(stream):
    version = stream.readline().rstrip(b"\r\n")
    check(re.fullmatch(rb"##fileformat=VCFv[0-9]+\.[0-9]+", version),
          "variants.vcf lacks a VCF version declaration")
    for line in stream:
        if line.startswith(b"##"):
            continue
        columns = line.rstrip(b"\r\n").split(b"\t")
        check(columns[:8] == VCF_COLUMNS, "variants.vcf requires the standard #CHROM header")
        check(len(columns) == 8 or (len(columns) >= 10 and columns[8] == b"FORMAT"
              and all(columns[9:]) and len(set(columns[9:])) == len(columns[9:])),
              "variants.vcf has an invalid FORMAT or sample header")
        return version, columns
    raise Mismatch("variants.vcf lacks the #CHROM header")


def compare_vcf(result, source):
    digest = hashlib.sha256()
    count = 0
    with (result / "variants.vcf").open("rb") as actual, (source / "variants.vcf").open("rb") as direct:
        version, columns = vcf_header(actual)
        check((version, columns) == vcf_header(direct), "VCF version, columns or sample order differ")
        for count, (left, right) in enumerate(zip_longest(actual, direct), 1):
            check(left is not None and right is not None, f"VCF lengths differ at record {count}")
            raw = left.rstrip(b"\r\n")
            check(raw == right.rstrip(b"\r\n"), f"VCF raw fields differ at record {count}")
            fields = raw.split(b"\t")
            check(len(fields) == len(columns) and not raw.startswith(b"#") and fields[1].isdigit()
                  and all(fields), f"Malformed VCF record {count}. Check the header and field counts")
            digest.update(raw + b"\n")
    return count, digest.hexdigest()


def pair_stop(args, pysam):
    """Check the six-alignment control that terminates before any downstream jobs."""
    result, source = args.result, args.source
    for path in result.iterdir():
        check(not path.name.startswith(("filtered.bam", "counts.tsv", "coverage.", "variants.vcf")),
              "The empty pair-filter control must not publish downstream outputs")
    summary = (result / "summary.tsv").read_text(encoding="utf-8-sig").splitlines()
    check(summary and summary[0] == "metric\tvalue" and
          [line for line in summary if line.split("\t", 1)[0] == "kept_pairs"] == ["kept_pairs\t0"],
          "The pair-filter stop requires one kept_pairs value of 0 in summary.tsv")
    check("No pairs passed AS minus XS" in (result / "WARNINGS.md").read_text(encoding="utf-8"),
          "WARNINGS.md does not confirm the pair-filter stop")
    clipped = compare_bam(pysam, result, source, "clipped.bam")
    check(clipped["alignments"] == 6, "This empty pair-filter control requires six clipped alignments")
    with bam_file(pysam, source / "filtered.bam") as bam:
        check(bam.is_bam and bam.header.to_dict().get("HD", {}).get("SO") == "coordinate"
              and bam.check_index() and next(bam.fetch(until_eof=True), None) is None
              and bam.mapped == 0 and bam.unmapped == 0,
              "The direct filtered BAM and its index must be empty and coordinate sorted")
    with gzip.open(source / "counts.tsv.gz", "rb") as stream:
        check(stream.readline().rstrip(b"\r\n") == COUNTS and not stream.read(1),
              "Expected only the pileup header in the direct empty control")
    with gzip.open(source / "coverage.regions.bed.gz", "rb") as stream:
        regions = 0
        for line in stream:
            if line.startswith((b"#", b"track ", b"browser ")):
                continue
            fields = line.rstrip(b"\r\n").split(b"\t")
            if regions == 0 and [f.lower() for f in fields[1:3]] == [b"start", b"end"]:
                continue
            check(len(fields) >= 3 and fields[1].isdigit() and fields[2].isdigit(),
                  "Direct coverage has invalid BED coordinates")
            regions += 1
        check(regions == 1, "Expected one direct coverage region in the empty control")
    with (source / "variants.vcf").open("rb") as stream:
        vcf_header(stream)
        check(not stream.read(1), "Expected a header-only VCF in the direct empty control")
    return {"bams": {"clipped.bam": clipped}, "kept_pairs": 0, "downstream_skipped": True,
            "skipped_outputs": ["filtered.bam", "filtered.bam.bai", "counts.tsv.gz",
                                "coverage.regions.bed.gz", "variants.vcf"],
            "pileup_rows": 0, "coverage_rows": None, "variant_records": 0,
            "source_filtered_alignments": 0, "source_coverage_rows": regions}


def verify(args, pysam):
    check(not os.path.lexists(args.out), "Report destination already exists. Choose a new --out")
    if not args.out.parent.is_dir():
        raise Missing("Create a writable parent directory for --out")
    status_path = args.result / "analysis-status.json"
    if not status_path.is_file():
        raise Missing("Restore analysis-status.json in --result")
    status = json.loads(status_path.read_text(encoding="utf-8-sig"))
    check(isinstance(status, dict) and type(status.get("exit_code")) is int
          and status["exit_code"] == 0 and status.get("status") in ("completed", "NO_RESULT"),
          "Only completed or NO_RESULT runs with exit code 0 are accepted. Check the result warnings")
    warnings = args.result / "WARNINGS.md"
    stopped = status["status"] == "NO_RESULT" and (
        not (args.result / "filtered.bam").is_file() or
        (warnings.is_file() and "No pairs passed AS minus XS" in warnings.read_text(encoding="utf-8")))
    files = (*BAMS, *(name + ".bai" for name in BAMS), "counts.tsv.gz", "coverage.regions.bed.gz", "variants.vcf")
    required = ("clipped.bam", "clipped.bam.bai", "summary.tsv", "WARNINGS.md") if stopped else files
    for label, directory, inputs in (("result", args.result, required), ("source", args.source, files)):
        for name in inputs:
            if not (directory / name).is_file():
                raise Missing(f"Restore {name} in --{label}")
    check(not args.source.samefile(args.result), "Use two distinct run directories")
    report = {"status": "PASS", "analysis_status": status["status"], "pysam": pysam.__version__,
              "python": sys.version.split()[0], "verifier_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    if stopped:
        return {**report, **pair_stop(args, pysam)}
    bams = {name: compare_bam(pysam, args.result, args.source, name) for name in BAMS}
    pileup, counts_hash = compare_table(args.result, args.source, "counts.tsv.gz", True)
    coverage, coverage_hash = compare_table(args.result, args.source, "coverage.regions.bed.gz", False)
    variants, variant_hash = compare_vcf(args.result, args.source)
    return {**report, "bams": bams, "downstream_skipped": False,
            "pileup_rows": pileup, "coverage_rows": coverage, "variant_records": variants,
            "counts_decompressed_sha256": counts_hash, "coverage_decompressed_sha256": coverage_hash,
            "vcf_records_sha256": variant_hash}


class Parser(argparse.ArgumentParser):
    def error(self, message):
        self.exit(2, "FAIL2. Supply --result DIR --source DIR --out NEW.json. See --help.\n")


def main():
    parser = Parser(description=__doc__)
    for name in ("result", "source", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    os.umask(0o077)
    try:
        import pysam
    except (ImportError, OSError):
        pysam = None
    if pysam is None or pysam.__version__ != "0.22.1":
        print("SKIP3. Use Python 3.12 with pysam 0.22.1 if permitted, otherwise skip.", file=sys.stderr)
        return 3
    pysam.set_verbosity(0)  # Keep raw record and sample identifiers out of diagnostics.
    try:
        report = verify(args, pysam)
        with args.out.open("x", encoding="utf-8") as target:
            json.dump(report, target, indent=2, sort_keys=True)
            target.write("\n")
        return 0
    except Missing as problem:
        print(f"SKIP3. {problem} if permitted, otherwise skip.", file=sys.stderr)
        return 3
    except (FileNotFoundError, PermissionError):
        print("SKIP3. Restore readable inputs and a writable report directory or skip.", file=sys.stderr)
        return 3
    except Mismatch as problem:
        print(f"FAIL2. {problem}. Check both runs and retry with a new --out.", file=sys.stderr)
    except (OSError, EOFError, ValueError, TypeError, IndexError, OverflowError, KeyError, RuntimeError,
            zlib.error, struct.error):
        print("FAIL2. Check BAM/BAI integrity, table compression, VCF, result status and free space. "
              "Retry with a new --out.", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
