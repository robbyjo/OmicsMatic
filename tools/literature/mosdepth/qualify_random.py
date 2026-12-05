#!/usr/bin/env python3
"""Compare native coverage, regions and CSI lookups against mosdepth on seeded alignments."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import random
import re
import subprocess
import tempfile

EDITIONS = ("0.3.3", "0.3.5", "0.3.11")
LENGTHS = {"testA": 65013, "filtered": 2191, "empty": 839, "testB": 41651}
SEED = 318929


def run(args):
    result = subprocess.run([str(a) for a in args], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if result.returncode:
        raise RuntimeError(f"{args[0]} exited {result.returncode}: {result.stderr[-1800:].decode(errors='replace')}")
    return result.stdout


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def make_inputs(work):
    rng = random.Random(SEED)
    ref = work / "synthetic.fa"
    sam = work / "synthetic.sam"
    bed = work / "regions.bed"
    bam = work / "reads.bam"
    cram = work / "reads.cram"
    with ref.open("w") as out:
        for contig, length in LENGTHS.items():
            print(">" + contig, file=out)
            seq = ("ACGT" * (length // 4 + 1))[:length]
            for start in range(0, length, 60):
                print(seq[start:start + 60], file=out)
    run(["samtools", "faidx", ref])
    count = 0
    with sam.open("w") as out:
        print("@HD\tVN:1.6\tSO:unsorted", file=out)
        for contig, length in LENGTHS.items():
            print(f"@SQ\tSN:{contig}\tLN:{length}", file=out)
        print("@RG\tID:sim\tSM:sim", file=out)

        def row(name, flag, contig, pos, quality, cigar, mate="*", mpos=0, tlen=0):
            nonlocal count
            length = sum(int(n) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar) if op in "MIS=X")
            fields = [name, flag, contig, pos, quality, cigar, mate, mpos, tlen,
                      "A" * length, "I" * length, "RG:Z:sim"]
            print(*fields, sep="\t", file=out)
            count += 1

        cigars = ["30M", "5S21M4S", "6M3I12M", "13M5D12M", "10M25N12M",
                  "6=2X10=", "3H8M1I5M", "4M2D5M3I10M"]
        for contig in ("testA", "testB"):
            for i in range(1400):
                row(f"{contig}_s{i}", rng.choice([0, 0, 0, 16, 256, 512, 1024, 2048]),
                    contig, rng.randint(1, LENGTHS[contig] - 110), rng.choice([0, 10, 20, 40, 60]),
                    rng.choice(cigars))
            for i in range(450):
                pos = rng.randint(1, LENGTHS[contig] - 180)
                delta = rng.choice([0, 4, 17, 24, 37, 88])
                first, last = rng.choice(cigars), rng.choice(cigars)
                ref_span = lambda c: sum(int(n) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", c) if op in "MDN=X")
                span = max(ref_span(first), delta + ref_span(last))
                row(f"{contig}_p{i}", 99, contig, pos, 60, first, "=", pos + delta, span)
                row(f"{contig}_p{i}", 147, contig, pos + delta, 60, last, "=", pos, -span)
        row("duplicate_only", 1024, "filtered", 20, 60, "30M")
    run(["samtools", "sort", "--no-PG", "-o", bam, sam])
    run(["samtools", "index", bam])
    run(["samtools", "view", "--no-PG", "-O", "CRAM,version=3.0", "-T", ref, "-o", cram, bam])
    run(["samtools", "index", cram])
    intervals = 0
    with bed.open("w") as out:
        for contig, length in LENGTHS.items():
            edges = [(0, 1), (0, length), (length - 1, length)]
            for _ in range(75):
                a = rng.randrange(length)
                edges.append((a, min(length, a + rng.choice([1, 2, 9, 31, 500, 1200]))))
            for a, b in sorted(edges):
                print(contig, a, b, f"target_{intervals}", sep="\t", file=out)
                intervals += 1
    return ref, bed, bam, cram, count, intervals


def compare_file(original, native, queries):
    with gzip.open(original, "rb") as a, gzip.open(native, "rb") as b:
        left, right = a.read(), b.read()
    if left != right:
        lrows, rrows = left.splitlines(), right.splitlines()
        i = next((i for i, pair in enumerate(zip(lrows, rrows)) if pair[0] != pair[1]), min(len(lrows), len(rrows)))
        raise ValueError(f"{native.name}: first discrepancy at row {i + 1}: {lrows[i:i+1]} vs {rrows[i:i+1]}")
    if not Path(str(native) + ".csi").is_file():
        raise ValueError(f"No native CSI for {native.name}")
    names = run(["tabix", "-l", original])
    if names != run(["tabix", "-l", native]):
        raise ValueError(f"Indexed sequence names differ for {native.name}")
    present = set(names.decode().splitlines())
    checked = 0
    upstream_header_errors = 0
    upstream_index_differences = []
    rows = [line for line in left.splitlines(keepends=True) if not line.startswith(b"#")]
    for query in queries:
        if query.split(":")[0] not in present:
            continue
        chrom, coords = query.split(":")
        one, last = map(int, coords.split("-"))
        expected = []
        for row in rows:
            c, start, end, *_ = row.split(b"\t", 3)
            if c.decode() == chrom and int(start) < last and int(end) > one - 1:
                expected.append(row)
        expected = b"".join(expected)
        if expected != run(["tabix", native, query]):
            raise ValueError(f"Native CSI lookup disagrees with the original BED scan: {native.name} {query}")
        lookup = subprocess.run(["tabix", str(original), query], capture_output=True)
        if lookup.returncode == 0:
            if lookup.stdout != expected:
                upstream_index_differences.append({
                    "query": query, "source_index_row_count": len(lookup.stdout.splitlines()),
                    "source_bed_scan_row_count": len(expected.splitlines()),
                    "source_index_sha256": hashlib.sha256(lookup.stdout).hexdigest(),
                    "source_bed_scan_sha256": hashlib.sha256(expected).hexdigest()})
        elif original.name.endswith(".thresholds.bed.gz") and b"Failed to parse TBX_GENERIC" in lookup.stderr and b"#chrom" in lookup.stderr:
            upstream_header_errors += 1
        else:
            raise ValueError(f"Original CSI read failed: {original.name} {lookup.stderr[-500:]}")
        checked += 1
    return {"rows": len(left.splitlines()), "decoded_sha256": hashlib.sha256(left).hexdigest(),
            "native_htslib_queries_matched_to_source_rows": checked,
            "upstream_index_threshold_header_errors": upstream_header_errors,
            "upstream_index_vs_bed_scan_differences": upstream_index_differences}


def compare(args, work):
    ref, bed, bam, cram, reads, intervals = make_inputs(work)
    profiles = {
        "bam-mean": (bam, ["--by",bed,"--thresholds","0,1,4,10"],
                      ["--bed",bed,"--thresholds","0,1,4,10"], ("per-base", "regions", "thresholds")),
        "cram-median-mapq": (cram, ["--fasta",ref,"--by",bed,"--use-median","--mapq","20"],
                               ["--reference",ref,"--bed",bed,"--stat","median","--mapq","20"], ("per-base", "regions")),
        "fast-window": (bam, ["--by","500","--fast-mode","--no-per-base","--use-median"],
                         ["--window","500","--fast-mode","true","--per-base","false","--stat","median"], ("regions",))
    }
    queries = ["testA:1-10","testA:165-201","testA:16384-16385","testA:32765-32999","testA:50101-55004",
               "testA:65013-65013","filtered:1-500","empty:4-10","testB:100-31000","testB:41650-41651"]
    out = {"fixture": "constructed mixed alignments on artificial contigs", "seed": SEED,
           "sam_sha256": sha(work/"synthetic.sam"), "bed_sha256": sha(bed), "alignments": reads,
           "regions": intervals, "jar_sha256": sha(args.jar), "versions": {}}
    for release, binary in zip(EDITIONS, args.executables):
        if release not in run([binary, "--version"]).decode():
            raise ValueError(f"Unexpected original mosdepth version: {release}")
        result = {"executable_sha256": sha(binary), "profiles": {}}
        for name, (alignment, upstream, java, tracks) in profiles.items():
            case = work / (release + "_" + name)
            case.mkdir()
            prefix = case / "upstream"
            native = case / "native"
            run([binary, *upstream, prefix, alignment])
            run(["java","-jar",args.jar,"mosdepth","coverage","--bam",alignment,"--version",release,"--out",native,*java])
            checked = {}
            for kind in tracks:
                checked[kind] = compare_file(Path(f"{prefix}.{kind}.bed.gz"),
                                             native/"results"/(kind + ".bed.gz"), queries)
            result["profiles"][name] = checked
        out["versions"][release] = result
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--executables", required=True, nargs=3, type=Path, metavar=("V033", "V035", "V0311"))
    parser.add_argument("--temp-parent", required=True, type=Path)
    parser.add_argument("--report", required=True, type=Path)
    options = parser.parse_args()
    with tempfile.TemporaryDirectory(dir=options.temp_parent) as directory:
        report = compare(options, Path(directory))
    with options.report.open("x", encoding="utf-8") as dest:
        json.dump(report, dest, indent=2)
        dest.write("\n")
