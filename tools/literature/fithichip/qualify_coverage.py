"""Compare native FitHiChIP coverage and bias with the two pinned original R stages.

Prepare uses the upstream hg19 TestData pair and peak files. Original and packaged
also accept an independently supplied study locus with joined, sizes and peaks files.
Run each mode in the same private staging directory, choosing a fresh run name per case.
"""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
from itertools import zip_longest
import json
import math
import os
from pathlib import Path
import subprocess


SOURCE_SHA = {
    "CoverageBin.r": "14f221367ad8323fca12cdd006f647c2ddc5baa796f4f58ef88f24bf44336c90",
    "BiasCalc.r": "af1e819fcb5a747f837e0010f444d1ae9cb093e04ac860e73f18aa35ad7a147d",
}
HEADER = ["Chr", "Start", "End", "Coverage", "IsPeak"]


def digest(path):
    with path.open("rb") as file:
        h = hashlib.sha256()
        for block in iter(lambda: file.read(1024 * 1024), b""):
            h.update(block)
        return h.hexdigest()


def write_report(path, report):
    with path.open("x", encoding="utf-8") as file:
        json.dump(report, file, indent=2, allow_nan=False)
        file.write("\n")


def run(args):
    subprocess.run([str(x) for x in args], check=True, env=dict(os.environ, LC_ALL="C"))


def prepare(args):
    data = args.upstream / "TestData"
    sizes = {chrom: int(size) for chrom, size in csv.reader(
        (data / "chrom_hg19.sizes").read_text().splitlines(), delimiter="\t")}
    pairs = data / "Sample_ValidPairs.txt.gz"
    count = Counter()
    stats = Counter()
    with gzip.open(pairs, "rt") as source:
        for row in csv.reader(source, delimiter="\t"):
            stats["valid_pairs"] += 1
            chrom, p1, chrom2, p2 = row[1], int(row[2]), row[4], int(row[5])
            if chrom != chrom2:
                stats["trans"] += 1
                continue
            if not (1 <= p1 <= sizes[chrom] and 1 <= p2 <= sizes[chrom]):
                raise ValueError("Pair coordinate outside hg19")
            # HiC-Pro validPairs coordinates are 1-based; output pixels use half-open bins.
            a, b = sorted(((p1 - 1) // args.resolution, (p2 - 1) // args.resolution))
            count[chrom, a, b] += 1
            stats["cis"] += 1
            if a == b:
                stats["diagonal_pairs"] += 1
    with args.contacts.open("x", encoding="utf-8", newline="") as file:
        writer = csv.writer(file, delimiter="\t", lineterminator="\n")
        writer.writerow(("chrom1","start1","end1","chrom2","start2","end2","count"))
        for (chrom, a, b), n in sorted(count.items()):
            a *= args.resolution
            b *= args.resolution
            writer.writerow((chrom,a,min(a + args.resolution,sizes[chrom]),
                             chrom,b,min(b + args.resolution,sizes[chrom]),n))
    write_report(args.stage / "input.json", {
        "source": "ay-lab/FitHiChIP TestData Sample_ValidPairs.txt.gz", "raw_sha256": digest(pairs),
        "resolution": args.resolution, "contact_rows": len(count), "pair_counts": stats,
        "joined_sha256": digest(args.contacts), "test_data": "upstream human hg19 example"
    })


def original(args):
    directory = args.stage / "original"
    directory.mkdir()
    for name, expected in SOURCE_SHA.items():
        if digest(args.upstream / "src" / name) != expected:
            raise ValueError("Upstream source digest differs: " + name)
    coverage = directory / "coverage.tsv"
    common = ["Rscript", "--vanilla"]
    run(common + [args.upstream / "src/CoverageBin.r", "--InpFile", args.contacts, "--BinSize",
                  args.resolution, "--ChrSizeFile", args.sizes, "--PeakFile", args.peaks, "--OutFile", coverage])
    run(common + [args.upstream / "src/BiasCalc.r", "--CoverageFile", coverage,
                  "--OutFile", directory / "coverage-bias.tsv"])


def compare(args):
    result = {}
    for name, header in [("coverage.tsv", HEADER), ("coverage-bias.tsv", HEADER + ["Bias"])]:
        reference = args.stage / "original" / name
        produced = args.output / name
        last_key = None
        seen_chromosomes = set()
        rows = 0
        worst = 0.0
        states = Counter()
        with reference.open() as left, produced.open() as right:
            a, b = (csv.reader(f, delimiter="\t") for f in (left,right))
            if next(a) != header or next(b) != header:
                raise ValueError("Unexpected header in " + name)
            # The original is run under LC_ALL=C so chromosome and bin order must match exactly.
            for x, y in zip_longest(a, b):
                if x is None or y is None or x[:5] != y[:5]:
                    raise ValueError(f"Coverage/peak mismatch in {name}, row {rows + 1}: {x} / {y}")
                chrom = x[0]
                seen_chromosomes.add(chrom)
                key = chrom, int(x[1])
                if last_key is not None and key <= last_key:
                    raise ValueError("Repeated or unordered genomic bin " + str(key))
                last_key = key
                states["peak" if x[4] == "1" else "nonpeak"] += 1
                if int(x[3]) == 0:
                    states["zero_coverage"] += 1
                if len(header) == 6:
                    v, w = float(x[5]), float(y[5])
                    if not math.isclose(v, w, rel_tol=1e-12, abs_tol=1e-14):
                        raise ValueError(f"Bias mismatch in {name}, row {rows + 1}: {v} / {w}")
                    worst = max(worst, abs(v - w))
                rows += 1
        if not rows:
            raise ValueError("No bins compared")
        result[name] = dict(rows=rows, chromosomes=len(seen_chromosomes), counts=dict(states),
                            max_abs_bias_difference=worst, original_sha256=digest(reference),
                            packaged_sha256=digest(produced))
    write_report(args.report, dict(status="PASS", java_jar_sha256=digest(args.jar),
                                   original_source_sha256=SOURCE_SHA,
                                   input_hashes={n: digest(getattr(args, n)) for n in ("contacts","sizes","peaks")},
                                   packaged_input="Cooler" if args.map else "joined",
                                   map_sha256=digest(Path(args.map.split("::",1)[0])) if args.map else None,
                                   resolution=args.resolution, tables=result))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["prepare","original","packaged"])
    p.add_argument("--stage", type=Path, required=True)
    p.add_argument("--upstream", type=Path, required=True)
    p.add_argument("--resolution", type=int, default=5000)
    p.add_argument("--contacts", type=Path)
    p.add_argument("--sizes", type=Path)
    p.add_argument("--peaks", type=Path)
    p.add_argument("--jar", type=Path)
    p.add_argument("--java", default="java")
    p.add_argument("--map", help="Use a .cool/.mcool instead of the joined reference input for the Java run")
    p.add_argument("--report", type=Path)
    p.add_argument("--output", type=Path, help="New packaged output directory for this build")
    args = p.parse_args()
    args.stage.mkdir(parents=True, exist_ok=True)
    args.contacts = args.contacts or args.stage / "joined.tsv"
    args.sizes = args.sizes or args.upstream / "TestData/chrom_hg19.sizes"
    args.peaks = args.peaks or args.upstream / "TestData/Sample.Peaks.gz"
    if args.mode == "prepare":
        prepare(args)
    elif args.mode == "original":
        original(args)
    else:
        if not args.jar or not args.report:
            p.error("packaged requires --jar and --report")
        args.output = args.output or args.stage / "packaged"
        selection = ["--map", args.map] if args.map else ["--interactions", args.contacts]
        run([args.java, "-jar", args.jar, "fit-hichip", "coverage-bias", *selection,
             "--chrom-sizes", args.sizes, "--peaks", args.peaks, "--resolution", args.resolution,
             "--out", args.output])
        compare(args)


if __name__ == "__main__":
    main()
