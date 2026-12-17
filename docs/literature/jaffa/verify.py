"""Compare JAFFA 1.09 prepared tables against pinned R code and an upstream final CSV.

Run from a writable directory. All row-level intermediates are temporary.
"""
import argparse
from collections import Counter
import csv
from decimal import Decimal
import hashlib
import itertools
import json
from pathlib import Path
import subprocess
import tempfile

SOURCES = {
    "make_final_table.R": "99e8212b651447d02cfab77b8f977d88f034e11158328b918ab1cf9134d8ac25",
    "compile_results.R": "5e97d3d19cc431ebabcec1a965876b18808e786f88560c3300bc6f9669ec30b3",
    "jaffa_results.csv": "00147721ad1e348b118057ecee8e3a55f1efc20faf8305b2a9905fe4d4265200",
}
HEADER = ("sample transcript spanning_pairs spanning_reads chrom1 base1 strand1 chrom2 "
          "base2 strand2 gap inframe aligns rearrangement contig_break fusion_genes").split()
FINAL = ("sample,fusion genes,chrom1,base1,strand1,chrom2,base2,strand2,gap (kb),"
         "spanning pairs,spanning reads,inframe,aligns,rearrangement,contig,contig break,"
         "classification,known").split(",")
TEMP = ["sample", "fusion genes", "contig", "contig break"]
SAMPLES = ("SampleA", "SampleB")
REFERENCE = """
stopifnot(Sys.setlocale("LC_COLLATE", "C") == "C")
lines <- readLines("make_final_table.R")
eval(parse(text=lines[c(33,35)]))
gapmin <- 10000
known_table_file <- "known-no-header.tsv"
data <- read.delim("input.tsv", stringsAsFactors=FALSE)
args <- commandArgs(trailingOnly=TRUE)
for (sample_name in unique(data$sample)) {
    result <- data[data$sample == sample_name, -1]
    exclude <- args[1]
    output_file <- paste0(sample_name, "/calls.summary")
    eval(parse(text=lines[262:308]))
}
"""


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def check(condition, message):
    if not condition:
        raise ValueError(message)


def prepare(work, sources):
    for name, expected in SOURCES.items():
        data = (sources / name).read_bytes()
        check(hashlib.sha256(data).hexdigest() == expected, f"Unrecognized source {name}")
        (work / name).write_bytes(data)
    for sample in SAMPLES:
        (work / sample).mkdir()
    (work / "reference.R").write_text(REFERENCE, encoding="utf-8")
    (work / "compile.R").write_text(
        'stopifnot(Sys.setlocale("LC_COLLATE", "C") == "C")\nsource("compile_results.R")\n',
        encoding="utf-8")
    pairs = "B\tA\nE\tF\n"
    (work / "known.tsv").write_text("gene1\tgene2\n" + pairs, encoding="utf-8")
    (work / "known-no-header.tsv").write_text(pairs, encoding="utf-8")

    flags = ("TRUE", "FALSE")
    nullable = flags + ("NA",)
    grid = itertools.product(("-", "0", "1", "2"), range(4), flags, nullable, nullable,
                             ("0", "10", "10.001", "199.999", "200", "Inf"))
    rows = []
    for i, (pair, reads, align, frame, rearrange, gap) in enumerate(grid):
        # Deliberately scramble breakpoint order to test tied ranks after R split().
        base = 1000 + (i * 53) % 1728
        rows.append([SAMPLES[(i // 6) % 2], f"case{i}", pair, reads, "chr1", base,
                     "+", "chr2", 500, "-", gap, frame, align, rearrange, 25,
                     ("A:B", "C:D", "E:F")[i % 3]])

    # Same breakpoint across samples. Exercise gene, count and input-order ties
    # as well as mixed and all-dash support before classification.
    extra = [
        ("SampleA", 801, "C:D", "5", 2, "FALSE"),
        ("SampleA", 801, "A:B", "1", 4, "FALSE"),
        ("SampleA", 801, "A:B", "2", 0, "TRUE"),
        ("SampleA", 801, "A:B", "2", 1, "FALSE"),
        ("SampleB", 801, "A:B", "-", 1, "TRUE"),
        ("SampleB", 801, "A:B", "-", 2, "FALSE"),
        ("SampleB", 802, "C:D", "-", 1, "FALSE"),
        ("SampleB", 802, "C:D", "1", 0, "TRUE"),
    ]
    for i, (sample, base, genes, pair, reads, align) in enumerate(extra):
        rows.append([sample, f"merge{i}", pair, reads, "chr1", base, "+", "chr2", 500,
                     "-", "Inf", "NA", align, "TRUE", 25 + i, genes])
    with (work / "input.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(rows)
    return {"samples": len(SAMPLES), "grid_rows": len(rows) - len(extra),
            "merge_test_rows": len(extra), "input_rows": len(rows)}


def execute(work, command):
    # Keep all diagnostics private. Never export a row or a user-specific path.
    process = subprocess.run(command, cwd=work, capture_output=True, timeout=180)
    check(process.returncode == 0, f"{Path(command[0]).name} exited with code {process.returncode}")


def reference(work, rscript, keep):
    exclude = "NoSupport" if keep == "yes" else "NoSupport,PotentialRegularTranscript"
    execute(work, [rscript, "--vanilla", "reference.R", exclude])
    execute(work, [rscript, "--vanilla", "compile.R", "ref-" + keep,
                   *(sample + "/calls.summary" for sample in SAMPLES)])
    return work / ("ref-" + keep + ".csv")


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        check(reader.fieldnames == FINAL, "Unexpected JAFFA column names or order")
        rows = list(reader)
    check(rows and all(None not in r and None not in r.values() for r in rows),
          "Empty or malformed final table")
    return rows


def read_temp(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE))


def compare(reference_csv, out, audit=False):
    expected = read_csv(reference_csv)
    actual = read_csv(out / "jaffa_results.csv")
    check(len(expected) == len(actual), f"Expected {len(expected)} rows, got {len(actual)}")
    for number, (ref, got) in enumerate(zip(expected, actual), 1):
        for column in FINAL:
            left, right = ref[column], got[column]
            if column == "gap (kb)":
                left, right = Decimal(left), Decimal(right)
            check(left == right, f"Mismatch at row {number}, column {column}")

    temp = [[row[name] for name in TEMP] for row in expected]
    if not audit:
        check(temp == read_temp(reference_csv.with_suffix(".temp")), "R temporary table mismatch")
    check(temp == read_temp(out / "jaffa_results.temp"), "Java temporary table mismatch")
    return {"rows": len(expected), "csv_fields_checked": len(expected) * len(FINAL),
            "temp_fields_checked": len(expected) * len(TEMP),
            "classification": dict(Counter(r["classification"] for r in expected)),
            "known": dict(Counter(r["known"] for r in expected))}


def verify(args):
    jar_hash = sha(args.jar)
    summary = {"jar_sha256": jar_hash, "sources_sha256": SOURCES, "report": {}}
    cli = [args.java, "-jar", args.jar, "jaffa"]
    with tempfile.TemporaryDirectory(prefix="jaffa-verify-", dir=Path.cwd()) as tmp:
        work = Path(tmp)
        summary["synthetic"] = prepare(work, args.sources)
        for keep in ("no", "yes"):
            ref = reference(work, args.rscript, keep)
            dest = "report-" + keep
            execute(work, [*cli, "report", "--no-config", "--input", "input.tsv",
                           "--out", dest, "--known", "known.tsv", "--keep-regular", keep])
            summary["report"]["keep_regular_" + keep] = compare(ref, work / dest)
        original = work / "jaffa_results.csv"
        check(len(read_csv(original)) == 491, "Unexpected upstream audit size")
        execute(work, [*cli, "audit", "--input", original.name, "--out", "audit",
                       "--no-config"])
        check(sha(original) == SOURCES[original.name], "Upstream CSV changed during audit")
        summary["audit"] = compare(original, work / "audit", audit=True)
    check(sha(args.jar) == jar_hash, "JAR changed during verification")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "rscript", "sources", "out"):
        parser.add_argument("--" + name, required=True, type=lambda arg: Path(arg).resolve())
    args = parser.parse_args()
    if args.out.exists() or not args.out.parent.is_dir():
        parser.error("--out must be a new file in an existing directory")
    summary = verify(args)
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(summary, stream, indent=2, sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    main()
