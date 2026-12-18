# SPDX-License-Identifier: GPL-3.0-or-later
"""Check CoverM genome mean against the original Linux release using the tagged test data."""
import argparse
import collections
import csv
import hashlib
import io
import json
import math
import statistics
import struct
import subprocess
import tempfile
from pathlib import Path

SOURCES = Path(__file__).with_name("sources.json")
PINS = json.loads(SOURCES.read_text(encoding="utf8"))


def require(ok, why):
    if not ok:
        raise ValueError(why)


def sha(file):
    with file.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def execute(cmd, expected=0, data=None):
    run = subprocess.run(cmd, capture_output=True, timeout=150, input=data)
    require(run.returncode == expected, (cmd, run.returncode, run.stderr[-800:]))
    return run


def audit(file):
    require(sha(file) == PINS["study"]["sha256"], "Unexpected P054 comparison table")
    with file.open(encoding="utf8", newline="") as stream:
        table = list(csv.DictReader(stream, delimiter="\t"))
    values = [float(r["cov"]) for r in table]
    classes = collections.Counter(r["MAG_status"] for r in table)
    clusters = len(set(r["secondary_cluster"] for r in table))
    require(len(set(r["bin"] for r in table)) == len(values) == 19253, "P054 bins")
    require(classes == {"MQ": 18564, "HQ": 689} and clusters == 5518, "P054 groups")
    require(all(math.isfinite(v) and v >= 0 for v in values), "Invalid published cov")
    return dict(count=len(values), groups=classes, secondary_clusters=clusters, minimum=min(values),
                median=statistics.median(values), maximum=max(values), zeros=values.count(0),
                use="Descriptive only. Original BAM inputs and coverage options are unconfirmed.")


def controls(dest, samtools):
    # Unseen and seen short references, the 2E boundary, flags and overlapping blocks.
    lengths = [("a", 250), ("b", 100), ("c", 250), ("d", 100), ("e", 150),
               ("f", 250), ("g", 250), ("h", 250), ("i", 250), ("j", 250)]
    rows = ["@HD\tVN:1.6\tSO:coordinate"] + [f"@SQ\tSN:{name}\tLN:{size}" for name, size in lengths]
    for i, (ref, start, flag, cigar, nm) in enumerate([
            ("a", 76, 0, "10M", 0), ("c", 76, 0, "10M", 0), ("d", 1, 0, "10M", 0),
            ("f", 76, 0, "6M", 0), ("f", 78, 0, "6M", 0),
            ("g", 76, 1024, "10M", 0), ("g", 86, 512, "10M", 0),
            ("g", 96, 2048, "10M", 0), ("g", 106, 256, "10M", 0),
            ("h", 76, 0, "1S2=1X2D1I2M3N3M", 4), ("h", 82, 0, "10M", 0),
            ("i", 74, 0, "10M", 0), ("i", 174, 0, "10M", 0)]):
        length = 6 if cigar == "6M" else 10
        rows.append(f"r{i}\t{flag}\t{ref}\t{start}\t60\t{cigar}\t*\t0\t0\t{'A' * length}\t{'I' * length}\tNM:i:{nm}")
    dest.write_bytes(execute([samtools, "view", "--no-PG", "-b", "-"],
                             data=("\n".join(rows) + "\n").encode()).stdout)


def read_table(data):
    table = list(csv.reader(io.StringIO(data.decode("utf8")), delimiter="\t"))
    require(table and table[0][0] == "Genome" and len(table) > 1, "Missing genome results")
    require(len(table) == len(set(row[0] for row in table)), "Duplicate genomes")
    require(all(len(row) == len(table[0]) for row in table), "Unequal table widths")
    return table


def f32(value):
    v = float(value)
    require(math.isfinite(v) and v >= 0, "Invalid coverage")
    return struct.pack("<f", v)


def compare(expected, observed):
    ref, actual = read_table(expected), read_table(observed)
    require(ref[0] == actual[0] and len(ref) == len(actual), "Different matrix dimensions or header")
    values = []
    for x, y in zip(ref[1:], actual[1:]):
        require(x[0] == y[0], ("Genome order", x[0], y[0]))
        for first, second in zip(x[1:], y[1:]):
            require(f32(first) == f32(second), (x[0], first, second))
            values.append(float(first))
    return dict(rows=len(ref) - 1, cells=len(values), nonzero=sum(v > 0 for v in values),
                direct_sha256=hashlib.sha256(expected).hexdigest(),
                java_sha256=hashlib.sha256(observed).hexdigest())


def validate(args, work):
    require(sha(args.coverm) == PINS["caller"]["binary_sha256"], "Unexpected CoverM executable")
    require(execute([args.coverm, "--version"]).stdout.strip() == b"coverm 0.6.1", "Wrong release")
    fixtures = {}
    for item in PINS["fixtures"]:
        file = args.bams / Path(item["path"]).name
        require(sha(file) == item["sha256"] and file.stat().st_size == item["size"], file)
        fixtures[file.name] = file
    require(len(fixtures) == 24, "Missing fixture")
    report = dict(jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)),
                  sources_sha256=sha(SOURCES), release=PINS["caller"]["tag"],
                  samtools=execute([args.samtools, "--version"]).stdout.splitlines()[0].decode(),
                  fixtures=len(fixtures), comparisons={}, rejected={})
    if args.study:
        report["study"] = audit(args.study)

    def run_java(name, options, code=0, message=b""):
        out = work / name
        result = execute([args.java, "-XX:ActiveProcessorCount=1", "-Xmx900m", "-jar", args.jar,
                          "coverm", "genome", "-m", "mean", *options, "--out", out,
                          "--no-log", "--no-config"], code)
        require(message in result.stderr, (name, message, result.stderr[-500:]))
        if code:
            require(not out.exists() and f"{'SKIP' if code == 3 else 'FAIL'}{code}".encode()
                    in result.stderr, name)
            report["rejected"][name] = code
        else:
            require(json.loads((out / "analysis-status.json").read_bytes())["status"] == "completed", name)
            return (out / "coverage.tsv").read_bytes()

    def check(name, bams, options, message=b""):
        direct = execute([args.coverm, "genome", "-m", "mean", "-b", *bams, *options]).stdout
        if len(bams) == 1:
            java_input = ["--bam", bams[0]]
        else:
            samples = work / f"{name}.tsv"
            samples.write_text("sample\tbam\n" + "".join(f"{b.stem}\t{b.resolve()}\n" for b in bams),
                               encoding="utf8")
            java_input = ["--samples", samples]
        actual = run_java(name, [*java_input, *options], message=message)
        report["comparisons"][name] = compare(direct, actual)

    single = ["--single-genome"]
    for name, file in sorted(fixtures.items()):
        if name.startswith("k141_"):
            run_java("bounds-" + name, ["--bam", file, *single], 2, b"INVALID_ALIGNMENT_START")
            continue
        if name in PINS["sort_copies"]:
            run_java("order-" + name, ["--bam", file, *single], 2, b"coordinate")
            sorted_file = work / name
            execute([args.samtools, "sort", "--no-PG", "-o", sorted_file, file])
            check("sorted-" + name, [sorted_file], single)
        else:
            check("original-" + name, [file], ["--separator", "="] if name == "eg2.bam" else single)
    check("prefix-zero", [fixtures["eg2.bam"]], ["--separator", "=", "--min-covered-fraction", "0"])
    check("proper", [fixtures["1.bam"]], [*single, "--proper-pairs-only", "--contig-end-exclusion", "0"])
    pair = [fixtures["2seqs.reads_for_seq" + i + ".bam"] for i in ("1", "2")]
    mapping = work / "map.tsv"
    mapping.write_text("G2\tseq2\nG1\tseq1\nG3\tabsent\n", encoding="utf8")
    check("multiple", pair, ["--genome-definition", mapping], b"missing from BAM header")
    mapping.write_text("G1\tseq1\n", encoding="utf8")
    check("unassigned", [fixtures["2seqs.bad_read.1.bam"]], ["--genome-definition", mapping],
          b"unassigned BAM")
    edge = work / "edge.bam"
    controls(edge, args.samtools)
    mapping.write_text("A\ta\nA\tb\nB\tc\nB\td\nB\te\nC\tf\nD\tg\nE\th\nF\ti\nZ\tj\n", encoding="utf8")
    for fraction in ("10", "0.1", "1", "0", "0.99", "100"):
        check("edges-" + fraction, [edge], ["--genome-definition", mapping,
                                            "--min-covered-fraction", fraction])
    run_java("absent", ["--bam", work / "absent.bam", *single], 3, b"WARNING")
    run_java("threshold", ["--bam", edge, *single, "--min-covered-fraction", "NaN"], 2, b"ERROR")
    mapping.write_text("G\ta\nH\ta\n", encoding="utf8")
    run_java("conflict", ["--bam", edge, "--genome-definition", mapping], 2, b"Conflicting")
    report["cells"] = sum(v["cells"] for v in report["comparisons"].values())
    report["nonzero"] = sum(v["nonzero"] for v in report["comparisons"].values())
    report["status"] = "verified"
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--coverm", required=True, type=Path)
    parser.add_argument("--bams", required=True, type=Path, help="Original test files in one directory")
    parser.add_argument("--java", default="java")
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--study", type=Path, help="Optional published table for a separate descriptive check")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="coverm-check-") as name:
        result = validate(args, Path(name))
    with args.out.open("x", encoding="utf8") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
    print(f"Verified {len(result['comparisons'])} matrices and {result['cells']} coverage values.")


if __name__ == "__main__":
    main()
