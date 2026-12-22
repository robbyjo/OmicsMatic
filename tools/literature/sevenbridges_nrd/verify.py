#!/usr/bin/env python3
"""R047 report reconstruction checks using public bcftools 1.9 fixtures and artificial controls."""
import argparse
import csv
import hashlib
import itertools
import json
import subprocess
from decimal import Decimal, localcontext
from pathlib import Path
from tempfile import TemporaryDirectory


def require(ok, why):
    if not ok:
        raise ValueError(why)


def synthetic(chrom, side):
    # Unequal chromosome sizes. Only the first 50 calls contribute to 'edge'.
    # 'below' adds 4951 more sites with 99 disagreements, 'zero' has no evidence.
    size = {"1": 1, "2": 49, "3": 4951}[chrom]
    for i in range(size):
        edge = ("0/0" if side and chrom == "1" else "0/1") if chrom != "3" else "./."
        below = "0/0" if side and (chrom == "1" or (chrom == "3" and i < 99)) else "0/1"
        alt = "T" if side and chrom == "1" else "C"
        yield alt, "." if i % 2 else "PASS", edge, below, "0/0", "./."
    for a, b in itertools.product(["0/0", "0/1", "1/1", "1/2", "./."], repeat=2):
        for alt in ["C,G", "AC,AG"]:
            yield alt, "PASS", "./.", "./.", "./.", b if side else a
    yield "C", "Low", ("1/1" if side else "0/0"), "1/1", "1/1", "1/1"
    yield "AG", "PASS", ("1/1" if side else "0/0"), "0/1", "./.", "1/1"
    yield "G", "PASS", "./.", "./.", "./.", ("0" if side else "1")


def generate(source, out, bcftools):
    version = subprocess.check_output([bcftools, "--version"], text=True).splitlines()
    require(version[:2] == ["bcftools 1.9", "Using htslib 1.9"], version[:2])
    out.mkdir()
    with TemporaryDirectory(dir=out) as tmp:
        t = Path(tmp)

        def index(name, data):
            path = t / (name + ".vcf.gz")
            with path.open("wb") as f:
                subprocess.run(["bgzip", "-c"], input=data, stdout=f, check=True)
            subprocess.run(["tabix", "-p", "vcf", path], check=True)
            return path.name

        def stats(name, args, files):
            data = subprocess.check_output([bcftools, "stats", *args, *files], cwd=t)
            (out / name).write_bytes(data)

        files = [index(c, (source / ("stats." + c + ".vcf")).read_bytes()) for c in "ab"]
        stats("all.stats", ["-s", "-"], files)
        stats("B.stats", ["-s", "B"], files)
        fasta = t / "control.fa"
        fasta.write_text("".join(">" + c + "\n" + "A" * 6000 + "\n" for c in "123"))
        subprocess.run(["samtools", "faidx", fasta], check=True)
        header = ('##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                  '##FILTER=<ID=Low,Description="Excluded control">\n'
                  + "".join("##contig=<ID=" + c + ",length=6000>\n" for c in "123")
                  + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tedge\tbelow\tzero\tgrid\n")
        for chroms in ["1", "2", "3", "123"]:
            files = []
            for side in (0, 1):
                data = header + "".join(
                    "\t".join([c, str(i), ".", "A", alt, ".", filt, ".", "GT", *samples]) + "\n"
                    for c in chroms for i, (alt, filt, *samples) in enumerate(synthetic(c, side), 1))
                files.append(index(chroms + str(side), data.encode()))
            stats(chroms + ".stats", ["--collapse", "snps", "--apply-filters", ".,PASS",
                                      "-s", "-", "--verbose", "--fasta-ref", fasta.name], files)
    (out / "version.txt").write_text("\n".join(version[:2]) + "\n")
    (out / "reports.tsv").write_text("chromosome\treport\n1\t1.stats\n2\t2.stats\n3\t3.stats\n")
    (out / "metrics.tsv").write_text(
        "sample\tfreemix\tdouble_error_fraction\tcoverage_15x\tproper_pairs\tmin_length\tnrd\n"
        + "".join(s + "\t0\t-\t1\t1\t101\t-\n" for s in ("edge", "below", "zero", "grid"))
        + "topup\t0\t-\t0.94\t1\t101\t-\n")


PUBLIC = {
    "stats.a.vcf": "ddb75191e841f6c8f4a95be39b1ff229649771f51d6c62b1bfe580ac7b99c0a8",
    "stats.b.vcf": "f865b9ccf08ed7e673afd4697df4b4ca4fabcda50053559b7e19ba3b127d8e5d",
    "stats.chk": "1937077eb92cc73415746724a8593efd6899e8418de3049da64fc59d6d95189d",
    "stats.B.chk": "655e3a3acb555efa1d1adda62d68d5242d17d59b2f85ea1b8eed5b2dce58df0b",
}
STATES = ("RR", "RA", "AA", "ALT_ALT", "MISSING")
STATS = "type match_RR match_RA match_AA mismatch_RR mismatch_RA mismatch_AA discordant informative nrd_fraction source_percent source_r2"
MATRIX = "sample scope chromosome type " + " ".join(a + "_to_" + b for a in STATES for b in STATES)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.reader(f, delimiter="\t"))


def compare(path, header, expected):
    actual = read(path)
    require(actual and actual[0] == header.split(), f"Header differs in {path}")
    require(len(actual) == len(expected) + 1 and sorted(actual[1:]) == sorted(expected), f"Values differ in {path}")


def extract(file):
    stats, tables = {}, {}
    for row in read(file):
        if row and row[0] in ("GCsS", "GCiS"):
            key = (row[2], "SNP" if row[0] == "GCsS" else "INDEL")
            require(key not in stats and row[1] == "2" and len(row) == 11, key)
            stats[key] = row[3:]
        elif row and row[0] in ("GCTs", "GCTi"):
            key = (row[1], "SNP" if row[0] == "GCTs" else "INDEL")
            require(key not in tables and len(row) == 27, key)
            tables[key] = row[2:]
    require(stats and stats.keys() == tables.keys(), file)
    return stats, tables


def check_reports(folder, per_chrom, combined, expected_samples):
    chrom_rows, pooled, matrix, sources = [], [], [], []
    for i, (label, path) in enumerate([*per_chrom.items(), ("-", combined)], 2):
        stats, tables = extract(path)
        require(set(stats) == set(itertools.product(expected_samples, ["SNP", "INDEL"])), path)
        is_pool = label == "-"
        if not is_pool:
            sources.append([str(i), label, str(len(expected_samples)), sha(path)])
        for (sample, kind), data in stats.items():
            wrong = sum(map(int, data[4:7]))
            informative = wrong + int(data[2]) + int(data[3])
            with localcontext() as c:
                c.prec = 34
                fraction = format(Decimal(wrong) / informative, "f") if informative else "-"
            fields = [kind, *data[1:7], str(wrong), str(informative), fraction]
            if is_pool:
                pooled.append([sample, str(len(per_chrom)), *fields, "-", "-"])
            else:
                chrom_rows.append([sample, label, *fields, data[0], data[-1]])
            matrix.append([sample, "pooled" if is_pool else "chromosome", label, kind, *tables[sample, kind]])
    compare(folder / "chromosomes.tsv", "sample chromosome " + STATS, chrom_rows)
    compare(folder / "samples.tsv", "sample chromosomes " + STATS, pooled)
    compare(folder / "concordance.tsv", MATRIX, matrix)
    compare(folder / "sources.tsv", "line chromosome samples sha256", sources)
    return dict(sample_classes=len(pooled), chromosome_classes=len(chrom_rows), cells=len(matrix) * 25)


def check(args):
    out, controls = args.out, args.controls
    require((controls / "version.txt").read_text().splitlines() == ["bcftools 1.9", "Using htslib 1.9"], "Version")
    out.mkdir()
    result = dict(bcftools="1.9", htslib="1.9", public=PUBLIC, hosted_execution=False)

    def run(name, manifest, extra=()):
        folder = out / name
        subprocess.run([args.java, "-jar", args.jar, "seven-bridges-qc", "nrd", "--input", manifest,
                        "--out", folder, "--no-config", "--no-log", *extra], check=True, capture_output=True)
        require(json.loads((folder / "analysis-status.json").read_text())["exit_code"] == 0, name)
        return folder

    for name, fixture, samples in [("all", "stats.chk", "ABC"), ("B", "stats.B.chk", "B")]:
        report = controls / (name + ".stats")
        require(extract(report) == extract(args.source / fixture), fixture)
        manifest = out / (name + ".tsv")
        manifest.write_text("chromosome\treport\n1\t" + str(report.resolve()) + "\n", encoding="utf-8")
        result[name] = check_reports(run(name, manifest), {"1": report}, args.source / fixture, samples)
    folder = run("split", controls / "reports.tsv", ["--metrics", controls / "metrics.tsv"])
    result["split"] = check_reports(folder, {c: controls / (c + ".stats") for c in "123"},
                                    controls / "123.stats", ["edge", "below", "zero", "grid"])
    calls = {"edge": "FAIL", "below": "PASS", "zero": "MISSING", "grid": "FAIL"}
    expected = [[k, "PASS", "PASS", "PASS", "PASS", "PROCEED", v] for k, v in calls.items()]
    expected.append(["topup", "PASS", "FAIL", "PASS", "PASS", "TOP_UP", "NOT_REACHED"])
    compare(folder / "decisions.tsv", "sample contamination coverage pairs length phase2 identity", expected)
    compare(folder / "summary.tsv", "samples proceed top_up hold phase2_fail identity_pass identity_fail identity_missing",
            ["5 4 1 0 0 1 2 1".split()])
    require("MISSING SNP NRD" in (folder / "WARNINGS.md").read_text(), "Missing zero denominator warning")
    result["decisions"] = {row[0]: row[-1] for row in expected}
    (out / "results.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result["split"]), result["decisions"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="Four stats files from the bcftools 1.9 test directory")
    parser.add_argument("--out", type=Path, required=True, help="New directory")
    parser.add_argument("--java", default="java")
    mode = parser.add_subparsers(dest="mode", required=True)
    mode.add_parser("generate").add_argument("--bcftools", default="bcftools")
    checker = mode.add_parser("check")
    checker.add_argument("--controls", type=Path, required=True)
    checker.add_argument("--jar", type=Path, required=True)
    args = parser.parse_args()
    for name, digest in PUBLIC.items():
        require(sha(args.source / name) == digest, name)
    if args.mode == "generate":
        generate(args.source, args.out, args.bcftools)
    else:
        check(args)


if __name__ == "__main__":
    main()
