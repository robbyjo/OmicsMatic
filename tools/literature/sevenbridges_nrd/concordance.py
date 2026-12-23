#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the local R047 adapter with direct bcftools 1.9 and official expected counts."""
import argparse
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from verify import PUBLIC, check_reports, extract, generate, read, require, sha, synthetic


def verify(a):
    source, root = a.source.resolve(), a.out.resolve()
    exe, jar = str(a.bcftools.resolve()), a.jar.resolve()
    for name, digest in PUBLIC.items():
        require(sha(source / name) == digest, name)
    require(jar.is_file() and Path(exe).is_file(), "Restore JAR and BCFtools")
    root.mkdir()
    os.environ["LC_ALL"] = "C"
    os.environ["TMPDIR"] = str(root)
    controls = root / "original"
    generate(source, controls, exe)
    result = dict(bcftools="1.9", htslib="1.9", public=PUBLIC, counts={}, negative={}, shared={},
                  participant_data=False, hosted_execution=False)
    header = "chromosome\tfirst\tsecond\tsample\n"

    def command(argv, **kw):
        p = subprocess.run(argv, cwd=root, stderr=subprocess.PIPE, timeout=120, **kw)
        require(p.returncode == 0, (argv[1], p.stderr[-800:]))
        return p

    def index(name, data):
        dest = root / (name + ".vcf.gz")
        with dest.open("wb") as stream:
            command(["bgzip", "-c"], input=data, stdout=stream)
        command(["tabix", "-p", "vcf", dest])
        return dest.name

    def reference(name, text):
        file = root / name
        file.write_text(text)
        command(["samtools", "faidx", file])
        return file

    def run(name, pairs, fasta, *extra, code=0, binary=exe, hint=""):
        manifest = root / (name + ".tsv")
        manifest.write_text(header + pairs)
        dest = root / name
        p = subprocess.run([a.java, "-XX:ActiveProcessorCount=1", "-Xmx384m", "-jar", jar, "bcftools-study",
                            "--method", "stats", "--version", "1.9", "--inputs", manifest, "--reference", fasta,
                            "--out", dest, "--executable", binary, "--no-config", "--no-log", *extra],
                           cwd=root, capture_output=True, timeout=180)
        require(p.returncode == code and dest.is_dir(), (name, code, p.returncode, p.stderr[-750:]))
        require(json.loads((dest / "analysis-status.json").read_text())["exit_code"] == code, name)
        warnings = (dest / "WARNINGS.md").read_text()
        require(hint in warnings, (name, warnings))
        if code:
            marker = "SKIP3" if code == 3 else "FAIL2"
            require(marker in warnings and marker.encode() in p.stderr, name)
            require(not list(dest.rglob("*.stats")) and not list(dest.rglob("*.tsv")), name)
            result["negative"][name] = code
            return
        rows = read(dest / "comparisons.tsv")[1:]
        listed = read(dest / "reports.tsv")[1:]
        require(len(rows) == len(listed) == len(pairs.splitlines()), name)
        for row, (chrom, path), line in zip(rows, listed, pairs.splitlines()):
            c, left, right, sample = line.split("\t")
            require(chrom == row[1] == c and row[4:] == [sha(root / left), sha(root / right), sha(dest / path)], name)
        result["shared"][name] = [int(row[3]) for row in rows]
        return dest

    files = [index(c, (source / ("stats." + c + ".vcf")).read_bytes()) for c in "ab"]
    public = reference("public.fa", ">1\n" + "G"*1800 + "\n")
    pair = "1\t" + "\t".join(files) + "\t"
    for name, sample, ids, expected in [("all", "-", "ABC", "stats.chk"), ("B", "B", "B", "stats.B.chk")]:
        dest = run(name, pair + sample + "\n", public)
        report = dest / "reports/1.stats"
        require(extract(report) == extract(source / expected), expected)
        result["counts"][name] = check_reports(dest, {"1": report}, source / expected, ids)
        require(result["shared"][name] == [4], name)

    # The same two official inputs processed by the native array sorter and TBI writer.
    native = []
    for c in "ab":
        indexed = a.arrays.resolve() / c / "array.vcf.gz"
        require(gzip.decompress(indexed.read_bytes()) == (source / ("stats." + c + ".vcf")).read_bytes(), c)
        native.append(str(indexed))
    dest = run("native", "1\t"+"\t".join(native)+"\t-\n", public)
    report = dest / "reports/1.stats"
    require(extract(report) == extract(source / "stats.chk"), "native array indexes")
    result["counts"]["native"] = check_reports(dest, {"1": report}, source / "stats.chk", "ABC")
    result["array_pairs"] = {c+ext: sha(Path(p+ext)) for c, p in zip("ab", native) for ext in ("", ".tbi")}

    fasta = reference("reference.fa", "".join(">" + c + "\n" + "A"*6000 + "\n" for c in "123"))
    samples = ["edge", "below", "zero", "grid"]
    meta = ('##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FILTER=<ID=Low,Description="Excluded">\n'
            + "".join("##contig=<ID=" + c + ",length=6000>\n" for c in "123")
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")

    # Whole files span three chromosomes. Permute columns on the right.
    def data(side, order, selected=False):
        records = [meta + "\t".join(samples[j] for j in order)]
        for c in "123":
            for i, (alt, filt, *calls) in enumerate(synthetic(c, side), 1):
                if selected and not (i == 1 or 3 <= i <= 5):
                    continue
                records.append("\t".join([c, str(i), ".", "A", alt, ".", filt, ".", "GT", *(calls[j] for j in order)]))
        return ("\n".join(records) + "\n").encode()

    left = index("left 1", data(0, range(4)))
    right = index("right", data(1, [3, 0, 2, 1]))
    pairs = "".join(f"{c}\t{left}\t{right}\t-\n" for c in "123")
    dest = run("split", pairs, fasta, "--metrics", controls / "metrics.tsv", hint="MISSING SNP NRD")
    reports = {c: dest / "reports" / (c + ".stats") for c in "123"}
    for c in "123":
        require(extract(reports[c]) == extract(controls / (c + ".stats")), c)
    result["counts"]["split"] = check_reports(dest, reports, controls / "123.stats", samples)
    result["decisions"] = {r[0]: r[-1] for r in read(dest / "decisions.tsv")[1:]}
    require(result["decisions"] == dict(edge="FAIL", below="PASS", zero="MISSING", grid="FAIL",
                                         topup="NOT_REACHED"), "QC calls")

    # Compare BED selection with physically subsetting the source rows before indexing.
    targets = root / "sites.bed"
    targets.write_text("".join(f"{c}\t0\t1\n{c}\t2\t5\n" for c in "123"))
    subset = run("subset", pairs, fasta, "--targets", targets)
    filtered = [index("reduced"+str(side), data(side, range(4), True)) for side in range(2)]
    combined = root / "reduced.stats"
    with combined.open("wb") as stream:
        command([exe, "stats", "-c", "snps", "-f", ".,PASS", "-s", "-", "-v", "-F", fasta, *filtered], stdout=stream)
    for c in "123":
        raw = root / ("reduced" + c + ".stats")
        with raw.open("wb") as stream:
            command([exe, "stats", "-r", c, "-c", "snps", "-f", ".,PASS", "-s", "-", "-v", "-F", fasta, *filtered],
                    stdout=stream)
        require(extract(subset / "reports" / (c + ".stats")) == extract(raw), "BED chromosome " + c)
    result["counts"]["subset"] = check_reports(subset, {c: subset / "reports" / (c + ".stats") for c in "123"},
                                               combined, samples)
    require(result["shared"]["subset"] == [4, 4, 4], "position subset")
    # BCF and CSI, same calls, selected ID rather than intersection.
    bcf = root / "right.bcf"
    command([exe, "view", "-Ob", "-o", bcf, right])
    command([exe, "index", bcf])
    one = run("single", f"2\t{left}\t{bcf.name}\tedge\n", fasta)
    for observed, expected in zip(extract(one / "reports/1.stats"), extract(controls / "2.stats")):
        require(observed == {key: row for key, row in expected.items() if key[0] == "edge"}, "BCF and CSI")
    result["counts"]["single"] = check_reports(one, {"2": one / "reports/1.stats"}, one / "reports/1.stats", ["edge"])
    empty = root / "empty.bed"
    empty.write_text("1\t1300\t1500\n")
    no_hits = run("empty", pair + "-\n", public, "--targets", empty, hint="NO_RESULT")
    require(result["shared"]["empty"] == [0] and all(row[11] == "-" for row in read(no_hits / "samples.tsv")[1:]),
            "empty comparisons must have undefined NRD")

    run("missing", pairs, fasta, binary=root / "missing-runtime", code=3, hint="--executable")
    run("mismatch", f"1\t{left}\t{files[1]}\t-\n", fasta, code=2, hint="sample sets")
    run("same", f"1\t{left}\t{left}\t-\n", fasta, code=2, hint="itself")
    run("absent", pairs.replace("3\t" + left + "\t" + right + "\t-", "3\t" + left + "\t" + right + "\tmissing"),
        fasta, code=2, hint="present in both")
    run("duplicate", pairs + pairs.splitlines()[0] + "\n", fasta, code=2)
    run("wrong-sites", pairs, fasta, "--targets", empty, code=2, hint="BED")
    bad = root / "incomplete.vcf.gz"
    shutil.copyfile(root / left, bad)
    run("no-index", pairs.replace(left, bad.name), fasta, code=3, hint="index")
    Path(str(bad)+".tbi").write_bytes(b"incompatible index")
    run("bad-index", pairs.replace(left, bad.name), fasta, code=2)
    (root / "results.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="Directory with bcftools 1.9 public test files")
    parser.add_argument("--out", type=Path, required=True, help="New directory")
    parser.add_argument("--arrays", type=Path, required=True, help="Java array outputs in a/ and b/")
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--bcftools", type=Path, required=True)
    args = parser.parse_args()
    for tool in [args.java, "bgzip", "tabix", "samtools", str(args.bcftools.resolve())]:
        if not shutil.which(tool):
            sys.exit(skip(tool))
    try:
        verify(args)
    except (ValueError, OSError, subprocess.SubprocessError) as error:
        print("FAIL2. Check the two 1.9 releases, inputs, reference, and destination.", error, file=sys.stderr)
        sys.exit(2)


def skip(tool):
    print("SKIP3. Install or supply the required tool:", tool, file=sys.stderr)
    return 3


if __name__ == "__main__":
    main()
