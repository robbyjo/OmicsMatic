# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare complete filesets and downstream QC and PCA against a local PLINK 2 executable."""
import gzip
import hashlib
import json
from pathlib import Path
import random
import subprocess
import sys

from qc import verify_qc


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(cmd, cwd):
    p = subprocess.run(list(map(str, cmd)), cwd=cwd, capture_output=True, timeout=300)
    if p.returncode:
        raise RuntimeError((p.stdout + p.stderr).decode("utf8", "replace")[-1400:])


def vcf(samples, records):
    return ("##fileformat=VCFv4.2\n##reference=GRCh38\n"
            '##contig=<ID=1>\n##contig=<ID=2>\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
            '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n'
            '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'
            + "\t".join(samples) + "\n" + "".join(records)).encode("ascii")


def synthetic():
    rng = random.Random(97245)
    names = [f"person_{i:03}" for i in range(1, 181)]
    rows = []
    for j in range(360):
        freq = 0.01 if j % 13 == 0 else rng.uniform(0.09, 0.91)
        absent = 34 if j % 17 == 0 else 12 if j % 7 == 0 else rng.choice([0, 1, 2])
        missing = set(rng.sample(range(180), absent))
        genotypes = []
        for i in range(180):
            a, b = int(rng.random() < freq), int(rng.random() < freq)
            sep = rng.choice(["|", "/"])
            if j % 31 == 0:
                a, b = 0, 1
            genotypes.append("./." if i in missing else f"{a}{sep}{b}")
        fields = [str(j // 180 + 1), str(101 + j % 180), f"rs{j + 1}", "G", "A",
                  ".", "PASS", ".", "GT", *genotypes]
        rows.append("\t".join(fields) + "\n")
    return names, rows


def main(java, jar, plink, root):
    version = subprocess.check_output([plink, "--version"], cwd=root).decode().strip()
    require("PLINK v2." in version, "Use a PLINK 2 executable")
    reports = {}
    driver = [java, "-jar", jar, "plink-tools", "--task", "make-bed", "--engine", "native",
              "--no-config", "--no-log", "--genome-build", "GRCh38"]

    def check(tag, source, opts=(), flags=(), shards=None):
        dest = root / tag
        prefix = root / ("original-" + tag)
        sources = ["--vcfs", shards] if shards else ["--vcf", source]
        run([*driver, *sources, *opts, "--out", dest], root)
        run([plink, "--vcf", source, "--threads", "1", "--memory", "640",
             *flags, "--make-bed", "--out", prefix], root)
        sizes = {}
        for ext in ("fam", "bim"):
            actual = (dest / ("panel." + ext)).read_text(encoding="utf8").splitlines()
            expected = prefix.with_suffix("." + ext).read_text(encoding="utf8").splitlines()
            require(actual == expected, f"{tag} differs in {ext}")
            sizes[ext] = len(actual)
        bed = dest / "panel.bed"
        require(bed.read_bytes() == prefix.with_suffix(".bed").read_bytes(), f"{tag} differs in BED")
        reports[tag] = dict(samples=sizes["fam"], markers=sizes["bim"],
                            packed_calls=sizes["fam"] * sizes["bim"], bed_sha256=sha(bed))
        return dest

    names, records = synthetic()
    whole = root / "whole.vcf"
    whole.write_bytes(vcf(names, records))
    (root / "one.vcf").write_bytes(vcf(names, records[:180]))
    (root / "two.vcf.gz").write_bytes(gzip.compress(vcf(names, records[180:]), mtime=0))
    paths = root / "paths.txt"
    paths.write_text("one.vcf\ntwo.vcf.gz\n", encoding="utf8")
    panel = check("sharded", whole, shards=paths)
    qc = verify_qc(java, jar, plink, root, panel)

    bundled = Path(__file__).resolve().parents[3] / "examples/beagle-tools/data/reference.vcf"
    check("bundled", bundled)

    small = root / "calls.vcf"
    short = ["F_01", "B2", "C3", "D4", "E5", "F6", "G7"]
    small.write_bytes(vcf(short, [
        "1\t1\tx\tC\tT\t.\tPASS\t.\tGT\t0|1\t1|1\t1/0\t0/0\t.\t0/.\t.|1\n",
        "1\t2\t.\tAA\tA\t.\tPASS\t.\tGT:DP:GQ\t1/1:8:29\t0/1:9:30\t1/1:22:50\t0/1:23:32\t1/1:.:.\t0/0\t0/1:11:28\n",
        "1\t3\tz\tA\tAT\t.\tPASS\t.\tGT\t1/1\t1/1\t1/1\t1/1\t1/1\t1/1\t1/1\n"]))
    for policy in ("missing", "reference", "haploid"):
        check(policy, small,
              ["--variant-id", "missing", "--half-call", policy, "--sample-id", "double-id",
               "--min-dp", 9, "--max-dp", 22, "--min-gq", 30],
              ["--set-missing-var-ids", "@:#:$r:$a", "--vcf-half-call", policy, "--double-id",
               "--vcf-min-dp", 9, "--vcf-max-dp", 22, "--vcf-min-gq", 30])
    keep = root / "subset.txt"
    keep.write_text("G7\nB2\nD4\n", encoding="utf8")
    check("subset", small,
          ["--keep", keep, "--variant-id", "all", "--half-call", "missing"],
          ["--keep", keep, "--set-all-var-ids", "@:#:$r:$a", "--vcf-half-call", "missing"])
    dup = root / "duplicate.vcf"
    dup.write_bytes(vcf(short, [f"1\t{i}\t{vid}\tA\tG\t.\tPASS\t.\tGT" + "\t0/1" * 7 + "\n"
                                  for i, vid in enumerate(["u", "v", "w", "v", "x", "v"], 1)]))
    check("repeated", dup, ["--duplicate-ids", "exclude-all"], ["--rm-dup", "exclude-all"])
    report = dict(version=version, exact_packed_bed_and_same_ordered_bim_fam=True,
                  bundled_sha256=sha(bundled), synthetic_vcf_sha256=sha(whole), panels=reports, p097=qc)
    (root / "result.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
    print(json.dumps(report))


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit("Usage: python -B check.py JAVA JAR PLINK2 NEW_DIRECTORY")
    directory = Path(sys.argv[4]).resolve()
    directory.mkdir()
    main(sys.argv[1], Path(sys.argv[2]).resolve(strict=True), Path(sys.argv[3]).resolve(strict=True), directory)
