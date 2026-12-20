#!/usr/bin/env python3
"""Check a deterministic subset of the authors' published imputed VCF. No downloads."""
import argparse
import collections
import gzip
import json
import math
from pathlib import Path
import struct
import tempfile

from check_ld import compare, dosage_rows, execute, require, sha

SOURCE = "e5feafef21c695e1ea7b54f375b05541df76b2df73186265670c1697bf47777b"
SIZE = 1024


def select(source, dest):
    counts = collections.Counter()
    with gzip.open(source, "rt", encoding="ascii") as reader:
        for line in reader:
            if not line.startswith("#"):
                counts[line.split("\t", 3)[2]] += 1
    used = 0
    with gzip.open(source, "rt", encoding="ascii") as reader, gzip.open(dest, "wt", encoding="ascii", newline="\n") as out:
        for line in reader:
            if line.startswith("#"):
                out.write(line)
                continue
            row = line.split("\t")
            if row[0] != "1" or row[2] == "." or counts[row[2]] != 1 or "," in row[4]:
                continue
            if row[8] != "GT:DS:GP":
                continue
            out.write(line)
            used += 1
            if used == SIZE:
                break
    require(used == SIZE, "Unexpected panel size")


def diff(a, b):
    changed = both = missing = 0
    largest = 0.0
    row = struct.Struct(f"<{SIZE}d")
    suffix = ".unphased.vcor1.bin"
    with Path(str(a)+suffix).open("rb") as f, Path(str(b)+suffix).open("rb") as g:
        for _ in range(SIZE):
            left = row.unpack(f.read(row.size))
            right = row.unpack(g.read(row.size))
            for x, y in zip(left, right):
                if math.isfinite(x) and math.isfinite(y):
                    both += 1
                    largest = max(largest, abs(x-y))
                    changed += abs(x-y) > 1e-10
                else:
                    missing += math.isnan(x) != math.isnan(y)
    return dict(finite_both=both, difference_above_1e_10=changed, missing_discordance=missing,
                largest_difference=largest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("java", "jar", "home", "vcf", "report"):
        parser.add_argument("--"+k, required=True, type=Path)
    args = parser.parse_args()
    require(sha(args.vcf) == SOURCE and not args.report.exists(), "Supply the pinned VCF and a fresh report")
    java, jar, home = (x.resolve(strict=True) for x in (args.java, args.jar, args.home))
    plink = home/"plink2"/"plink2.exe"
    digest = sha(jar)
    runner = [java, "-jar", jar, "plink-tools", "--task", "dosage", "--operation", "ld",
              "--home", home, "--stat", "r", "--allele-order", "ref", "--no-log", "--no-config"]
    with tempfile.TemporaryDirectory(prefix="public LD ") as folder:
        d = Path(folder)
        vcf = d/"selected.vcf.gz"
        select(args.vcf, vcf)
        ids, rows, meta = dosage_rows(vcf)
        require(meta["samples"] == 32, "Wrong sample count")
        cases = {}
        for mode in ("DS", "GP", "GT"):
            flags = [] if mode == "GT" else ["dosage="+("GP-force" if mode == "GP" else "DS")]
            execute([plink, "--vcf", vcf, *flags, "--make-pgen", "--autosome", "--threads", "1",
                     "--memory", "768", "--out", mode], d)
            direct = d/(mode+"-direct")
            execute([plink, "--pfile", mode, "--r-unphased", "square", "bin", "ref-based",
                     "--threads", "1", "--memory", "768", "--out", direct], d)
            if mode == "GT":
                require(Path(str(direct)+".unphased.vcor1.bin.vars").read_text().splitlines() == ids,
                        "Different marker order for GT")
                continue
            out = d/(mode+"-java")
            execute([*runner, "--vcf", vcf, "--dosage", mode, "--out", out], d)
            cases[mode] = compare(out/"panel", direct, ids, rows if mode == "DS" else None, "ref", "r")
        ds_vs_gt = diff(d/"DS-direct", d/"GT-direct")
        ds_vs_gp = diff(d/"DS-direct", d/"GP-direct")
        require(ds_vs_gt["difference_above_1e_10"] > 0, "Panel must distinguish DS from GT")
    require(digest == sha(jar) and sha(args.vcf) == SOURCE, "Changed input")
    result = dict(status="PASS", jar_sha256=digest, plink_sha256=sha(plink), vcf_sha256=SOURCE,
                  markers=SIZE, cells_per_matrix=SIZE*SIZE, input=meta, cases=cases,
                  ds_vs_gt=ds_vs_gt, ds_vs_gp=ds_vs_gp)
    with args.report.open("x", encoding="utf8", newline="\n") as f:
        json.dump(result, f, allow_nan=False, sort_keys=True, indent=2)
        f.write("\n")
    print("PASS", meta, ds_vs_gt, ds_vs_gp)


if __name__ == "__main__":
    main()
