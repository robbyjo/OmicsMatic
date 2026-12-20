#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare Gabriel blocks on the public P235 GRCh38 chromosome 11 region.

Run offline with Python 3.11+. Reconstruct the marker screen from the original
GTs before comparing the Java workflow with separate PLINK 1.9 calls. Only the
aggregate checks and regional coordinates go into the final report.
"""
import argparse
from collections import Counter
import csv
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from check_bridge import sha
from check_blocks import Mismatch, Unavailable, compare, require, run, table

ROOT = Path(__file__).resolve().parents[3]
REFERENCE = ROOT/"docs/literature/ldblockshow/P235-block-inputs.json"
LOCK = ROOT/"tools/literature/plink-runtime-lock.json"
GROUPS = {"AFR": (893, 692), "AMR": (490, 353), "EAS": (585, 513),
          "EUR": (633, 526), "SAS": (601, 516)}
ALTS = {"0|0": 0, "0|1": 1, "1|0": 1, "1|1": 2, ".|.": None, "./.": None}
BASES = set("ACGT")


def read_panel(panel):
    with panel.open(encoding="utf8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        require(reader.fieldnames == ["sample", "pop", "super_pop", "complete_trio_child"],
                "Unexpected P235 panel columns.")
        rows = list(reader)
    names = [row["sample"] for row in rows]
    require(len(set(names)) == len(rows) == 3202, "Expected 3202 unique samples.")
    require(all(row["complete_trio_child"] in ("0", "1") for row in rows), "Invalid child indicator.")
    selections = {}
    for pop, (n, subset) in GROUPS.items():
        full = [i for i, row in enumerate(rows) if row["super_pop"] == pop]
        reduced = [i for i in full if rows[i]["complete_trio_child"] == "0"]
        require(len(full) == n and len(reduced) == subset, f"Unexpected {pop} sample counts.")
        selections[pop, "all"] = full
        selections[pop, "exclude_children"] = reduced
    return names, selections


def filter_vcf(source, dest, names, selections):
    # Key on ID throughout. Distinct alternate records can share the same position.
    markers = {}
    selected = {k: set() for k in selections}
    boundary = Counter()
    records = missing = 0
    header = False
    with gzip.open(source, "rt", encoding="ascii") as vcf, dest.open("x", encoding="ascii", newline="\n") as out:
        for line in vcf:
            if line.startswith("##"):
                out.write(line)
                continue
            fields = line.rstrip("\r\n").split("\t")
            if fields[0] == "#CHROM":
                require(not header and fields[9:] == names, "Panel and VCF sample order differ.")
                header = True
                out.write(line)
                continue
            records += 1
            require(header and fields[0] == "chr11" and 1117952 <= int(fields[1]) <= 1272172,
                    "Unexpected P235 VCF interval or header.")
            if fields[3] not in BASES or fields[4] not in BASES:
                continue
            key = fields[2]
            require(key not in markers and key != "." and fields[3] != fields[4], "Invalid biallelic SNP.")
            require(len(fields) == 9 + len(names) and fields[8] == "GT", "Unexpected genotype columns.")
            markers[key] = (fields[1], fields[3], fields[4])
            out.write(line)
            values = [ALTS[gt] for gt in fields[9:]]
            missing += values.count(None)
            for group, indices in selections.items():
                # Test call rate >= 3/4 and MAF > 1/20 by integer cross-products.
                called = [values[i] for i in indices if values[i] is not None]
                alleles = 2 * len(called)
                alt = sum(called)
                if not called or 4 * len(called) < 3 * len(indices):
                    continue
                minor = min(alt, alleles - alt)
                if 20 * minor == alleles:
                    boundary[group] += 1
                if 20 * minor > alleles:
                    selected[group].add(key)
    positions = Counter(v[0] for v in markers.values())
    require(records == 5801 and len(markers) == 5084 and len(positions) == 4999
            and sum(c > 1 for c in positions.values()) == 83, "Changed regional SNP coverage.")
    summary = dict(input_records=records, input_variants=len(markers), distinct_positions=len(positions),
                   repeated_positions=sum(c > 1 for c in positions.values()), missing_genotypes=missing)
    return markers, selected, boundary, summary


def import_panel(work, plink, filtered, markers, names):
    run([plink, "--vcf", filtered, "--double-id", "--keep-allele-order", "--make-bed",
         "--memory", "768", "--threads", "1", "--out", "panel"], work, "P235 VCF import")
    fam = [s.split() for s in (work/"panel.fam").read_text(encoding="ascii").splitlines()]
    require(len(fam) == len(names) and all(row[:4] == [name, name, "0", "0"] for row, name in zip(fam, names)),
            "Expected complete founder-only panel in the VCF sample order.")
    index = {}
    with (work/"panel.bim").open(encoding="ascii") as bim:
        for i, line in enumerate(bim):
            chrom, key, _, bp, a1, a2 = line.split()
            require(chrom == "11" and key not in index and markers.get(key) == (bp, a2, a1),
                    "BIM import changed a P235 marker or allele order.")
            index[key] = (chrom, bp, i)
    require(index.keys() == markers.keys(), "PLINK import lost a biallelic SNP.")
    return index


def verify(work, runner, plink, group, hwe, names, indices, selected, boundary, index):
    pop, cohort = group
    label = f"{pop}_{cohort}_hwe_{hwe}"
    folder = work/label
    folder.mkdir()
    keep, extract, result = folder/"samples.keep", folder/"original.ids", folder/"java"
    keep.write_text("".join(f"{names[i]}\t{names[i]}\n" for i in indices), encoding="ascii")
    expected = [snp for snp in index if snp in selected]
    require(expected, f"No screened markers for {label}.")
    extract.write_text("".join(snp+"\n" for snp in expected), encoding="ascii")
    shared = ["--bfile", work/"panel", "--keep", keep]
    run([*runner, *shared, "--phenotype", "ignore", "--profile", "p235",
         "--hwe", hwe, "--region", "11:1117952-1272172", "--out", result], folder, f"{label} adapter", adapter=True)
    screened = result/"screened.ids"
    require(screened.is_file() and screened.read_text(encoding="ascii").splitlines() == expected,
            f"Java screen differs from original VCF genotypes for {label}.")
    run([plink, *shared, "--autosome", "--blocks", "no-pheno-req", "--extract", extract,
         "--hwe", hwe, "include-nonctrl", "--memory", "768", "--threads", "1", "--out", "original"],
        folder, f"{label} direct PLINK")
    stats = compare(folder, result, index)
    blocks = table(result/"blocks.tsv", "BLOCK CHR BP1 BP2 LENGTH_BP NSNPS SNPS")
    largest = []
    for block, chrom, first, last, length, count, joined in blocks:
        require(chrom == "11" and all(snp in selected for snp in joined.split("|")),
                f"Unexpected block membership for {label}.")
        if int(length) == stats["max_bp"]:
            largest.append(dict(block=int(block), bp1=int(first), bp2=int(last),
                                length_bp=int(length), nsnps=int(count)))
    require(largest, f"No regional maximum verified for {label}.")
    with (result/"region.tsv").open(encoding="utf8") as file:
        region = list(csv.DictReader(file, delimiter="\t"))
    require([r["RULE"] for r in region] == ["OVERLAP", "CONTAINED"] and
            all(int(r["MATCHES"]) == len(blocks) and int(r["MAX_BP"]) == stats["max_bp"]
                and int(r["N"]) == len(blocks) for r in region),
            f"Unexpected region counts or maximum for {label}.")
    positions = Counter(index[key][1] for key in selected)
    stats.update(population=pop, selection=cohort, founders=len(indices), hwe=hwe,
                 screened=len(expected), screened_ids_equal=True, maf_exactly_five_percent=boundary,
                 screened_positions=len(positions), screened_repeated_positions=sum(n > 1 for n in positions.values()),
                 largest_blocks=largest)
    return label, stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "home", "vcf", "panel", "report"):
        parser.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    require(not args.report.exists() and not args.report.is_symlink(), "Choose a new report file.")
    if os.name != "nt":
        raise Unavailable("Use the Windows x86-64 host required by the sealed PLINK profile.")
    java, jar, home, vcf, panel = (p.resolve(strict=True)
                                  for p in (args.java, args.jar, args.home, args.vcf, args.panel))
    lock = json.loads(LOCK.read_text(encoding="utf8"))
    relative = lock["engines"]["plink1"]["executable"]
    plink = home/relative
    if not all(p.is_file() for p in (java, jar, plink, vcf, panel)):
        raise Unavailable("Supply Java, the JAR, the sealed PLINK installation and both P235 files.")
    if sha(plink) != lock["files"][relative]:
        raise Unavailable("Restore the sealed PLINK 1.9 installation matching plink-runtime-lock.json.")
    refs = {r["name"]: r["sha256"] for r in json.loads(REFERENCE.read_text(encoding="utf8"))["objects"]}
    pins = {jar: sha(jar), plink: lock["files"][relative], vcf: refs["P235-region.vcf.gz"], panel: refs["panel.tsv"]}
    require(len(pins) == 4 and all(sha(p) == h for p, h in pins.items()),
            "Restore both P235 files from the pinned versions in P235-block-inputs.json.")
    runner = [java, "-jar", jar, "plink-tools", "--task", "blocks", "--operation", "call",
              "--home", home, "--no-log", "--no-config"]
    names, selections = read_panel(panel)
    cases = {}
    with tempfile.TemporaryDirectory(prefix="P235 blocks ") as tmp:
        work = Path(tmp).resolve()
        filtered = work/"snps.vcf"
        markers, selected, boundary, coverage = filter_vcf(vcf, filtered, names, selections)
        index = import_panel(work, plink, filtered, markers, names)
        for group, indices in selections.items():
            # Both HWE cutoffs are sensitivity choices. The authors' cutoff was not reported.
            for hwe in (("1e-6", "0.05") if group[1] == "all" else ("1e-6",)):
                label, stats = verify(work, runner, plink, group, hwe, names, indices,
                                      selected[group], boundary[group], index)
                cases[label] = stats
    require(len(cases) == 15 and all(sha(p) == h for p, h in pins.items()), "Case count or input changed.")
    total = sum(r["blocks"] for r in cases.values())
    report = dict(status="PASS", jar_sha256=pins[jar], plink_sha256=pins[plink],
                  vcf_sha256=pins[vcf], panel_sha256=pins[panel], samples=len(names),
                  region="GRCh38 chr11:1117952-1272172", raw_identical=True, total_blocks=total,
                  cases=cases, **coverage)
    with args.report.open("x", encoding="utf8", newline="\n") as dest:
        json.dump(report, dest, indent=2, sort_keys=True, allow_nan=False)
        dest.write("\n")
    print("PASS", len(cases), "P235 regional comparisons and", total, "block rows.")


if __name__ == "__main__":
    try:
        main()
    except Unavailable as exc:
        print("SKIP3.", exc, file=sys.stderr)
        sys.exit(3)
    except (FileNotFoundError, PermissionError):
        print("SKIP3. Restore Java, the JAR, the sealed PLINK home and both P235 inputs. "
              "Check temporary and report directory permissions.", file=sys.stderr)
        sys.exit(3)
    except Mismatch as exc:
        print("FAIL2.", exc, "Check inputs and use a fresh report path.", file=sys.stderr)
        sys.exit(2)
    except (OSError, ValueError, KeyError, IndexError, subprocess.SubprocessError):
        print("FAIL2. Check the locked runtime, regional records, report paths and PLINK output formats.",
              file=sys.stderr)
        sys.exit(2)
