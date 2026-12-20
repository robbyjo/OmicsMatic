#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Validate standard PLINK clumping on the P076 authors' BridgePRS example.

Python 3.11+ stdlib. Pass JAVA JAR PLINK ARCHIVE NEWDIR, with explicit paths
to the binaries. Run separately for each supported PLINK version. Keep the comparison directory
private and remove it after checking summary.json. No network requests or installs.

Source: https://zenodo.org/records/8385984 (BridgePRS 0.1 example data).
The parameters follow https://doi.org/10.1038/s41588-023-01583-9. These
examples validate the operation and do not reproduce the UK Biobank results.
Each population uses its own keep list and all its GWAS rows. We project
the original ID and P strings in chromosome/file order into one TSV, without
thresholding, adding missing p-values, conditioning on QC lists or changing
alleles. Differences in REF/ALT vs. BIM allele order are immaterial for r².
"""

import argparse
from collections import Counter
import csv
import gzip
import hashlib
from itertools import zip_longest
import json
import math
from pathlib import Path
import shutil
import subprocess
from typing import NamedTuple
from zipfile import ZipFile


ARCHIVE = "caa1332d4664f5159519fe9bd4b26d5ffaac2277945bc743508045c7d1e3369e"
DATA = "clivehoggart-BridgePRS-fc7eb56/data/"
VERSIONS = {
    "cc18208102779ad856e430a9b48f18d04287dec871e2103ce584b7938952944e": "1.90b6.21",
    "efc55270aba7216e4fcebdf781ee04e9fa556c2fe5be1f71c836ba73930a6b6b": "1.9.0",
    "6e39ff6fd81b854e650958ba1622820647acc9ba6c9813bdd5c7b7cf661a5e3a": "1.9.2",
}
# Association rows and rows passing p1, independently counted in the archive.
EXPECTED = {"afr": (19685, 338), "eur": (19711, 1093)}
GWAS = "#CHROM POS ID REF ALT A1 A1_FREQ TEST OBS_CT BETA SE T_STAT P ERRCODE".split()
REPORT = "CHR F SNP BP P TOTAL NSIG S05 S01 S001 S0001 SP2".split()
MEMBERS = "INDEX SNP F BP P R2 KB BIN SP2".split()
BINS = REPORT[6:11]
BED_HEADER = b"\x6c\x1b\x01"
SETTINGS = {"p1": 0.01, "p2": 0.01, "r2": 0.01, "kb": 1000}


class Association(NamedTuple):
    chrom: int
    bp: int
    p: float


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def run(work, *args):
    proc = subprocess.run([str(a) for a in args], cwd=work, stdin=subprocess.DEVNULL,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=240)
    if proc.returncode:
        tail = proc.stdout[-2000:].decode("utf-8", "replace")
        raise RuntimeError(f"{Path(args[0]).name} exited {proc.returncode}\n{tail}")


def plink(work, exe, prefix, out, *args):
    run(work, exe, "--bfile", prefix, *args, "--memory", 256, "--threads", 1, "--out", out)


def sample_ids(path, fields):
    rows = [line.split() for line in path.read_text(encoding="ascii").splitlines()]
    require(all(len(r) == fields for r in rows), f"Bad sample fields in {path.name}")
    if fields == 6:
        require(all(r[2:4] == ["0", "0"] for r in rows), "Expected founders only")
    ids = [(r[0], r[1]) for r in rows]
    require(ids and len(set(ids)) == len(ids), f"Empty or duplicate IDs in {path.name}")
    return ids


def read_bim(path, chrom):
    rows = [line.split() for line in path.read_text(encoding="ascii").splitlines()]
    require(rows and all(len(r) == 6 and int(r[0]) == chrom for r in rows),
            f"Invalid or wrong-chromosome BIM at {chrom}")
    return [(r[1], int(r[3]), r[4], r[5]) for r in rows]


def project_gwas(archive, pop, chrom, variants, assoc, out):
    """The summary rows form a strict ordered subset on some chromosomes."""
    table = DATA + f"sumstats/{pop}.chr{chrom}.glm.linear.gz"
    with archive.open(table) as zipped, gzip.open(zipped, "rt", encoding="ascii") as rows:
        require(next(rows).split() == GWAS, f"Unexpected header in {table}")
        pos = 0
        for number, line in enumerate(rows, 2):
            row = line.split()
            where = f"{pop} chr{chrom} association row {number}"
            require(len(row) == len(GWAS) and int(row[0]) == chrom and
                    row[7] == "ADD" and row[13] == ".", f"Invalid row at {where}")
            snp, bp, p = row[2], int(row[1]), float(row[12])
            require(0 <= p <= 1 and snp not in assoc, f"Invalid P or duplicate ID at {where}")
            while pos < len(variants) and variants[pos][0] != snp:
                pos += 1
            require(pos < len(variants), f"Unmatched or out-of-order ID at {where}")
            _, bim_bp, a1, a2 = variants[pos]
            require(bp == bim_bp and {a1, a2} == set(row[3:5]), f"BIM mismatch at {where}")
            pos += 1
            assoc[snp] = Association(chrom, bp, p)
            out.write(f"{snp}\t{row[12]}\n")


def prepare(archive, pop, work, exe):
    """Use PLINK for subsetting. Append only verified SNP-major payloads."""
    keep = work / "keep.txt"
    keep.write_bytes(archive.read(DATA + pop + "_ids.txt"))
    wanted = set(sample_ids(keep, 2))
    require(len(wanted) == 1000, f"Unexpected {pop} keep count")
    order = None
    assoc, markers = {}, set()
    with ((work / "all.bed").open("wb") as bed,
          (work / "all.bim").open("wb") as bim,
          (work / "assoc.tsv").open("w", encoding="ascii", newline="\n") as out):
        bed.write(BED_HEADER)
        out.write("ID\tP\n")
        for chrom in range(1, 23):
            raw, subset = f"chr{chrom}", f"kept{chrom}"
            for ext in ("fam", "bim", "bed"):
                name = f"{raw}.{ext}"
                (work / name).write_bytes(archive.read(DATA + "bfiles/" + name))
            ids = sample_ids(work / f"{raw}.fam", 6)
            require(len(ids) == 3000 and wanted.issubset(ids), f"Source sample mismatch chr{chrom}")
            variants = read_bim(work / f"{raw}.bim", chrom)
            prev = 0
            for snp, bp, _, _ in variants:
                require(snp not in markers and bp >= prev, f"Duplicate or unsorted BIM chr{chrom}")
                markers.add(snp)
                prev = bp
            project_gwas(archive, pop, chrom, variants, assoc, out)
            plink(work, exe, raw, subset, "--keep", keep.name, "--keep-allele-order", "--make-bed")
            fam = work / f"{subset}.fam"
            kept = sample_ids(fam, 6)
            require(kept == [pair for pair in ids if pair in wanted], f"Keep mismatch chr{chrom}")
            if order is None:
                order = kept
                shutil.copyfile(fam, work / "all.fam")
            require(kept == order, f"Sample order changed on chr{chrom}")
            bfile = work / f"{subset}.bim"
            require(read_bim(bfile, chrom) == variants, f"Variant order or alleles changed chr{chrom}")
            bim.write(bfile.read_bytes().rstrip(b"\r\n") + b"\n")
            payload = work / f"{subset}.bed"
            size = len(variants) * ((len(kept) + 3) // 4)
            require(payload.stat().st_size == size + len(BED_HEADER), f"BED size chr{chrom}")
            with payload.open("rb") as stream:
                require(stream.read(3) == BED_HEADER, f"BED encoding chr{chrom}")
                shutil.copyfileobj(stream, bed)
    eligible = sum(a.p <= SETTINGS["p1"] for a in assoc.values())
    require(len(markers) == 19734 and (len(assoc), eligible) == EXPECTED[pop],
            f"Unexpected counts in {pop} inputs")
    counts = dict(chromosomes=22, samples=len(wanted), markers=len(markers),
                  association_rows=len(assoc), genotype_only=len(markers) - len(assoc),
                  passing_p1=eligible)
    return assoc, counts


def rows(path, header, space=False):
    with path.open(encoding="ascii", newline="") as stream:
        parsed = ((line.split() for line in stream if line.strip()) if space
                  else csv.reader(stream, delimiter="\t"))
        require(next(parsed, None) == header, f"Unexpected header in {path.name}")
        for i, row in enumerate(parsed, 2):
            require(len(row) == len(header), f"Malformed {path.name} row {i}")
            yield dict(zip(header, row))


def check_reports(work, assoc):
    """Compare every field in order, including the literal ordered SP2 list."""
    original = rows(work / "original.clumped", REPORT, space=True)
    native = rows(work / "native/clumped.tsv", REPORT)
    clumps = {}
    max_error = 0.0
    for number, (ref, got) in enumerate(zip_longest(original, native), 1):
        require(ref is not None and got is not None, f"Report length mismatch at clump {number}")
        for key in REPORT:
            if key != "P":
                require(got[key] == ref[key],
                        f"Clump {number} {key}: PLINK {ref[key][:150]}, Java {got[key][:150]}")
        snp = got["SNP"]
        require(snp in assoc and snp not in clumps, f"Missing or duplicate index {snp}")
        a = assoc[snp]
        require(got["F"] == "1" and int(got["CHR"]) == a.chrom and int(got["BP"]) == a.bp
                and float(got["P"]) == a.p and a.p <= SETTINGS["p1"], f"Index input mismatch {snp}")
        # PLINK uses three significant digits. Check half a unit in the last
        # printed place, relative to the unrounded input, allowing binary error.
        tolerance = 0 if a.p == 0 else 0.500001 * 10 ** (math.floor(math.log10(a.p)) - 2)
        error = abs(float(ref["P"]) - a.p)
        require(error <= tolerance, f"PLINK rounded P mismatch {snp}: {ref['P']} vs {a.p}")
        max_error = max(max_error, error)
        clumps[snp] = got
    require(clumps, "No clumps to compare")
    return clumps, max_error


def bin_for(p):
    # No exact threshold ties in either source table.
    return BINS[sum(p < cut for cut in (0.05, 0.01, 0.001, 0.0001))]


def check_members(work, assoc, clumps):
    """Check member-level consistency. Standard .clumped has no individual r²."""
    bins = {index: Counter() for index in clumps}
    secondary = {index: set() for index in clumps}
    seen = set()
    for row in rows(work / "native/members.tsv", MEMBERS):
        index, snp = row["INDEX"], row["SNP"]
        require(index in clumps and snp in assoc and snp not in clumps and snp not in seen,
                f"Unexpected or duplicate member {index} / {snp}")
        seen.add(snp)
        a, b = assoc[index], assoc[snp]
        kb = (b.bp - a.bp) / 1000
        require(row["F"] == "1" and int(row["BP"]) == b.bp and float(row["P"]) == b.p,
                f"Member input mismatch {snp}")
        require(a.chrom == b.chrom and float(row["KB"]) == kb and abs(kb) < SETTINGS["kb"]
                and SETTINGS["r2"] < float(row["R2"]) <= 1 + 1e-12, f"Member LD/window {snp}")
        is_secondary = b.p < SETTINGS["p2"]
        require(row["BIN"] == bin_for(b.p) and row["SP2"] == str(is_secondary).lower(),
                f"Member bin/SP2 mismatch {snp}")
        bins[index][row["BIN"]] += 1
        if is_secondary:
            secondary[index].add(f"{snp}(1)")
    for index, report in clumps.items():
        require(bins[index].total() == int(report["TOTAL"]) and
                all(bins[index][name] == int(report[name]) for name in BINS),
                f"Member counts disagree with report for {index}")
        listed = [] if report["SP2"] == "NONE" else report["SP2"].split(",")
        require(len(listed) == len(secondary[index]) and set(listed) == secondary[index],
                f"SP2 members disagree with report for {index}")
    return dict(members=len(seen), sp2=sum(map(len, secondary.values())),
                bins={key: sum(c[key] for c in bins.values()) for key in BINS})


def check_verbose(work, exe):
    """Expose all member pairs, including p>=.01, using a second display-only threshold."""
    plink(work, exe, "all", "verbose", "--clump", "assoc.tsv", "--clump-verbose",
          "--clump-snp-field", "ID", "--clump-field", "P", "--clump-p2", "1",
          "--clump-p1", str(SETTINGS["p1"]), "--clump-kb", str(SETTINGS["kb"]),
          "--clump-r2", str(SETTINGS["r2"]))
    pairs = []
    lead = None
    for line in (work / "verbose.clumped").read_text().splitlines():
        fields = line.split()
        if not fields:
            continue
        if fields[0] == "(INDEX)":
            lead = fields[1]
        elif len(fields) == 6 and fields[0].startswith("rs"):
            require(lead is not None, "Missing verbose lead")
            pairs.append((lead, fields[0], fields[1], fields[2], fields[4], fields[5]))
    largest = dict(R2=0.0, KB=0.0, P=0.0)
    for ref, got in zip_longest(pairs, rows(work / "native/members.tsv", MEMBERS)):
        require(ref is not None and got is not None, "Verbose membership count mismatch")
        require((got["INDEX"], got["SNP"], got["F"]) == (ref[0], ref[1], ref[4]),
                f"Verbose pair mismatch for {ref[0]} / {ref[1]}")
        for key, reported in (("KB", ref[2]), ("R2", ref[3]), ("P", ref[5])):
            actual = float(got[key])
            tolerance = 0 if actual == 0 else 0.500001 * 10 ** (math.floor(math.log10(abs(actual))) - 2)
            error = abs(actual - float(reported))
            require(error <= tolerance, f"Verbose {key} mismatch for {ref[0]} / {ref[1]}: {actual} vs {reported}")
            largest[key] = max(largest[key], error)
    require(pairs, "No verbose pairs checked")
    return dict(verbose_pairs=len(pairs), max_abs_verbose_printed_error=largest)


def check_native_selection(work, java, jar):
    """Test the original FAM order independently of PLINK's --make-bed subset."""
    combined = work / "source"
    initial = work / "chr1.fam"
    order = sample_ids(initial, 6)
    shutil.copyfile(initial, combined.with_suffix(".fam"))
    with (combined.with_suffix(".bed").open("xb") as bed,
          combined.with_suffix(".bim").open("xb") as bim):
        bed.write(BED_HEADER)
        for chrom in range(1, 23):
            prefix = work / f"chr{chrom}"
            require(sample_ids(prefix.with_suffix(".fam"), 6) == order,
                    f"Unfiltered family order differs on chr{chrom}")
            bim.write(prefix.with_suffix(".bim").read_bytes().rstrip(b"\r\n") + b"\n")
            with prefix.with_suffix(".bed").open("rb") as data:
                require(data.read(3) == BED_HEADER, "Incorrect original BED encoding")
                shutil.copyfileobj(data, bed)
    flags = [arg for k, v in SETTINGS.items() for arg in ("--" + k, str(v))]
    run(work, java, "-jar", jar, "plink-clump", "--bfile", "source", "--input", "assoc.tsv",
        "--snp-field", "ID", "--keep", "keep.txt", *flags, "--out", "selected", "--no-config", "--no-log")
    for name in ("clumped.tsv", "members.tsv", "missing-index.tsv"):
        require(sha(work / "selected" / name) == sha(work / "native" / name),
                f"Native sample selection changed {name}")


def validate(archive, pop, work, java, jar, exe):
    def flags(prefix):
        return [arg for key, value in SETTINGS.items() for arg in (prefix + key, str(value))]

    assoc, counts = prepare(archive, pop, work, exe)
    plink(work, exe, "all", "original", "--clump", "assoc.tsv",
          "--clump-snp-field", "ID", "--clump-field", "P", *flags("--clump-"))
    run(work, java, "-jar", jar, "plink-clump", "--bfile", "all", "--input", "assoc.tsv",
        "--snp-field", "ID", "--p-field", "P", *flags("--"), "--out", "native", "--no-config", "--no-log")
    clumps, error = check_reports(work, assoc)
    counts.update(check_members(work, assoc, clumps))
    counts.update(check_verbose(work, exe))
    check_native_selection(work, java, jar)
    counts['matched_original_panel_keep'] = True
    counts.update(clumps=len(clumps), singletons=sum(c["TOTAL"] == "0" for c in clumps.values()),
                  max_abs_plink_printed_p_error=error, ordered_rows_matched=len(clumps))
    files = ("all.bed", "all.bim", "assoc.tsv", "original.clumped", "verbose.clumped", "native/clumped.tsv",
             "native/members.tsv")
    counts["sha256"] = {name: sha(work / name) for name in files}
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "plink", "archive", "newdir"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    java, jar, exe, archive = (p.resolve(strict=True) for p in
                               (args.java, args.jar, args.plink, args.archive))
    digest = sha(exe)
    require(digest in VERSIONS, "Expected a pinned PLINK 1.9 Win64 GWAS executable")
    require(sha(archive) == ARCHIVE, "BridgePRS 0.1 archive SHA-256 mismatch")
    out = args.newdir.resolve()
    out.mkdir(parents=True, exist_ok=False)
    result = dict(verifier_sha256=sha(Path(__file__)), jar_sha256=sha(jar),
                  plink_sha256=digest, plink_version=VERSIONS[digest], archive_sha256=ARCHIVE,
                  scope="P076 settings on BridgePRS 0.1 example data only",
                  checks="Ordered standard report with 3-significant-digit PLINK P, exact input "
                         "P in Java, ordered verbose pairs including printed LD, KB and P.",
                  settings=SETTINGS, populations={})
    with ZipFile(archive) as source:
        for pop in EXPECTED:
            comparison = out / pop
            comparison.mkdir()
            result["populations"][pop.upper()] = validate(source, pop, comparison, java, jar, exe)
    result["status"] = "PASS"
    with (out / "summary.json").open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
