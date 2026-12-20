#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify PLINK 1.9 Gabriel blocks and their empirical lengths on the BridgePRS example.

Run offline with Python 3.11+, a local BridgePRS 0.1 archive and the project's
sealed Windows PLINK home. Only aggregate comparisons survive the temporary run.
"""
import argparse
from collections import Counter
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

from check_bridge import ARCHIVE, prepare, sha


class Unavailable(Exception):
    pass


class Mismatch(Exception):
    pass


def require(ok, reason):
    if not ok:
        raise Mismatch(reason)


def run(command, work, label, adapter=False):
    # Reports may contain restricted identifiers. Don't forward the tool's own log.
    result = subprocess.run(command, cwd=work, timeout=600,
                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    if adapter and result.returncode == 3:
        raise Unavailable(f"{label} skipped. Check access to the sealed PLINK home and the selected panel.")
    require(result.returncode == 0, f"{label} exited {result.returncode}. Check the build and options.")


def table(path, header):
    require(path.is_file(), f"Missing {path.name} after a successful run.")
    data = path.read_text(encoding="utf8").splitlines()
    require(data and data[0].split("\t") == header.split(), f"Unexpected header in {path.name}.")
    return [line.split("\t") for line in data[1:]]


def upstream(raw, details, index):
    """Resolve PLINK memberships against original BIM positions and archive order."""
    groups = raw.read_text(encoding="ascii").splitlines()
    lines = details.read_text(encoding="ascii").splitlines()
    require(lines and lines[0].split() == "CHR BP1 BP2 KB NSNPS SNPS".split(),
            "Unexpected PLINK .blocks.det header.")
    require(len(lines) == len(groups) + 1, "Raw PLINK block counts differ.")
    expected = []
    for num, (group, line) in enumerate(zip(groups, lines[1:]), 1):
        fields = line.split()
        require(len(fields) == 6, f"Invalid block detail row {num}.")
        chrom, left, right, kb, count, joined = fields
        members = joined.split("|")
        require(group.split() == ["*", *members], f"PLINK member order differs at block {num}.")
        require(len(members) == int(count) >= 2, f"Unexpected member count at block {num}.")
        region = [index[name] for name in members]
        require(all(row[0] == chrom for row in region)
                and all(a[2] < b[2] for a, b in zip(region, region[1:]))
                and region[0][1] == left and region[-1][1] == right,
                f"Block {num} disagrees with the BIM chromosome, position or marker order.")
        # PLINK's detailed report displays inclusive length in kilobases, rounded
        # to six significant figures. Always rank the exact integer span instead.
        length = int(right) - int(left) + 1
        require(length > 0 and math.isclose(float(kb), length / 1000, rel_tol=5.01e-6),
                f"Invalid reported length at block {num}.")
        expected.append([str(num), chrom, left, right, str(length), count, joined])
    return expected


def compare(work, folder, index):
    raw, details = work/"original.blocks", work/"original.blocks.det"
    for original, copy in ((raw, folder/"result.blocks"), (details, folder/"result.blocks.det")):
        require(original.is_file() and copy.is_file(), f"Missing paired {copy.name} output.")
        require(original.read_bytes() == copy.read_bytes(), f"Direct PLINK and adapter {copy.name} differ.")
    expected = upstream(raw, details, index)
    actual = table(folder/"blocks.tsv", "BLOCK CHR BP1 BP2 LENGTH_BP NSNPS SNPS")
    require(actual == expected, "Block membership, coordinates, count or order differs from PLINK.")
    lengths = [int(row[4]) for row in expected]
    n = len(lengths)
    counts = Counter(lengths)
    below = {}
    smaller = 0
    for length, repetitions in sorted(counts.items()):
        below[length] = smaller
        smaller += repetitions
    observed = table(folder/"lengths.tsv", "BLOCK LENGTH_BP N LESS EQUAL GREATER LE_FRACTION GE_FRACTION")
    require(len(observed) == n, "Length rank count differs from PLINK block count.")
    for num, (row, length) in enumerate(zip(observed, lengths), 1):
        less, equal = below[length], counts[length]
        greater = n - less - equal
        require(len(row) == 8 and list(map(int, row[:6])) == [num, length, n, less, equal, greater],
                f"Incorrect empirical counts at block {num}.")
        require(math.isclose(float(row[6]), (less + equal) / n, rel_tol=1e-14)
                and math.isclose(float(row[7]), (equal + greater) / n, rel_tol=1e-14),
                f"Incorrect inclusive tail fractions at block {num}.")
    return dict(blocks=n, block_members=sum(int(row[5]) for row in expected),
                chromosomes_with_blocks=len({row[1] for row in expected}),
                min_bp=min(lengths, default=None), max_bp=max(lengths, default=None),
                distinct_lengths=len(counts), tied_blocks=sum(c for c in counts.values() if c > 1),
                raw_sha256=sha(raw), raw_det_sha256=sha(details))


def verify(panel, case, work, index, runner, plink):
    directory = work/f"{panel}_{case}"
    directory.mkdir()
    folder = directory/"java"
    common = ["--bfile", work/"all", "--keep", work/(panel+".keep")]
    native = [*runner, *common, "--phenotype", "ignore"]
    direct = [plink, *common, "--autosome", "--blocks", "no-pheno-req"]
    if case == "changed":
        extra = ["--blocks-max-kb", "500", "--blocks-min-maf", "0.10"]
        direct.extend(["no-small-max-span", *extra])
        native.extend(["--small-span", "unlimited", *extra])
    run([*native, "--out", folder], directory, f"{panel} {case} adapter", adapter=True)
    run([*direct, "--memory", "768", "--threads", "1", "--out", "original"],
        directory, f"{panel} {case} original PLINK")
    return compare(directory, folder, index)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "home", "archive", "report"):
        parser.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    require(not args.report.exists() and not args.report.is_symlink(), "Choose a new report file.")
    if os.name != "nt":
        raise Unavailable("Use the Windows x86-64 host required by the sealed PLINK profile.")
    java, jar, home, archive = [p.resolve(strict=True) for p in (args.java, args.jar, args.home, args.archive)]
    lock = json.loads((Path(__file__).resolve().parents[1]/"plink-runtime-lock.json").read_text(encoding="utf8"))
    relative = lock["engines"]["plink1"]["executable"]
    plink = home/relative
    if not java.is_file() or not jar.is_file() or not plink.is_file() or not archive.is_file():
        raise Unavailable("Supply the Java executable, JAR, sealed PLINK installation and BridgePRS archive.")
    if sha(plink) != lock["files"][relative]:
        raise Unavailable("Restore the sealed PLINK 1.9 installation matching plink-runtime-lock.json.")
    require(sha(archive) == ARCHIVE, "Restore the pinned BridgePRS 0.1 archive.")
    jar_hash = sha(jar)
    runner = [java, "-jar", jar, "plink-tools", "--task", "blocks", "--operation", "call",
              "--home", home, "--no-log", "--no-config"]
    cases = {}
    with tempfile.TemporaryDirectory(prefix="Bridge blocks ") as tmp:
        work = Path(tmp).resolve()
        with zipfile.ZipFile(archive) as source:
            markers = prepare(source, work)
        index = {m[2]: (m[0], m[1], i) for i, m in enumerate(markers)}
        require({int(m[0]) for m in markers} == set(range(1, 23)), "The panel must cover 22 autosomes.")
        for panel in ("afr", "eur"):
            for case in ("default", "changed"):
                cases[f"{panel}_{case}"] = verify(panel, case, work, index, runner, plink)
            require(any(cases[f"{panel}_{case}"]["blocks"] for case in ("default", "changed")),
                    f"No blocks tested on the {panel} panel.")
    require(sha(jar) == jar_hash and sha(archive) == ARCHIVE and sha(plink) == lock["files"][relative],
            "Reference inputs changed during validation.")
    total = sum(r["blocks"] for r in cases.values())
    report = dict(status="PASS", jar_sha256=jar_hash, plink_sha256=lock["files"][relative],
                  archive_sha256=ARCHIVE, autosomes=22, input_variants=len(markers), founders_per_panel=1000,
                  raw_identical=True, total_blocks=total, cases=cases)
    with args.report.open("x", encoding="utf8", newline="\n") as dest:
        json.dump(report, dest, indent=2, sort_keys=True, allow_nan=False)
        dest.write("\n")
    print("PASS", len(cases), "comparisons and", total, "block rows.")


if __name__ == "__main__":
    try:
        main()
    except Unavailable as exc:
        print("SKIP3.", exc, file=sys.stderr)
        sys.exit(3)
    except (FileNotFoundError, PermissionError):
        print("SKIP3. Restore Java, the JAR, the sealed PLINK home and BridgePRS 0.1. "
              "Check access to temporary and report directories.", file=sys.stderr)
        sys.exit(3)
    except Mismatch as exc:
        print("FAIL2.", exc, "Check inputs and use a fresh report path.", file=sys.stderr)
        sys.exit(2)
    except (OSError, ValueError, KeyError, IndexError, subprocess.SubprocessError, zipfile.BadZipFile):
        print("FAIL2. Check the locked runtime, panel, report paths and PLINK output formats.", file=sys.stderr)
        sys.exit(2)
