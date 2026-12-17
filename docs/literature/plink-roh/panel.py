# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare all retained marker counts on a generated panel the size reported by P180."""
import argparse
from collections import Counter
from itertools import zip_longest
import json
from pathlib import Path
import tempfile

from verify import match, require, run, sha


N = 399_509
SAMPLES = 96
OPTIONS = ["--maf", "0.05", "--homozyg-snp", "51", "--homozyg-kb", "500",
           "--homozyg-window-snp", "50", "--homozyg-window-het", "1",
           "--homozyg-window-missing", "5", "--homozyg-window-threshold", "0.05"]


def write(prefix):
    with prefix.with_suffix(".fam").open("w", encoding="ascii", newline="\n") as f:
        for i in range(SAMPLES):
            f.write(f"F{i} I{i} 0 0 {i % 2 + 1} {i % 2 + 1}\n")
    # Each quartet keeps two opposed founder homozygotes. Other calls vary
    # along the chromosome in staggered stretches, including an all-het control.
    patterns = []
    for j in range(1024):
        packed = bytearray()
        for group in range(SAMPLES // 4):
            x = (j + 37 * group) % 1024
            a = 2 if x >= 440 or group == 0 else 1 if x % 19 == 0 else 0
            b = 1 if x % 310 < 13 else 2 if x % 91 == 0 else 3
            packed.append(12 | (a << 4) | (b << 6))
        patterns.append(packed)
    with prefix.with_suffix(".bim").open("w", encoding="ascii", newline="\n") as bim, \
            prefix.with_suffix(".bed").open("wb") as bed:
        bed.write(b"\x6c\x1b\x01")
        for i in range(N):
            chromosome, j = divmod(i, 18160)
            bim.write(f"{chromosome+1} v{i} 0 {1 + 6433*j} A G\n")
            bed.write(patterns[j % len(patterns)])


def rows(path):
    with path.open(encoding="utf8") as stream:
        keys = next(stream).split()
        for line in stream:
            if line.strip():
                yield dict(zip(keys, line.split(), strict=True))


def compare(folder):
    native = folder/"native"
    names = "FID IID CHR SNP1 SNP2 POS1 POS2 NSNP".split()
    counts, totals = Counter(), Counter()
    expected = set()
    for row in rows(folder/"ref.hom"):
        key = tuple(row[k] for k in names)
        require(key not in expected, "duplicate segment")
        expected.add(key)
        counts[row["IID"]] += 1
        totals[row["IID"]] += int(row["POS2"]) - int(row["POS1"]) + 1
    require(0 < len(counts) < SAMPLES, "missing a positive or negative control")
    for row in rows(native/"segments.tsv"):
        key = tuple(row[k] for k in names)
        require(key in expected, f"unexpected run {key}")
        expected.remove(key)
    match(len(expected), 0, "missing segment count")
    seen = set()
    for row in rows(native/"samples.tsv"):
        iid = row["IID"]
        require(iid not in seen, f"repeated ID {iid}")
        seen.add(iid)
        match(int(row["NSEG"]), counts[iid], iid)
        match(round(1000 * float(row["TOTAL_KB"])), totals[iid], iid)
    match(seen, {f"I{i}" for i in range(SAMPLES)}, "sample set")
    marker_count = 0
    for a, b in zip_longest(rows(folder/"ref.hom.summary"), rows(native/"markers.tsv")):
        require(a and b, "marker count mismatch")
        for k in ("CHR", "SNP", "BP"):
            match(a[k], b[k], k)
        match(a["SNP"], f"v{marker_count}", "marker order")
        match(int(b["NSEG"]), int(a["AFF"]) + int(a["UNAFF"]), a["SNP"])
        marker_count += 1
    match(marker_count, N, "post-MAF marker count")
    return dict(markers=N, samples=SAMPLES, genotypes=N*SAMPLES, runs=sum(counts.values()),
                samples_with_runs=len(counts), total_bp=sum(totals.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("java", "jar", "reference", "out"):
        parser.add_argument("--" + flag, type=Path, required=True)
    args = parser.parse_args()
    for exe in (args.java, args.jar, args.reference):
        if not exe.is_file():
            parser.exit(3, f"SKIP3. Supply the local file {exe} before testing.\n")
    if args.out.exists():
        parser.exit(2, "FAIL2. Select a new report path.\n")
    with tempfile.TemporaryDirectory() as d:
        folder = Path(d).resolve()
        prefix = folder/"panel"
        write(prefix)
        version = run([args.reference.resolve(), "--version"], folder).decode().strip()
        require(version.startswith("PLINK v1.9"), "Use a PLINK 1.9 executable")
        run([args.reference.resolve(), "--bfile", prefix, "--homozyg", *OPTIONS,
             "--memory", "256", "--threads", "1", "--out", "ref"], folder)
        run([args.java.resolve(), "-Xmx128m", "-jar", args.jar.resolve(), "plink-tools",
             "--task", "roh", "--bfile", prefix, *OPTIONS, "--out", folder/"native",
             "--no-config", "--no-log"], folder)
        results = compare(folder)
        results.update(jar_sha256=sha(args.jar), original_sha256=sha(args.reference),
                       original_version=version, options=OPTIONS, java_heap_mib=128,
                       synthetic=True, inputs_sha256={p.suffix: sha(p) for p in folder.glob("panel.*")},
                       tables_sha256={p.name: sha(p) for p in (folder/"native").glob("*.tsv")})
    with args.out.open("x", encoding="utf8", newline="\n") as dest:
        json.dump(results, dest, indent=2, sort_keys=True)
        dest.write("\n")


if __name__ == "__main__":
    main()
