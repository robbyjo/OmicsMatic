#!/usr/bin/env python3
"""Cross-check Java hard-call LD on the public BridgePRS example. No network or installation."""
import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import struct
import subprocess
import tempfile
import zipfile

ARCHIVE = "caa1332d4664f5159519fe9bd4b26d5ffaac2277945bc743508045c7d1e3369e"
PLINK = "6e39ff6fd81b854e650958ba1622820647acc9ba6c9813bdd5c7b7cf661a5e3a"
ROOT = "clivehoggart-BridgePRS-fc7eb56/data/1000G_sample/"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def prepare(z, work):
    fam = z.read(ROOT+"chr1.fam")
    rows = [row.split() for row in fam.splitlines()]
    people = {tuple(row[:2]) for row in rows}
    require(len(rows) == len(people) == 3000 and all(row[2:4] == [b"0", b"0"] for row in rows),
            "Unexpected FAM order or nonfounders")
    (work/"all.fam").write_bytes(fam)
    markers = []
    with (work/"all.bed").open("wb") as bed, (work/"all.bim").open("wb") as bim:
        bed.write(b"\x6c\x1b\x01")
        for chrom in range(1, 23):
            name = ROOT+f"chr{chrom}"
            require(z.read(name+".fam") == fam, "Chromosomes differ in FAM order")
            raw = z.read(name+".bed")
            lines = z.read(name+".bim").decode("ascii").splitlines()
            require(raw[:3] == b"\x6c\x1b\x01" and len(raw) == 3 + len(lines)*750, "BED size or mode")
            bed.write(raw[3:])
            prev = -1
            for line in lines:
                c, key, _, bp, a1, a2 = line.split()
                require(int(c) == chrom and prev <= int(bp), "BIM order or chromosome")
                markers.append((c, bp, key, a1, a2))
                prev = int(bp)
                bim.write((line+"\n").encode("ascii"))
    require(len(markers) == len({r[2] for r in markers}) == 19734, "BIM variant identities")
    first = [r[2] for r in markers if r[0] == "1"]
    require(len(first) == 1554, "Chromosome 1 count")
    (work/"extract.txt").write_text("\n".join(reversed(first))+"\n", encoding="ascii")
    for pop in ("afr", "eur"):
        keep = z.read(ROOT+pop+".ids.txt")
        ids = [tuple(r.split()) for r in keep.splitlines()]
        require(len(set(ids)) == len(ids) == 1000 and set(ids) <= people, "Unknown sample ID")
        (work/(pop+".keep")).write_bytes(keep)
    return markers


def compare_table(plink, java, markers):
    with (java/"markers.tsv").open(encoding="utf8") as stream:
        order = [(r["CHR"], r["BP"], r["SNP"], r["A1"], r["A2"])
                 for r in csv.DictReader(stream, delimiter="\t")]
        require(order == markers, "Selected marker order or labels changed")
    n = ge_half = gt_four_fifths = 0
    largest = 0.
    with plink.open() as a, (java/"plink.ld").open() as b:
        require(next(a).split() == next(b).split() == "CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2".split(),
                "Wrong report header")
        for left, right in itertools.zip_longest(a, b):
            require(left and right, "Pair count differs")
            x, y = left.split(), right.split()
            require(len(x) == len(y) == 7 and x[:6] == y[:6], f"Pair mismatch at {n+1}")
            shown, value = float(x[6]), float(y[6])
            require(math.isclose(shown, value, rel_tol=5.01e-6, abs_tol=1e-15),
                    f"Printed r2 differs at {n+1}: {shown} vs {value}")
            largest = max(largest, abs(shown-value))
            n += 1
            ge_half += value >= 0.5
            gt_four_fifths += value > 0.8
    with (java/"pair-audit.tsv").open() as f:
        audit = csv.DictReader(f, delimiter="\t")
        tally = {}
        for r in audit:
            tally[r["STATUS"]] = tally.get(r["STATUS"], 0) + 1
        require(tally.get("PASS") == n > 0, "Pair audit differs")
    return dict(rows=n, outcomes=tally, max_abs_printed_difference=largest,
                java_ge_half=ge_half, java_gt_four_fifths=gt_four_fifths)


def compare_square(plink, java, markers):
    selected = [m for m in markers if m[0] == "1"]
    n = len(selected)
    with (java/"markers.tsv").open(encoding="utf8") as stream:
        order = [(r["CHR"], r["BP"], r["SNP"], r["COUNTED_ALLELE"], r["A2"])
                 for r in csv.DictReader(stream, delimiter="\t")]
        require(order == selected, "Signed allele or matrix order mismatch")
    largest = 0.
    missing = negative = 0
    row = struct.Struct(f"<{n}d")
    with plink.open("rb") as f, (java/"plink.ld.bin").open("rb") as g:
        for i in range(n):
            x = row.unpack(f.read(row.size))
            y = row.unpack(g.read(row.size))
            for j, (a, b) in enumerate(zip(x, y)):
                if math.isnan(a) and math.isnan(b):
                    missing += 1
                    continue
                if not math.isfinite(a) or not math.isfinite(b) or abs(a-b) > 5e-14:
                    raise ValueError(f"Signed r differs at {i},{j}: {a} vs {b}")
                negative += b < 0
                largest = max(largest, abs(a-b))
        require(not f.read(1) and not g.read(1), "Trailing matrix data")
    return dict(variants=n, cells=n*n, undefined=missing, negative=negative, max_abs_error=largest)


def run(cmd, work):
    p = subprocess.run(cmd, cwd=work, capture_output=True, timeout=600)
    require(p.returncode == 0, f"Exit {p.returncode} {p.stderr[-750:]!r}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "java", "jar", "plink", "report"):
        parser.add_argument("--"+name, type=Path, required=True)
    a = parser.parse_args()
    jar, plink, java = [f.resolve(strict=True) for f in (a.jar, a.plink, a.java)]
    require(not a.report.exists(), "Supply a fresh report path")
    require(sha(a.archive) == ARCHIVE and sha(plink) == PLINK, "Expected pinned BridgePRS 0.1 and PLINK 1.9.2")
    digest = sha(jar)
    panels = {}
    with tempfile.TemporaryDirectory(prefix="Bridge LD ") as scratch:
        work = Path(scratch)
        with zipfile.ZipFile(a.archive) as z:
            markers = prepare(z, work)
        for pop in ("afr", "eur"):
            common = ["--bfile", "all", "--keep", pop+".keep"]
            upstream = [plink, *common, "--memory", "256", "--threads", "1", "--keep-allele-order"]
            native = [java, "-jar", jar, "plink-tools", "--task", "ld", *common, "--no-log", "--no-config"]
            filt = ["--ld-window", "99999", "--ld-window-kb", "500", "--ld-window-r2", "0"]
            run([*upstream, "--r2", *filt, "--out", pop+"pairs"], work)
            run([*native, "--format", "table", "--stat", "r2", *filt, "--out", pop+"table"], work)
            table = compare_table(work/(pop+"pairs.ld"), work/(pop+"table"), markers)
            extract = ["--extract", "extract.txt"]
            run([*upstream, *extract, "--r", "square", "bin", "--out", pop+"matrix"], work)
            run([*native, *extract, "--format", "square", "--stat", "r", "--encoding", "bin",
                 "--out", pop+"square"], work)
            matrix = compare_square(work/(pop+"matrix.ld.bin"), work/(pop+"square"), markers)
            panels[pop] = dict(founders=1000, autosomal_variants=len(markers), table=table, matrix=matrix)
    require(sha(jar) == digest and sha(plink) == PLINK and sha(a.archive) == ARCHIVE, "Inputs changed")
    report = dict(status="PASS", jar_sha256=digest, plink_sha256=PLINK, archive_sha256=ARCHIVE, panels=panels)
    with a.report.open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print("PASS", panels)


if __name__ == "__main__":
    main()
