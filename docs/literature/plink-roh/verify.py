# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native ROH reports with PLINK 1.9 on deterministic synthetic autosomes."""

import argparse
import collections
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import tempfile


def require(ok, reason):
    if not ok:
        raise AssertionError(reason)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def cases():
    # Chromosome number, marker count and initial spacing in bp.
    yield "default", [(1, 176, 13101), (12, 123, 11037)], []
    # Compare both marker minima. Only this option differs. After founder
    # MAF filtering split each chromosome after 50 retained sites with a >1 Mb gap.
    for n in (50, 51):
        yield f"p180-{n}", [(1, 169, 11733), (3, 107, 11231), (8, 108, 11231)], [
            "--maf", "0.05", "--homozyg-snp", str(n), "--homozyg-kb", "500",
            "--homozyg-window-snp", "50", "--homozyg-window-het", "1",
            "--homozyg-window-missing", "5", "--homozyg-window-threshold", "0.05"]
    yield "short-chromosomes", [(1, 49, 12300), (4, 50, 12300), (22, 64, 12300)], [
        "--homozyg-snp", "20", "--homozyg-kb", "100"]
    yield "tail-threshold", [(1, 5, 3000), (2, 10, 6100)], [
        "--homozyg-window-snp", "4", "--homozyg-window-threshold", "1",
        "--homozyg-snp", "2", "--homozyg-kb", "1"]
    for name, option, value in (("maf-tiny", "--maf", "1e-12"),
                                ("maf-quarter", "--maf", "0.2500000000005"),
                                ("threshold-tiny", "--homozyg-window-threshold", "1e-10")):
        yield name, [(1, 3, 1000)], ["--homozyg-window-snp", "3", "--homozyg-window-het", "0",
                                    "--homozyg-snp", "3", "--homozyg-kb", "1", option, value]
    yield "no-segments", [(1, 114, 12300), (2, 98, 13700)], []
    yield "het-gap-density", [(2, 184, 3211), (7, 81, 18223)], [
        "--homozyg-snp", "12", "--homozyg-kb", "20", "--homozyg-density", "15",
        "--homozyg-gap", "100", "--homozyg-het", "2", "--homozyg-window-snp", "12",
        "--homozyg-window-het", "2", "--homozyg-window-missing", "2",
        "--homozyg-window-threshold", "0.5"]
    yield "mixed", [(1, 263, 6713), (6, 21, 7585), (11, 163, 3690), (22, 277, 8110)], [
        "--homozyg-snp", "16", "--homozyg-kb", "35", "--homozyg-window-snp", "23",
        "--homozyg-window-het", "2", "--homozyg-window-missing", "3",
        "--homozyg-window-threshold", "0.55"]


def fixture(prefix, name, chromosomes):
    # The first family has a nonfounder. PLINK phenotypes 1 and 2 distinguish
    # controls and cases in .hom.summary.
    rng = random.Random(180045)
    people = {}
    with prefix.with_suffix(".fam").open("w", encoding="ascii", newline="\n") as fam:
        for i in range(37 if name == "mixed" else 7):
            fid, iid = f"F{0 if i < 3 else i}", f"I{i}"
            people[fid, iid] = i
            parents = "I0 I1" if i == 2 else "0 0"
            fam.write(f"{fid} {iid} {parents} {1+i%2} {1+i%2}\n")
    calls = {}
    with prefix.with_suffix(".bim").open("w", encoding="ascii", newline="\n") as bim, \
            prefix.with_suffix(".bed").open("wb") as bed:
        bed.write(b"\x6c\x1b\x01")
        for chrom, size, spacing in chromosomes:
            pos = 100
            for j in range(size):
                step = spacing
                if name == "het-gap-density":
                    step = {42: 99999, 97: 100000, 140: 100001}.get(j, step)
                if name.startswith("p180") and chrom in (3, 8) and j == 54:
                    step = 1000001
                pos += step
                marker = f"c{chrom}v{j}"
                bim.write(f"{chrom} {marker} 0 {pos} A G\n")
                # BED codes 0/3 homozygous, 2 heterozygous, 1 missing.
                row = [0, 0, 0, 2, 3, 0, 3]
                if name == "mixed":
                    row = row[:4]
                    for i in range(4, len(people)):
                        draw = rng.random()
                        het = 0.035 if ((j+i) // 52 + i) % 2 else 0.21
                        row.append(1 if draw < .07 else 2 if draw < .07+het else
                                   3 if draw < .60 else 0)
                else:
                    if j in (0, 1, 2, 3, 4, 5, 73, size-1):
                        row[4] = 1
                    if j % 43 in (3, 4):
                        row[5] = 2
                    if j % 31 == 9:
                        row[6] = 2
                    if name.startswith("p180") and j % 17 == 0:
                        # Presence only in the nonfounder must not raise founder MAF.
                        row = [0, 0, 3, 0, 0, 0, 0]
                if name == "maf-tiny" and j == 1:
                    row = [0] * len(people)
                if name == "maf-quarter" and j == 1:
                    row = [0, 0, 3, 2, 0, 0, 3]  # 3 copies among 12 founder alleles
                if name in ("no-segments", "threshold-tiny"):
                    row = [2] * len(people)
                calls[marker] = row
                packed = bytearray((len(row)+3)//4)
                for i, value in enumerate(row):
                    packed[i//4] |= value << (2*(i%4))
                bed.write(packed)
    return people, calls


def read(path, header, *, java=False):
    rows = []
    fields = header.split()
    lines = path.read_text(encoding="utf8").splitlines()
    require(lines, f"{path.name} lacks a header")
    for line, text in enumerate(lines, 1):
        cells = text.split("\t") if java else text.split()
        if line == 1:
            require(cells == fields, f"{path.name} header {cells!r}, expected {fields!r}")
        else:
            require(len(cells) == len(fields), f"{path.name} line {line}: {text!r}")
            rows.append(dict(zip(fields, cells)))
    return rows


def keyed(rows, fields):
    result = {}
    for row in rows:
        key = tuple(row[f] for f in fields.split())
        require(key not in result, f"duplicate {fields} key {key}")
        result[key] = row
    return result


def match(actual, expected, label):
    require(actual == expected, f"{label}: found {actual!r}, expected {expected!r}")


def same_keys(expected, reported, label):
    missing, extra = set(expected)-set(reported), set(reported)-set(expected)
    require(not missing and not extra, f"{label}: missing {sorted(missing)[:3]}, extra {sorted(extra)[:3]}")


def compare(folder, people, calls):
    native = folder/"native"
    ref = read(folder/"ref.hom", "FID IID PHE CHR SNP1 SNP2 POS1 POS2 KB NSNP DENSITY PHOM PHET")
    obs = read(native/"segments.tsv",
               "FID IID CHR SNP1 SNP2 POS1 POS2 BP KB NSNP DENSITY HOM HET MISSING PHOM PHET",
               java=True)
    samples = keyed(read(folder/"ref.hom.indiv", "FID IID PHE NSEG KB KBAVG"), "FID IID")
    totals = keyed(read(native/"samples.tsv", "FID IID NSEG TOTAL_KB MEAN_KB TOTAL_MB",
                        java=True), "FID IID")
    markers = keyed(read(folder/"ref.hom.summary", "CHR SNP BP AFF UNAFF"), "SNP")
    counts = keyed(read(native/"markers.tsv", "CHR SNP BP NSEG", java=True), "SNP")
    same_keys(people, samples, "PLINK sample IDs")
    same_keys(samples, totals, "sample IDs")
    same_keys(markers, counts, "post-filter marker IDs")
    index = {key[0]: i for i, key in enumerate(markers)}
    names = list(index)
    bp_sum, nseg = collections.Counter(), collections.Counter()
    covered = collections.Counter()
    keys = "FID IID CHR SNP1 SNP2 POS1 POS2 NSNP"
    expected, reported = keyed(ref, keys), keyed(obs, keys)
    same_keys(expected, reported, ".hom segments")
    for key in sorted(expected):
        segment, source = reported[key], expected[key]
        person = key[:2]
        bp = int(source["POS2"])-int(source["POS1"])+1
        n = int(source["NSNP"])
        ids = names[index[source["SNP1"]]:index[source["SNP2"]]+1]
        match(len(ids), n, f"{key} post-filter length")
        covered.update(ids)
        codes = [calls[s][people[person]] for s in ids]
        het, miss = codes.count(2), codes.count(1)
        hom = n-het-miss
        for field, value in (("BP", bp), ("HOM", hom), ("HET", het), ("MISSING", miss)):
            match(int(segment[field]), value, f"{key} {field}")
        # PLINK prints .hom floating fields with exactly three decimal places.
        for field, value in (("KB", bp/1000), ("DENSITY", bp/1000/n), ("PHOM", hom/n), ("PHET", het/n)):
            number = float(segment[field])
            require(math.isclose(number, value, rel_tol=1e-10, abs_tol=1e-12),
                    f"{key} {field}: Java {number}, computed {value}")
            require(abs(number-float(source[field])) <= .00050001,
                    f"{key} {field}: Java {number}, PLINK {source[field]}")
        bp_sum[person] += bp
        nseg[person] += 1
    for person, row in totals.items():
        source = samples[person]
        n, kb = nseg[person], bp_sum[person]/1000
        match(int(row["NSEG"]), int(source["NSEG"]), f"{person} PLINK NSEG")
        match(int(row["NSEG"]), n, f"{person} counted NSEG")
        if not n:
            match(row["MEAN_KB"], "NA", f"{person} empty mean")
            match(float(source["KBAVG"]), 0., f"{person} empty PLINK mean")
        for field, value in (("TOTAL_KB", kb), ("TOTAL_MB", kb/1000), ("MEAN_KB", kb/n if n else None)):
            if value is not None:
                require(math.isclose(float(row[field]), value, rel_tol=1e-10, abs_tol=1e-12),
                        f"{person} {field}: Java {row[field]}, computed {value}")
        # .hom.indiv uses six significant digits, unlike .hom.
        for field, value in (("KB", kb), ("KBAVG", kb/n if n else 0.)):
            require(math.isclose(float(source[field]), value, rel_tol=5.01e-6),
                    f"{person} {field}: PLINK {source[field]}, computed {value}")
    for key, row in counts.items():
        source = markers[key]
        for field in ("CHR", "BP"):
            match(row[field], source[field], f"{key} {field}")
        n = int(source["AFF"])+int(source["UNAFF"])
        match(int(row["NSEG"]), n, f"{key} PLINK AFF + UNAFF")
        match(n, covered[key[0]], f"{key} counted segments")
    return dict(samples=len(people), input_markers=len(calls), markers=len(markers),
                segments=len(expected), samples_with_segments=len(nseg), total_bp=sum(bp_sum.values()))


def run(command, folder):
    result = subprocess.run(command, cwd=folder, capture_output=True, timeout=180)
    require(result.returncode == 0, f"{command[0]} exit {result.returncode}: "
            + (result.stdout+result.stderr).decode(errors="replace")[-1400:])
    return result.stdout


def verify(args, temp):
    reference, jar = args.reference.resolve(), args.jar.resolve()
    version = run([reference, "--version"], temp).decode(errors="replace").strip()
    require(version.startswith("PLINK v1.9"), f"Expected PLINK 1.9, got {version!r}")
    reports = []
    for name, chromosomes, flags in cases():
        folder = temp/name
        folder.mkdir()
        prefix = folder/"input"
        people, calls = fixture(prefix, name, chromosomes)
        try:
            run([reference, "--bfile", prefix, "--homozyg", *flags,
                 "--memory", "128", "--threads", "1", "--out", "ref"], folder)
            run([args.java, "-jar", jar, "plink-tools", "--task", "roh",
                 "--bfile", prefix, *flags, "--out", folder/"native",
                 "--no-config", "--no-log"], folder)
            counts = compare(folder, people, calls)
            status = json.loads((folder/"native"/"analysis-status.json").read_text(encoding="utf8"))
            match(status["exit_code"], 0, "native exit")
            match(status["segments"], counts["segments"], "status count")
            match(status["status"], "completed" if counts["segments"] else "NO_RESULT", "status")
            if name.startswith("p180"):
                # Test membership of the exact boundary length, independent of total counts.
                spans = [line.split() for line in (folder/"ref.hom").read_text().splitlines()[1:]]
                sizes = {int(row[9]) for row in spans}
                match(50 in sizes, name == "p180-50", "50-marker inclusion")
                require(51 in sizes, "51-marker control absent")
            if name == "threshold-tiny":
                match(counts["segments"], len(people), "PLINK zero-hit threshold")
                require("zero required hits" in (folder/"native"/"WARNINGS.md").read_text(encoding="utf8"),
                        "missing threshold warning")
            elif name.startswith("maf-"):
                match(counts["markers"], 2, "MAF boundary")
                match(counts["segments"], 0, "incomplete window")
            elif name == "no-segments":
                match(counts["segments"], 0, "expected empty result")
            else:
                require(0 < counts["samples_with_segments"] < len(people), "missing positive or negative control")
            if name.startswith("p180"):
                require(counts["markers"] < len(calls), "MAF filter did not remove markers")
        except (AssertionError, OSError, KeyError, ValueError, subprocess.TimeoutExpired) as exc:
            raise AssertionError(f"{name}: {exc}") from exc
        reports.append(dict(case=name, options=flags, counts=counts,
                            inputs_sha256={s: sha(prefix.with_suffix(s)) for s in (".bed", ".bim", ".fam")},
                            native_sha256={f: sha(folder/"native"/f) for f in
                                           ("segments.tsv", "samples.tsv", "markers.tsv")}))
    by_case = {r["case"]: r for r in reports}
    lower, upper = by_case["p180-50"], by_case["p180-51"]
    match(lower["inputs_sha256"], upper["inputs_sha256"], "threshold comparison inputs")
    require(lower["counts"]["segments"] > upper["counts"]["segments"], "minimum count had no effect")
    return dict(jar_sha256=sha(jar), original_sha256=sha(reference),
                original_version=version, comparisons=reports)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("java", "jar", "reference", "out"):
        parser.add_argument("--"+flag, type=Path, required=True)
    args = parser.parse_args()
    for executable in (args.java, args.jar, args.reference):
        if not executable.is_file():
            parser.exit(3, f"SKIP3. Supply a readable path for {executable} and rerun the comparison.\n")
    args.java = args.java.resolve()
    if args.out.exists():
        parser.exit(2, "FAIL2. Choose a new JSON file for --out.\n")
    with tempfile.TemporaryDirectory() as tmp:
        result = verify(args, Path(tmp).resolve())
    with args.out.open("x", encoding="utf8", newline="\n") as out:
        json.dump(result, out, indent=2, sort_keys=True)
        out.write("\n")


if __name__ == "__main__":
    main()
