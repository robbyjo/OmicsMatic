#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent synthetic controls for packaged Sequenza timing and trajectory calculations."""
import argparse
from collections import Counter
import csv
from fractions import Fraction
import hashlib
from itertools import groupby
import json
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory


SEED = 421209
TRAJECTORY = "tumor_id chrom start end majCN minCN n pre post pre_clock post_clock ratio segment"
GAPS = "tumor_id n_segments n_eligible min_ratio max_ratio gap hrd_prop hrd_bin"
CURVE = "tumor_id segment ratio cumulative anchor"
SEGMENTS = "tumor_id #CHROM start_pos end_pos majCN minCN"
MUTATIONS = "tumor_id #CHROM POS mutCN"
MASK = ("chr2", 3_000_000, 3_500_000)
EPS = Fraction(1, 10**11)


def require(test, message):
    if not test:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def save(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)
    return path


def check(path, header, rows):
    with path.open(encoding="utf-8", newline="") as stream:
        records = csv.reader(stream, delimiter="\t")
        names = next(records, [])
        require(names == header.split(), f"Unexpected columns in {path.name}")
        actual = list(records)
    require(len(actual) == len(rows), f"Unexpected {path.name} row count")
    for i, (got, wanted) in enumerate(zip(actual, rows, strict=True), 1):
        for name, x, y in zip(names, got, wanted, strict=True):
            if isinstance(y, Fraction):
                ok = x != "NA" and abs(Fraction(x) - y) <= EPS
            else:
                ok = x == str(y)
            require(ok, f"{path.name} row {i}, {name}: expected {y}, got {x}")


def invoke(args, work, case, mode, expected=0, **options):
    dest = work / case
    cmd = [args.java, "-jar", args.jar, "sequenza", mode, "--out", dest, "--no-config"]
    # The dispatcher leaves --no-log in the legacy fit arguments with --version.
    # Bound any fit log to this isolated temporary working directory.
    if mode != "fit":
        cmd.append("--no-log")
    for key, value in options.items():
        cmd.extend(["--" + key.replace("_", "-"), str(value)])
    proc = subprocess.run(cmd, cwd=work, capture_output=True, encoding="utf-8", errors="replace", timeout=180)
    require(proc.returncode == expected, f"{case} exited {proc.returncode}. {(proc.stdout + proc.stderr)[-600:]}")
    require((dest / "analysis-status.json").is_file(), f"{case} missing status")
    status = json.loads((dest / "analysis-status.json").read_bytes())
    require(status["exit_code"] == expected, f"{case} status disagreement")
    if expected:
        for name in ("trajectory.tsv", "gaps.tsv", "cumulative.tsv", "assignments.tsv", "segments.tsv"):
            require(not (dest / name).exists(), f"{case} left partial results")
    return dest


def oracle(segments, mutations, weights, hrd):
    """Count strict interior mutations by a direct scan, retaining exact rational ratios."""
    events, gaps, curves = [], [], []
    counts = Counter()
    for tumor, chrom, left, right, major, minor in segments:
        if major == minor:
            counts["balanced"] += 1
            continue
        if chrom == MASK[0] and left >= MASK[1] - 10**6 and right <= MASK[2] + 10**6:
            counts["masked"] += 1
            continue
        values = [Fraction(x) for t, c, p, x in mutations if (t, c) == (tumor, chrom) and left < p < right]
        n = len(values)
        if not n:
            counts["empty"] += 1
            continue
        before = sum(4 * v > 3 * major for v in values)
        after = n - before
        counts["threshold_ties"] += sum(4 * v == 3 * major for v in values)
        counts.update(pre=before, post=after)
        weight = weights[tumor]
        a, b = ("NA", "NA") if weight == "NA" else (Fraction(weight) * before / 100, Fraction(weight) * after / 100)
        ratio = Fraction(before, n) if weight not in (0, "NA") else "NA"
        counts["undefined"] += int(ratio == "NA")
        events.append((tumor, chrom, left, right, major, minor, n, before, after, a, b, ratio,
                       f"{chrom}:{left}-{right}"))
    events.sort(key=lambda e: (e[0], 23 if e[1] == "chrX" else int(e[1][3:]), e[2]))
    for tumor, group in groupby(events, lambda e: e[0]):
        all_rows = list(group)
        gained = [r for r in all_rows if r[4] >= 2 and r[11] != "NA"]
        times = [r[11] for r in gained if 0 < r[11] < 1]
        bounds = (min(times), max(times), max(times) - min(times)) if times else ("NA",) * 3
        prop = hrd.get(tumor, "NA")
        flag = "NA" if prop == "NA" else int(Fraction(str(prop)) > Fraction(1, 5))
        gaps.append((tumor, len(all_rows), len(times), *bounds, prop if flag == "NA" else Fraction(str(prop)), flag))
        path = sorted((r for r in gained if r[6] > 10), key=lambda r: r[11])
        counts["tied_points"] += len(path) - len({r[11] for r in path})
        total = Fraction(0)
        for row in path:
            total += row[11]
            curves.append((tumor, row[12], row[11], total, 0))
        if path:
            curves.append((tumor, "NA", Fraction(1), total, 1))
            counts["anchors"] += 1
    counts.update(events=len(events), tumors=len(gaps), curve_rows=len(curves))
    return (events, gaps, curves), dict(counts)


def compare(dest, tables):
    for name, header, expected in zip(("trajectory", "gaps", "cumulative"), (TRAJECTORY, GAPS, CURVE),
                                      tables, strict=True):
        check(dest / (name + ".tsv"), header, expected)


def assignments(dest, segments, mutations):
    """Independently audit every input point, including excluded and threshold-equal rows."""
    expected = []
    methods = Counter()
    for i, (tumor, chrom, pos, copy) in enumerate(mutations, 1):
        matches = [(a, b, major, minor) for t, c, a, b, major, minor in segments
                   if (t, c) == (tumor, chrom) and a < pos < b]
        segment = cutoff = script = paper = "NA"
        status = "OUTSIDE"
        if matches:
            (left, right, major, minor), = matches
            segment = f"{chrom}:{left}-{right}"
            if major == minor:
                status = "BALANCED"
            elif chrom == MASK[0] and MASK[1] - 10**6 <= left < right <= MASK[2] + 10**6:
                status = "CENTROMERE"
            else:
                status = "ASSIGNED"
                cutoff = Fraction(3 * major, 4)
                script = "PRE" if copy > cutoff else "POST"
                paper = script if copy > cutoff or Fraction(3, 4) < copy < cutoff else "UNCLASSIFIED"
                methods[paper] += 1
        expected.append((i, tumor, chrom, pos, segment, Fraction(copy), cutoff, script, paper, status))
    check(dest / "assignments.tsv", "row tumor_id #CHROM POS segment mutCN cutoff script methods status", expected)
    return dict(methods_pre=methods["PRE"], methods_post=methods["POST"],
                methods_unclassified=methods["UNCLASSIFIED"])


def generate():
    rng = random.Random(SEED)
    segments, variants = [], []
    tumors = [f"T{i:02}" for i in range(10)]
    weights = dict(zip(tumors, (25, 50, 100, 6.25, 12.5, 75, 0, "NA", 25, 50), strict=True))
    hrd = dict(zip(tumors[:-1], (0.2, 0.2001, 0, 1, "NA", 0.18, 0.26, 0.42, 0.1), strict=True))
    for tumor in tumors:
        # Fixed ties on chr2 and chr10 test numeric chromosome order. The two
        # flanking chr2 intervals only partially intersect the padded mask.
        fixed = [
            ("chr1", 100, 900, 1, 0, 16, 4),
            ("chr1", 901, 1700, 3, 1, 10, 1),
            ("chr1", 1800, 2600, 2, 2, 15, 7),
            ("chr1", 2800, 3600, 4, 1, 0, 0),
            ("chr2", 1_999_000, 2_001_000, 3, 1, 12, 6),
            ("chr2", 2_200_000, 2_201_000, 4, 1, 16, 2),
            ("chr2", 4_499_000, 4_501_000, 3, 0, 11, 0),
            ("chr10", 300, 1500, 4, 1, 12, 6),
            ("chrX", 100, 3000, 3, 0, 13, 13),
        ]
        for j in range(6):
            n = rng.randint(2, 35)
            fixed.append(("chr3", 5000 + j * 2000, 6000 + j * 2000, rng.randint(2, 7),
                          rng.randrange(2), n, rng.randint(1, n - 1)))
        for chrom, start, end, major, minor, n, pre in fixed:
            segments.append((tumor, chrom, start, end, major, minor))
            cutoff = 0.75 * major
            for i, pos in enumerate(rng.sample(range(start + 1, end), n)):
                value = cutoff + 0.125 if i < pre else (cutoff if i == pre else (1.0 if i % 2 and major > 1 else 0.125))
                variants.append((tumor, chrom, pos, value))
            for edge in (start, end):
                variants.append((tumor, chrom, edge, cutoff + 0.125))
    rng.shuffle(segments)
    rng.shuffle(variants)
    return segments, variants, weights, hrd


def paired(args, work):
    segments, mutations, weights, hrd = generate()
    expected, counts = oracle(segments, mutations, weights, hrd)
    require(counts["tied_points"] >= 8 and counts["undefined"] > 0 and counts["threshold_ties"] > 0,
            "Fixture must exercise ties and undefined clocks")
    inputs = dict(segments=save(work / "segments.tsv", SEGMENTS, segments),
                  mutations=save(work / "points.tsv", MUTATIONS, mutations),
                  signatures=save(work / "weights.tsv", "tumor_id v3_1", weights.items()),
                  hrd=save(work / "hrd.tsv", "tumor_id prop", hrd.items()),
                  centromeres=save(work / "mask.tsv", "chromosome exclude_start exclude_end", [MASK]))
    timing = invoke(args, work, "matched", "timing", **inputs)
    compare(timing, expected)
    counts.update(assignments(timing, segments, mutations))
    replay = invoke(args, work, "replay", "trajectory", input=timing / "trajectory.tsv", hrd=inputs["hrd"])
    compare(replay, expected)
    counts.update(input_segments=len(segments), input_mutations=len(mutations),
                  boundary_mutations=2 * len(segments), tables_checked=7)
    return counts, inputs, timing


def negatives(args, work, inputs, timing):
    duplicate = save(work / "duplicate.tsv", "tumor_id v3_1", [("T01", 10), ("T01", 20)])
    invalid = save(work / "invalid.tsv", "tumor_id prop", [("T00", 1.01)])
    invoke(args, work, "duplicate", "timing", 2, **(inputs | {"signatures": duplicate}))
    invoke(args, work, "absent", "timing", 3, **(inputs | {"mutations": work / "missing.tsv"}))
    source = timing / "trajectory.tsv"
    invoke(args, work, "bad-hrd", "trajectory", 2, input=source, hrd=invalid)
    invoke(args, work, "absent-trajectory", "trajectory", 3, input=work / "missing.tsv")
    with source.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.reader(stream, delimiter="\t"))[1:]
    overlap = save(work / "overlap.tsv", TRAJECTORY, [rows[0], rows[0]])
    invoke(args, work, "overlap", "trajectory", 2, input=overlap)
    rows[0][11] = "0.91"
    wrong = save(work / "wrong.tsv", TRAJECTORY, rows)
    invoke(args, work, "wrong-ratio", "trajectory", 2, input=wrong)
    return dict(fail2=4, skip3=2, checked_no_partial_tables=True)


def fitted(args, work):
    # Generate noiseless diploid-normal mixtures at a grid point with five
    # unbalanced states. No fitted value is used in the independent oracle.
    purity = Fraction(3, 5)
    states = [(2, 0), (2, 1), (3, 0), (3, 1), (4, 2)]
    observed, segments, variants, expected_cn = [], [], [], []
    for i, (major, minor) in enumerate(states, 1):
        chrom = f"chr{i}"
        mixture = purity * (major + minor) + (1 - purity) * 2
        baf = (purity * minor + (1 - purity)) / mixture
        observed.append((i, 1, 4_000_001, float(baf), 40, 0.005, float(mixture / 2), 80, 0.005))
        segments.append(("FIT", chrom, 1, 4_000_001, major, minor))
        for j in range(1, 16):
            pos, vaf = j * 100, Fraction(j, 16)
            variants.append(("FIT", chrom, pos, float(vaf), 2))
            expected_cn.append(("FIT", chrom, pos, vaf * mixture / purity))
    header = "chromosome start.pos end.pos Bf N.BAF sd.BAF depth.ratio N.ratio sd.ratio"
    fit = invoke(args, work, "fit", "fit", segments=save(work / "measured.tsv", header, observed),
                 sex="female", version="3.0.0", average_depth_ratio=1)
    with (fit / "fit.tsv").open(encoding="utf-8") as stream:
        estimates = list(csv.DictReader(stream, delimiter="\t"))
    require(len(estimates) == 1 and abs(Fraction(estimates[0]["cellularity"]) - purity) < EPS
            and Fraction(estimates[0]["ploidy"]) == 2, "Synthetic fit optimum changed")
    with (fit / "calls.tsv").open(encoding="utf-8") as stream:
        calls = list(csv.DictReader(stream, delimiter="\t"))
    require(len(calls) == len(states) and all(r["status"] == "CALLED" for r in calls)
            and [(int(r["A"]), int(r["B"])) for r in calls] == states, "Synthetic allele states changed")
    run = invoke(args, work, "fit-timing", "timing", calls=fit / "calls.tsv", purity=fit / "fit.tsv",
                 signatures=save(work / "fit-weights.tsv", "tumor_id v3_1", [("FIT", 25)]),
                 mutations=save(work / "vaf.tsv", "tumor_id #CHROM POS vaf normalCN", variants))
    expected, counts = oracle(segments, expected_cn, {"FIT": 25}, {})
    compare(run, expected)
    counts.update(assignments(run, segments, expected_cn))
    counts.update(checked_mutation_copies=len(expected_cn), fitted_purity=float(purity), fitted_ploidy=2)
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists() and not args.out.is_symlink(), "Use a fresh --out directory")
    args.java = args.java.resolve(strict=True)
    args.jar = args.jar.resolve(strict=True)
    digest = sha(args.jar)
    with TemporaryDirectory(prefix="timing-control-") as tmp:
        work = Path(tmp)
        counts, inputs, timing = paired(args, work)
        report = dict(status="PASS", jar_sha256=digest, seed=SEED, absolute_tolerance=float(EPS),
                      matched=counts, fitted=fitted(args, work), failures=negatives(args, work, inputs, timing))
    require(sha(args.jar) == digest, "JAR changed during verification")
    args.out.mkdir()
    with (args.out / "control.json").open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    print("PASS. Synthetic timing, trajectory replay, fitted calls and negative controls.")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print("SKIP3. Check the Java executable and JAR.", exc, file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, KeyError, ArithmeticError, csv.Error, subprocess.SubprocessError) as exc:
        print("FAIL2. Check the control discrepancy and use a fresh output directory.", exc, file=sys.stderr)
        sys.exit(2)
