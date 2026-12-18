# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline FusionMap report comparison using pinned public human examples.

This tests report processing. The Ge et al. denominator is an arithmetic
control, independent of the sequencing depths of these example reports.
The positional check assumes comparable coordinates solely for the comparison.
It cannot establish assembly, orientation, sample identity or biological truth.
"""

import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile


REPORT = "FusionDetection.FusionReport.Table.txt"
FILES = [REPORT, "Edgreen_fm.txt", "mcf7.FMFusionReport", "edgren.stat.detection.txt"]
SCORES = "row id unique seeds rescued support distance pattern canonical srpkm decision".split()
GROUPS = "group rows seeds rescued support representative status srpkm".split()
NORMALIZE = ["--read-length", "75", "--mapped-reads", "33000000", "--mismatches", "2"]
FORWARD = {"GT-AG", "GC-AG", "AT-AC"}
REVERSE = {"CT-AC", "CT-GC", "GT-AT"}
LAND = {"CanonicalPattern", "CanonicalPattern[Major]", "CanonicalPattern[Minor]"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def table(data):
    return [line.split("\t") for line in data.decode("utf-8").splitlines()]


def encode(rows):
    return "".join("\t".join(row) + "\n" for row in rows).encode("utf-8")


def inputs(folder):
    pins = json.loads(Path(__file__).with_name("sources.json").read_text(encoding="utf-8"))
    require([pin["name"] for pin in pins] == FILES, "Check the sources.json file list")
    tables = []
    for pin, size in zip(pins, (32, 69, 13, 27)):
        name = pin["name"]
        data = (folder / name).read_bytes()
        require(len(data) == pin["bytes"] and digest(data) == pin["sha256"],
                f"Length or SHA-256 mismatch for {name}. Restore the file pinned in sources.json.")
        rows = table(data)
        require(len(rows) == size + 1, f"Unexpected size of {name}")
        tables.append(rows)
    return tables


def execute(args, target, mode, path, options):
    cmd = [args.java, "-jar", args.jar, "fusionmap", mode, "--input", path, "--out", target, *options]
    run = subprocess.run(cmd)
    if run.returncode == 3:
        raise FileNotFoundError(f"Restore inputs for {target.name}")
    require(run.returncode == 0, f"Review Java diagnostics for {target.name}")
    status = json.loads((target / "analysis-status.json").read_text(encoding="utf-8"))
    require(status["status"] == "completed" and status["exit_code"] == 0,
            f"Unexpected status in {target.name}")


def check_rate(value, seeds, normalize, context):
    if normalize:
        # Published arithmetic example with anchor 25, length 75 and 2 mismatches.
        expected = seeds * 1_000_000_000 / (33_000_000 * 30)
        require(math.isclose(float(value), expected, rel_tol=1e-12), f"{context} SRPKM differs")
    else:
        require(value == "", f"{context} unexpected SRPKM")


def check_filter(args, work, label, source, raw, profile="all", exclude=False, normalize=False):
    target = work / label
    options = ["--profile", profile] if profile != "all" else []
    if exclude:
        options.append("--exclude-flagged")
    if normalize:
        options.extend(NORMALIZE)
    execute(args, target, "filter", args.inputs / source, options)
    scores = (target / "scores.tsv").read_bytes()
    header, *observed = table(scores)
    require(header == SCORES and len(observed) == len(raw) - 1, f"{label} unexpected score layout")
    modern = len(raw[0]) == 26
    retained = [raw[0]]
    counts = Counter()
    for n, (row, result) in enumerate(zip(raw[1:], observed), 1):
        context = f"{label} row {n}"
        unique, seeds, rescued = map(int, row[1:4])
        distance = abs(int(row[6]) - int(row[8])) if row[5] == row[7] else -1
        pattern = row[19 if modern else 18]
        canonical = pattern in FORWARD or (not modern and pattern in REVERSE)
        if modern:
            require(distance == int(row[23]), f"{context} reported distance disagrees")
            require(canonical == (row[20] in LAND), f"{context} reported pattern class disagrees")
        counts.update(unique=unique, seeds=seeds, rescued=rescued, canonical=int(canonical))
        keep = True
        if profile == "ge2011":
            keep = seeds >= 1 and rescued >= 1 and unique >= 2 and (distance < 0 or distance > 5000)
        if profile == "land":
            keep = row[20] in LAND and row[22] == "InFrame" and row[24] == "Both"
        if exclude and row[25]:
            keep = False
        expected = [str(n), row[0], *row[1:4], str(seeds + rescued), str(distance),
                    pattern, str(canonical).lower()]
        require(len(result) == len(SCORES) and result[:-2] == expected, f"{context} scores differ")
        check_rate(result[-2], seeds, normalize, context)
        require(result[-1] and ((result[-1] == "KEEP") == keep), f"{context} decision differs")
        if keep:
            retained.append(row)
    data = (target / REPORT).read_bytes()
    require(data == encode(retained), f"{label} retained rows, order or fields differ")
    return dict(input_rows=len(observed), output_rows=len(retained) - 1, **counts,
                report_sha256=digest(data), scores_sha256=digest(scores), normalized=normalize)


def aggregate(args, work, pooled):
    # Synthetic disjoint support, never inferred fuzzy groups in real samples.
    evidence = {
        "seed": [("s1", 2, 10), ("s2", 3, 1)],
        "rescue": [("r1", 1, 9), ("r2", 3, 1), ("r3", 3, 5)],
        "tie": [("t1", 2, 3), ("t2", 2, 3)],
        "singleton": [("u1", 1, 1)],
    }
    rows = [pooled[0]]
    mapping = [["group", "fusion_id"]]
    for group, members in evidence.items():
        for ident, seeds, rescued in members:
            example = pooled[1].copy()
            example[:4] = [ident, "2", str(seeds), str(rescued)]
            for index in (6, 8):
                example[index] = str(int(example[index]) + len(rows))
            rows.append(example)
            mapping.append([group, ident])
    source = work / "synthetic.tsv"
    groups = work / "membership.tsv"
    source.write_bytes(encode(rows))
    groups.write_bytes(encode(mapping))
    target = work / "aggregated"
    execute(args, target, "aggregate", source, ["--groups", groups, *NORMALIZE])
    data = (target / "groups.tsv").read_bytes()
    header, *observed = table(data)
    require(header == GROUPS and len(observed) == len(evidence), "Unexpected group table")
    require({r[0] for r in observed} == set(evidence), "Missing or repeated group")
    winners = {}
    for result in observed:
        group = result[0]
        members = evidence[group]
        seeds = sum(t[1] for t in members)
        rescued = sum(t[2] for t in members)
        best = max(t[1:] for t in members)
        top = [t[0] for t in members if t[1:] == best]
        resolved = len(top) == 1
        winner = top[0] if resolved else ""
        expected = [group, str(len(members)), str(seeds), str(rescued), str(seeds + rescued),
                    winner, "RESOLVED" if resolved else "TIE"]
        require(result[:-1] == expected, f"{group} group counts or representative differ")
        check_rate(result[-1], seeds, True, group)
        winners[group] = winner
    ties = sum(winner == "" for winner in winners.values())
    return dict(groups=len(observed), resolved=len(observed) - ties, ties=ties, representatives=winners,
                groups_sha256=digest(data), synthetic=True)


def intervals(pooled, regions):
    """Test unordered, inclusive containment. Retain unassessable source intervals."""
    missing, malformed, hits, reported = {}, {}, {}, []
    for n, row in enumerate(regions[1:], 1):
        number = str(n)
        if row[6] != "NA":
            reported.append(number)
        pair = row[2:4]
        if "NA" in pair:
            missing[number] = pair
            continue
        parsed = [re.fullmatch(r"chr([^:]+):(\d+)-(\d+)", item) for item in pair]
        if not all(parsed) or any(int(m[2]) < 1 or int(m[3]) < int(m[2]) for m in parsed):
            malformed[number] = pair
            continue
        a, b = parsed

        def contains(interval, chromosome, position):
            return chromosome == interval[1] and int(interval[2]) <= int(position) <= int(interval[3])

        for index, event in enumerate(pooled[1:], 1):
            if any(contains(x, event[5], event[6]) and contains(y, event[7], event[8])
                   for x, y in ((a, b), (b, a))):
                hits.setdefault(number, []).append(index)
    require(set(missing) == {"8"} and set(malformed) == {"16"}, "Interval exceptions changed")
    require(hits == {"1": [59], "3": [68], "18": [32], "24": [33, 34, 35, 36]}
            and set(hits) == set(reported), "Check pooled coordinates and reported interval matches")
    return dict(rows=len(regions) - 1, evaluable=len(regions) - 1 - len(missing) - len(malformed),
                missing=missing, malformed=malformed, matched=len(hits), hits=hits,
                reported_nonempty=reported, scope="Pooled coordinate overlap only")


def compare_intervals(args, work, pooled, regions):
    reference = intervals(pooled, regions)
    dest = work / "coordinates"
    execute(args, dest, "compare", args.inputs / FILES[1],
            ["--intervals", args.inputs / FILES[3], "--add-chr"])
    data = (dest / "comparisons.tsv").read_bytes()
    compared = table(data)
    require(compared[0] == "row cell_line pair status hits expected concordance".split()
            and len(compared) == len(regions), "Check interval output dimensions")
    expected_hits = []
    for n, (source, row) in enumerate(zip(regions[1:], compared[1:]), 1):
        k = str(n)
        indices = reference["hits"].get(k, [])
        status = ("MISSING" if k in reference["missing"] else
                  "MALFORMED" if k in reference["malformed"] else
                  "MATCH" if indices else "ABSENT")
        agreement = "UNCHECKED" if status in {"MISSING", "MALFORMED"} else "AGREE"
        require(row == [k, source[0], source[4], status, str(len(indices)), source[6], agreement],
                f"Different interval classification at row {k}")
        for index in indices:
            f = pooled[index]
            coords = ["chr" + f[5], f[6], "chr" + f[7], f[8]]
            def covers(interval, chromosome, value):
                chrom, bounds = interval.split(":")
                lo, hi = map(int, bounds.split("-"))
                return chrom == chromosome and lo <= int(value) <= hi
            forward = covers(source[2], *coords[:2]) and covers(source[3], *coords[2:])
            reverse = covers(source[2], *coords[2:]) and covers(source[3], *coords[:2])
            direction = "BOTH" if forward and reverse else "FORWARD" if forward else "REVERSE"
            expected_hits.append([k, str(index), f[0], direction, *coords])
    hits = (dest / "hits.tsv").read_bytes()
    require(table(hits)[1:] == expected_hits, "Check original breakpoint rows and orientations")
    reference.update(comparisons_sha256=digest(data), hits_sha256=digest(hits))
    return reference


def shared(pooled, mcf7):
    index = {row[0]: row for row in pooled[1:]}
    require(len(index) == len(pooled) - 1, "Repeated pooled identifier")
    changed = []
    for row in mcf7[1:]:
        other = index[row[0]]
        require(other[4:] == row[4:], "Shared ID has different non-count fields")
        if row[1:4] != other[1:4]:
            changed.append(row[0])
    require(len(changed) == 4, "Unexpected shared-ID counts")
    return dict(ids=len(mcf7) - 1, identical=len(mcf7) - 1 - len(changed),
                counts_changed=len(changed), changed_ids=changed)


def verify(args, work, reports):
    modern, pooled, mcf7, regions = reports
    profiles = {}
    for label, file, raw in zip(("enfusion", "pooled", "mcf7"), FILES, reports):
        profiles[label] = check_filter(args, work, label, file, raw, normalize=True)
        ge = label + "_ge2011"
        profiles[ge] = check_filter(args, work, ge, file, raw, "ge2011")
    profiles["enfusion_land"] = check_filter(args, work, "enfusion_land", REPORT, modern, "land")
    profiles["enfusion_unflagged"] = check_filter(
        args, work, "enfusion_unflagged", REPORT, modern, exclude=True)
    profiles["enfusion_land_unflagged"] = check_filter(
        args, work, "enfusion_land_unflagged", REPORT, modern, "land", exclude=True)
    return dict(status="verified", profiles=profiles, aggregate=aggregate(args, work, pooled),
                intervals=compare_intervals(args, work, pooled, regions), shared=shared(pooled, mcf7),
                normalization="Arithmetic control only. Length 75, anchor 25, mismatches 2, mapped 33000000.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        require(not args.out.exists(), f"Choose a new --out file. Already exists at {args.out}")
        reports = inputs(args.inputs)
        if not args.jar.is_file():
            raise FileNotFoundError(args.jar)
        with tempfile.TemporaryDirectory(prefix="fusionmap-") as temp:
            result = verify(args, Path(temp), reports)
        with args.out.open("x", encoding="utf-8", newline="\n") as out:
            json.dump(result, out, indent=2, sort_keys=True)
            out.write("\n")
    except (FileNotFoundError, PermissionError) as err:
        print(f"SKIP3. Check Java, the JAR, sources.json inputs and output permissions. {err}", file=sys.stderr)
        return 3
    except (OSError, ValueError, KeyError, IndexError, TypeError) as err:
        print(f"FAIL2. Check pinned inputs, Java output and destination. {err}", file=sys.stderr)
        return 2
    print("Verified nine filter profiles, coordinate comparisons and synthetic aggregation on public human report layouts.")
    print("WARNING. Pooled coordinate comparison excludes a missing interval at row 8 "
          "and a malformed interval at row 16. See the intervals record.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
