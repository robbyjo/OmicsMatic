#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check protein-groups score and its FDR handoff on the P144 exports. Python 3.12+, offline."""
import argparse
from collections import Counter
import csv
from fractions import Fraction
import hashlib
from itertools import groupby
import json
import math
from pathlib import Path
import shutil
from statistics import median
import subprocess
import sys


PINS = Path(__file__).resolve().parents[3] / "docs/literature/maxquant-tmt/sources.json"
TINY = math.nextafter(0.0, 1.0)
CEILING = -math.log10(TINY)
ABS_TOL = 1e-10
REL_TOL = 1e-12
LIMIT = Fraction(1, 100)
RENAME = {"Score": "Original Score", "Q-value": "Original Q-value"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def references(folder):
    pins = json.loads(PINS.read_text(encoding="utf-8"))
    require((pins["paper"], pins["accession"], pins["version"]) == ("P144", "PXD057390", "1.6.14.0"),
            "Unexpected source manifest")
    result = {}
    for name in ("proteinGroups.txt", "peptides.txt"):
        ref = pins["files"][name]
        path = folder / name
        require(path.stat().st_size == ref["bytes"] and sha(path) == ref["sha256"],
                f"Restore the original P144 {name}")
        result[name] = ref["sha256"]
    return result


def table(path):
    # The export uses literal tabs. Quote characters in annotations are data.
    with path.open(encoding="utf-8-sig", newline="") as stream:
        records = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(records, [])
        require(header and len(set(header)) == len(header), f"Missing or duplicate header in {path.name}")
        for row in records:
            yield dict(zip(header, row, strict=True))


def assignments(folder, groups):
    """Distribute PEPs from the peptide side, using group flags only to locate the razor owner."""
    by_mode = {mode: {r["id"]: [] for r in groups} for mode in ("razor", "all", "unique")}
    owners = {}
    for group in groups:
        ids = group["Peptide IDs"].split(";")
        for pid, razor in zip(ids, group["Peptide is razor"].split(";"), strict=True):
            if razor == "True":
                require(pid not in owners, f"Multiple razor assignments for peptide {pid}")
                owners[pid] = group["id"]
    counts = Counter()
    for row in table(folder / "peptides.txt"):
        pep = float(row["PEP"])
        membership = row["Protein group IDs"].split(";")
        owner = owners.pop(row["id"])
        require(0 <= pep <= 1 and owner in membership, f"Invalid peptide row {row['id']}")
        counts["peptides"] += 1
        counts["zero_peps"] += pep == 0
        counts["memberships"] += len(membership)
        by_mode["razor"][owner].append(pep)
        for gid in membership:
            by_mode["all"][gid].append(pep)
            if row["Unique (Groups)"] == "yes":
                by_mode["unique"][gid].append(pep)
        if len(membership) == 1 and row["Unique (Groups)"] == "no":
            counts["single_listed_group_marked_nonunique"] += 1
    require(not owners and counts["peptides"] == 99225 and counts["memberships"] == 109028,
            "Unexpected P144 peptide assignments")
    for row in groups:
        for mode, key in (("all", "Peptides"), ("razor", "Razor + unique peptides"),
                          ("unique", "Unique peptides")):
            require(len(by_mode[mode][row["id"]]) == int(row[key]), f"Group {row['id']} differs in {key}")
    return by_mode, dict(counts)


def unadjusted(peps):
    return math.fsum(-math.log10(p + TINY) for p in peps)


def calibrate(groups, razor):
    # Exclude high printed scores to keep the capped tail out of the offset fit.
    offsets = []
    for row in groups:
        gid = row["id"]
        if not row["Only identified by site"] and int(gid) % 2 == 0 and float(row["Score"]) < 300:
            offsets.append((float(row["Score"]) - unadjusted(razor[gid])) / len(razor[gid]))
    require(len(offsets) == 4287, "Unexpected calibration population")
    log_divisor = median(offsets)
    return dict(training_rows=len(offsets), training="Scored even IDs with reported Score below 300.",
                log10_divisor=log_divisor, divisor=10**log_divisor)


def run(args, mode, destination, *options):
    command = [args.java, "-jar", args.jar, "protein-groups", mode, *options,
               "--out", destination, "--no-config", "--no-log"]
    result = subprocess.run(command, cwd=args.out, capture_output=True, timeout=300,
                            encoding="utf-8", errors="replace")
    if result.returncode:
        problem = f"{mode} exited {result.returncode}. {(result.stdout + result.stderr)[-900:]}"
        if result.returncode == 3:
            raise FileNotFoundError(problem)
        raise ValueError(problem)


def compare(value, expected, where):
    if expected is None:
        require(value == "NA", f"{where} expected NA, got {value}")
        return 0.0
    number = float(value)
    require(math.isclose(number, expected, abs_tol=ABS_TOL, rel_tol=REL_TOL),
            f"{where} expected {expected}, got {value}")
    return abs(number - expected)


def check_scores(dest, groups, mapping, divisor, capped):
    audit = table(dest / "scores.tsv")
    export = table(dest / "rescored.tsv")
    statuses = Counter()
    errors = Counter()
    scored, held_out = [], []
    zeros = used = clipped = 0
    for source, row in zip(groups, audit, strict=True):
        gid = source["id"]
        peps = [] if source["Only identified by site"] else mapping[gid]
        status = "SITE_ONLY" if source["Only identified by site"] else "SCORED" if peps else "NO_PEPTIDES"
        require(row["id"] == gid and row["status"] == status, f"Incorrect group ID or status at {gid}")
        statuses[status] += 1
        n, z = len(peps), peps.count(0)
        used += n
        zeros += z
        require(int(row["used_peptides"]) == n and int(row["zero_peps"]) == z, f"Counts differ at {gid}")
        reported = float(source["Score"])
        raw = score = delta = None
        if n:
            raw = unadjusted(peps) + n * math.log10(divisor)
            score = min(raw, CEILING) if capped else raw
            clipped += raw > score
            delta = score - reported
            rescored = next(export, None)
            require(rescored is not None, f"Missing rescored group {gid}")
            preserved = {RENAME.get(k, k): v for k, v in source.items()}
            new_score = rescored.pop("Score")
            require(rescored == preserved, f"Original columns or cells changed for group {gid}")
            errors["export"] = max(errors["export"], compare(new_score, score, f"{gid} rescored.tsv"))
            require(float(new_score) == float(row["score"]), f"Inconsistent exported score for {gid}")
            scored.append((source, score, new_score))
            if capped and int(gid) % 2 == 1:
                held_out.append(dict(id=gid, reported=reported, calculated=score, delta=delta))
        for key, expected in (("raw_score", raw), ("score", score), ("reported_score", reported), ("delta", delta)):
            errors[key] = max(errors[key], compare(row[key], expected, f"{gid} {key}"))
    require(next(export, None) is None, "Unexpected additional rescored groups")
    summary = dict(groups=len(groups), statuses=dict(statuses), used_peptides=used, zero_peps=zeros,
                   capped_groups=clipped, maximum_absolute_errors=dict(errors))
    if capped:
        require(len(held_out) == 4539, "Unexpected held-out population")
        held_out.sort(key=lambda r: (-abs(r["delta"]), int(r["id"])))
        within = sum(abs(r["delta"]) <= 0.01 for r in held_out)
        summary["held_out"] = dict(population="All scored odd IDs.", rows=len(held_out),
                                   within_0_01=within, fraction_within_0_01=within / len(held_out),
                                   largest_discrepancies=held_out[:3])
    return summary, scored


def thresholds(scored, key):
    """Accumulate exact decoy/target counts over complete score ties before removing contaminants."""
    tiers = {}
    targets = decoys = 0
    for value, rows in groupby(sorted(scored, key=key, reverse=True), key=key):
        block = list(rows)
        d = sum(bool(row["Reverse"]) for row, _, _ in block)
        t = len(block) - d
        targets += t
        decoys += d
        ratio = Fraction(decoys, targets) if targets else None
        tiers[value] = dict(targets=targets, decoys=decoys, block_targets=t, block_decoys=d,
                            raw_ratio=ratio, estimated_fdr=ratio)
    require((targets, decoys) == (8978, 89), "Unexpected P144 target and decoy counts")
    q = Fraction(1)
    for tier in reversed(tiers.values()):
        if tier["raw_ratio"] is not None:
            q = min(q, tier["raw_ratio"])
        tier.update(q_value=q, passes=int(q <= LIMIT))
    return tiers


def check_fdr(dest, scored):
    # Check numeric decisions independently, then use the exact exported ties for the CLI curve.
    reference = thresholds(scored, lambda item: item[1])
    tiers = thresholds(scored, lambda item: float(item[2]))
    for (score, tier), actual in zip(tiers.items(), table(dest / "curve.tsv"), strict=True):
        require(float(actual["score"]) == score and actual["reported_match"] == "NO_Q",
                f"Unexpected FDR score or use of historical Q-value at {score}")
        for key, expected in tier.items():
            compare(actual[key], expected, f"FDR threshold {score} {key}")
    selected = table(dest / "selected.tsv")
    kept = []
    for (source, score, text), actual in zip(scored, table(dest / "groups.tsv"), strict=True):
        gid = source["id"]
        tier = tiers[float(text)]
        require(actual["id"] == gid and actual["reported_q"] == "NA", f"FDR input mismatch at {gid}")
        compare(actual["q_value"], tier["q_value"], f"FDR group {gid}")
        require(tier["passes"] == reference[score]["passes"], f"Different threshold decision for group {gid}")
        accept = bool(tier["passes"] and not source["Reverse"] and not source["Potential contaminant"])
        require(actual["selected"] == str(int(accept)), f"Selection differs at {gid}")
        if accept:
            expected = {RENAME.get(k, k): v for k, v in source.items()}
            expected["Score"] = text
            require(next(selected, None) == expected, f"Selected group, order or values differ at {gid}")
            kept.append(gid)
    require(next(selected, None) is None, "Unexpected additional selected groups")
    return dict(targets=8978, decoys=89, q_threshold=float(LIMIT), score_blocks=len(tiers),
                tied_blocks=sum(t["block_targets"] + t["block_decoys"] > 1 for t in tiers.values()),
                selected=len(kept), selected_ids_sha256=hashlib.sha256("".join(i + "\n" for i in kept).encode()).hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for name in ("refs", "jar", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    args.java = Path(shutil.which(args.java) or args.java).resolve(strict=True)
    args.jar = args.jar.resolve(strict=True)
    args.refs = args.refs.resolve(strict=True)
    if not args.jar.is_file():
        raise FileNotFoundError(args.jar)
    pins = references(args.refs)
    jar_sha = sha(args.jar)
    groups = list(table(args.refs / "proteinGroups.txt"))
    require(len(groups) == len({g["id"] for g in groups}) == 9280, "Expected 9,280 distinct P144 groups")
    mappings, counts = assignments(args.refs, groups)
    calibration = calibrate(groups, mappings["razor"])
    args.out.mkdir(parents=True, exist_ok=False)
    args.out = args.out.resolve()
    runs = {}
    for name in ("razor", "all", "unique", "calibrated"):
        capped = name == "calibrated"
        mode = "razor" if capped else name
        divisor = calibration["divisor"] if capped else 1
        dest = args.out / name
        run(args, "score", dest, "--input", args.refs / "proteinGroups.txt",
            "--peptides", args.refs / "peptides.txt", "--assignment", mode,
            "--divisor", str(divisor), "--cap", "double" if capped else "none")
        runs[name], scored = check_scores(dest, groups, mappings[mode], divisor, capped)
    run(args, "fdr", args.out / "fdr", "--input", args.out / "calibrated/rescored.tsv", "--signed-scores", "yes")
    fdr = check_fdr(args.out / "fdr", scored)
    require(sha(args.jar) == jar_sha and references(args.refs) == pins, "Input or JAR changed during comparison")
    report = dict(status="PASS", paper="P144", input_sha256=pins, counts=counts, calibration=calibration,
                  runs=runs, fdr=fdr, absolute_tolerance=ABS_TOL, relative_tolerance=REL_TOL,
                  warnings=["The fitted divisor is a diagnostic for this export. The historical setting is unknown.",
                            "Filtered groups cannot validate the original search FDR. Licensed execution was skipped."])
    with (args.out / "comparison.json").open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, allow_nan=False, ensure_ascii=False, sort_keys=True, indent=2)
        stream.write("\n")
    print("PASS. Checked four P144 score runs, original cells and FDR selections.")
    for warning in report["warnings"]:
        print("WARNING.", warning, file=sys.stderr)


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print("SKIP3. Restore Java, the JAR and the two pinned exports.", exc, file=sys.stderr)
        sys.exit(3)
    except (ValueError, ArithmeticError, OSError, csv.Error, KeyError, subprocess.SubprocessError) as exc:
        print("FAIL2. Check inputs, diagnosis and settings. Retry with a new output directory.", exc, file=sys.stderr)
        sys.exit(2)
