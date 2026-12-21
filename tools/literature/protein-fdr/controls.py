#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Independently check protein-groups fdr on five pinned, previously exported MaxQuant tables."""
import argparse
from collections import Counter
import csv
from decimal import Decimal, localcontext, ROUND_HALF_EVEN
from fractions import Fraction
import hashlib
from itertools import accumulate, groupby
import json
from pathlib import Path
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory


LOADER = Path(__file__).resolve().parents[1] / "protein_groups" / "exports.py"
CURVE = "score block_targets block_decoys targets decoys raw_ratio estimated_fdr q_value passes reported_match".split()
GROUPS = "id score reverse contaminant site_only reported_q block_ratio q_value end_match reported_match selected".split()
FLAGS = ("Reverse", "Potential contaminant", "Only identified by site")
MATCHES = {"EXACT", "WITHIN_TIE", "MISMATCH", "UNRESOLVED", "NO_Q"}
LIMIT = Fraction(1, 100)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path, header=None):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        records = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        columns = next(records, [])
        require(columns and len(set(columns)) == len(columns), f"Empty or duplicate header in {path.name}")
        require(header is None or columns == header, f"Wrong columns in {path.name}")
        return columns, [dict(zip(columns, row, strict=True)) for row in records]


def reference(rows):
    """Rank tied scores together. Keep exact rational values until checking printed output."""
    eligible = [r for r in rows if not r["Only identified by site"]]

    def score(row):
        return Decimal(row["Score"])

    tiers = {}
    targets = decoys = 0
    for value, group in groupby(sorted(eligible, key=score, reverse=True), key=score):
        block = list(group)
        d = sum(r["Reverse"] == "+" for r in block)
        t = len(block) - d
        targets += t
        decoys += d
        ratio = Fraction(decoys, targets) if targets else None
        with localcontext() as context:
            context.prec = 5
            context.rounding = ROUND_HALF_EVEN
            rounded = Decimal(decoys) / targets if targets else None
        tiers[value] = dict(block_targets=t, block_decoys=d, targets=targets, decoys=decoys,
                            raw_ratio=ratio, estimated_fdr=ratio, rounded=rounded)
    # A threshold with no targets has an infinite ratio. Capping at one before taking
    # suffix minima preserves the result and keeps this calculation entirely rational.
    ratios = (tier["raw_ratio"] for tier in reversed(tiers.values()))
    minima = accumulate((min(r, Fraction(1)) if r is not None else Fraction(1) for r in ratios), min)
    for tier, q in zip(reversed(tiers.values()), minima, strict=True):
        tier["q_value"] = q if targets and decoys else None
        tier["passes"] = int(tier["q_value"] is not None and q <= LIMIT)
    return tiers, targets, decoys


def check(row, field, expected, context):
    observed = row[field]
    if expected is None:
        ok = observed == "NA"
    elif isinstance(expected, Fraction):
        ok = abs(Fraction(observed) - expected) <= Fraction(1, 10**12)
    elif isinstance(expected, Decimal):
        ok = Decimal(observed) == expected
    else:
        ok = observed == str(expected)
    require(ok, f"{context} {field} expected {expected}, got {observed}")


def compare(dest, columns, rows):
    tiers, targets, decoys = reference(rows)
    has_q = "Q-value" in columns
    _, curve = table(dest / "curve.tsv", CURVE)
    require(len(curve) == len(tiers), "Wrong number of distinct scores")
    matches = {}
    for (score, tier), actual in zip(tiers.items(), curve, strict=True):
        where = f"curve.tsv score {score}"
        check(actual, "score", score, where)
        for field in CURVE[1:-1]:
            check(actual, field, tier[field], where)
        # Preserve the Java joint-order classification separately. Only the end of
        # each observed tie block can be checked here without reconstructing order.
        result = actual["reported_match"]
        require(result in MATCHES and (result == "NO_Q") == (not has_q), f"{where} unexpected {result}")
        matches[score] = result

    _, groups = table(dest / "groups.tsv", GROUPS)
    require(len(groups) == len(rows), "Wrong number of source groups")
    ends, classifications = Counter(), Counter()
    selected = []
    for source, actual in zip(rows, groups, strict=True):
        where = f"groups.tsv id {source['id']}"
        score = Decimal(source["Score"])
        reverse, contaminant, site = (int(source[field] == "+") for field in FLAGS)
        tier = {} if site else tiers[score]
        reported = Decimal(source["Q-value"]) if has_q else None
        end = None if reported is None or tier.get("rounded") is None else int(reported == tier["rounded"])
        label = "SITE_ONLY" if site else matches[score]
        keep = int(not (site or reverse or contaminant) and tier["passes"])
        expected = (source["id"], score, reverse, contaminant, site, reported,
                    tier.get("raw_ratio"), tier.get("q_value"), end, label, keep)
        for key, value in zip(GROUPS, expected, strict=True):
            check(actual, key, value, where)
        if not site:
            ends[end] += 1
            require(label != "EXACT" or end == 1, f"{where} cannot match the end ratio exactly")
        classifications[label] += 1
        if keep:
            selected.append(source)
    _, exported = table(dest / "selected.tsv", columns)
    require(exported == selected, "Selected source rows, order or original values differ")
    return dict(groups=len(rows), targets=targets, decoys=decoys, site_only=classifications["SITE_ONLY"],
                contaminants=sum(r["Potential contaminant"] == "+" for r in rows),
                score_blocks=len(tiers), tied_blocks=sum(t["block_targets"] + t["block_decoys"] > 1
                                                        for t in tiers.values()),
                q_estimable=bool(targets and decoys), reported_q_available=has_q,
                passing_blocks=sum(t["passes"] for t in tiers.values()), selected=len(selected),
                minimum_passing_score=next((str(s) for s in reversed(tiers) if tiers[s]["passes"]), None),
                end_matches=ends[1], end_mismatches=ends[0], end_unavailable=ends[None],
                observed_match_blocks=dict(Counter(matches.values())), observed_match_rows=dict(classifications))


def verify(args, path, pin):
    columns, rows = table(path)
    with TemporaryDirectory(prefix="protein-fdr-") as work:
        dest = Path(work) / "checked"
        command = [args.java, "-jar", args.jar, "protein-groups", "fdr", "--input", path,
                   "--out", dest, "--no-config", "--no-log"]
        proc = subprocess.run(command, cwd=work, timeout=180, capture_output=True,
                              encoding="utf-8", errors="replace")
        require(proc.returncode == 0, f"Java exited {proc.returncode}. {(proc.stdout + proc.stderr)[-750:]}")
        result = compare(dest, columns, rows)
    require(sha(path) == pin["sha256"], "Input changed during comparison")
    return dict(input_sha256=pin["sha256"], input_bytes=pin["bytes"], url=pin["url"], **result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("refs", "java", "jar", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists() and not args.out.is_symlink(), "Use a new --out JSON file")
    args.refs = args.refs.resolve(strict=True)
    args.jar = args.jar.resolve(strict=True)
    args.java = args.java.resolve(strict=True)
    loader = runpy.run_path(str(LOADER))
    for accession in loader["EXPECTED"]:
        path = args.refs / accession / "proteinGroups.txt"
        if not path.is_file():
            raise FileNotFoundError(path)
    files = loader["inputs"](args.refs, False)
    require(len(files) == 5, "Expected five pinned proteinGroups.txt controls")
    jar_sha256 = sha(args.jar)
    controls = {}
    for accession, (path, pin) in files.items():
        try:
            controls[accession] = verify(args, path, pin)
        except (ValueError, OSError, ArithmeticError, KeyError, csv.Error, subprocess.SubprocessError) as exc:
            raise ValueError(f"{accession} comparison failed. {exc}") from exc
    require(jar_sha256 == sha(args.jar), "JAR changed during comparison")
    report = dict(status="PASS", jar_sha256=jar_sha256, pins_sha256=sha(loader["PINS"]),
                  scope="Observed exports only. Licensed searches skipped. Joint tie labels recorded from Java.",
                  q_threshold=float(LIMIT), end_rounding="5 significant digits HALF_EVEN", controls=controls)
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")
    print("PASS. Checked all score thresholds, group decisions and selected rows across five controls.")
    print("WARNING. Licensed searches skipped. Review end mismatches and unavailable estimates by accession.",
          file=sys.stderr)


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print("SKIP3. Restore the referenced files and check all paths.", exc, file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, ArithmeticError, KeyError, csv.Error) as exc:
        print("FAIL2. Check pinned inputs, JAR and output path.", exc, file=sys.stderr)
        sys.exit(2)
