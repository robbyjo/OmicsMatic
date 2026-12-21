# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify the Java SMR / HEIDI reporting command with public, upstream and exact controls."""

import argparse
from collections import Counter
import csv
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import random
import subprocess
import sys
from urllib.error import URLError

import check_original
import check_papers

HERE = Path(__file__).resolve()
PROFILES = ("p072", "p107", "p150", "p169", "p183-single", "p183-multi", "p189",
            "p203", "r030-methods", "r030-sensitivity")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def adjusted_bh(group):
    # Use tie-inclusive empirical ranks and exact rational minima, independently for each row.
    n = len(group)
    ranks = {p: sum(q <= p for q in group) for p in set(group)}
    return [min(n*q/ranks[q] for q in ranks if q >= p) for p in group]


def simulate(cmd, root, profile):
    rng = random.Random(1973)
    rows = []
    expected = {}
    probabilities = ("0", "1e-400", ".0000061199999999999999999", ".00000612", ".00001",
                     ".00049999999999999999", ".0005", ".004", ".0101", ".02", ".04", ".05", "1")
    for f, size in enumerate((1, 3, 6, 10, 20, 40, 60, 80, 100)):
        multi = rng.choices(probabilities, k=size)
        adjusted = adjusted_bh(list(map(Fraction, multi)))
        for j in range(size):
            marker = f"row{len(rows)}"
            p, empirical = rng.choices(probabilities, k=2)
            h = rng.choice((".009", ".01", ".01000000000000001", ".05", ".05000000000000001", "1"))
            k = rng.choice((2, 3, 4, 5, 20))
            count = "-" if profile in ("p107", "p189") else str(size)
            rows.append([marker, f"group{f}", f"probe{j}", f"gene{j}", p, multi[j], h, str(k),
                         count, "-", empirical if profile == "p203" else "-"])
            if profile == "p072":
                target = adjusted[j]
            elif profile == "p107":
                target = Fraction(multi[j])
            elif profile == "p189":
                target = Fraction(p)
            else:
                raw = {"p183-multi": multi[j], "p203": empirical}.get(profile, p)
                target = min(Fraction(1), size * Fraction(raw))
            passed = target < (Fraction("6.12e-6") if profile == "p107" else Fraction(".05"))
            if profile in ("p183-single", "p183-multi", "p107"):
                heidi = Fraction(h) > Fraction(".01")
            elif profile == "r030-methods":
                heidi = Fraction(h) < Fraction(".05")
            elif profile == "p072":
                heidi = Fraction(h) >= Fraction(".05")
            else:
                heidi = Fraction(h) > Fraction(".05")
            include = passed and heidi and (profile != "p107" or k > 3)
            expected[marker] = ("INCLUDE" if include else "EXCLUDE", target)
    rng.shuffle(rows)
    table = root / f"{profile}.tsv"
    with table.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(check_papers.HEADER)
        writer.writerows(rows)
    dest = root / profile
    options = ["--fdr", "bh"] if profile == "p072" else []
    subprocess.run([*cmd, "--profile", profile, "--summary", table, *options, "--out", dest], check=True)
    with (dest / "eligibility.tsv").open(encoding="utf-8", newline="") as stream:
        observed = list(csv.DictReader(stream, delimiter="\t"))
    require([r["ID"] for r in observed] == [r[0] for r in rows], f"{profile} input order")
    for r in observed:
        decision, prob = expected[r["ID"]]
        require(r["Decision"] == decision, f"{profile} decision at {r['ID']}")
        require(abs(Fraction(r["TestedP"]) - prob) <= prob / 10**32, f"{profile} tested P at {r['ID']}")
    with (dest / "selected.tsv").open(encoding="utf-8", newline="") as stream:
        selected = list(csv.reader(stream, delimiter="\t"))
    expected_rows = [r for r in rows if expected[r[0]][0] == "INCLUDE"]
    require(selected == [check_papers.HEADER, *expected_rows], f"{profile} selected values and order")
    return dict(decisions=dict(Counter(v[0] for v in expected.values())),
                hashes={k: sha(dest / k) for k in ("eligibility.tsv", "selected.tsv")})


def verify(args):
    jar = args.jar.resolve(strict=True)
    jar_hash = sha(jar)
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=False)
    cmd = [args.java, "-jar", jar, "smr-screen"]
    simulated = {p: simulate(cmd, root, p) for p in PROFILES}
    papers = check_papers.validate(cmd, root / "papers")
    totals = {k: sum(r[k] for r in papers.values()) for k in
              ("rows", "included", "excluded", "skipped", "smr_pass", "heidi_pass", "author_flags_checked")}
    original = check_original.validate(cmd, root / "captured")
    require(sha(jar) == jar_hash, "Executable changed during verification")
    report = dict(jar_sha256=jar_hash, verifier_sha256=sha(HERE), source_sha256=sha(Path(check_papers.__file__)),
                  control_sha256=sha(Path(check_original.__file__)), books=check_papers.BOOKS, totals=totals,
                  simulated=simulated, papers=papers, original=original)
    with (root / "comparison.json").open("x", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2, allow_nan=False, sort_keys=True)
        f.write("\n")
    print(totals)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    try:
        verify(parser.parse_args())
    except (FileNotFoundError, TimeoutError, URLError) as exc:
        print(f"SKIP3. Restore Java, JAR, archive and workbook access. Retry in a fresh directory. {exc}",
              file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, KeyError, subprocess.SubprocessError) as exc:
        print(f"FAIL2. Check table versions and the failed comparison. Retry in a fresh directory. {exc}",
              file=sys.stderr)
        sys.exit(2)
