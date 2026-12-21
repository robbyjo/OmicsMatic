# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify paper filters, published summaries and existing METAL calculation controls."""

import argparse
from collections import Counter
import csv
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import sys
from urllib.error import URLError

from check_thresholds import BOOKS, validate

HERE = Path(__file__).resolve()
PROFILES = ("p130-methods", "p130-results", "p088", "p107", "p136", "p162", "r034")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(valid, message):
    if not valid:
        raise ValueError(message)


def chi_tail(q, df):
    """Independent chi-square upper tail via half-integer gamma recurrence."""
    if not df or not q:
        return 1.
    x = q / 2
    a = .5 if df % 2 else 1.
    p = math.erfc(math.sqrt(x)) if a == .5 else math.exp(-x)
    while a < df / 2:
        p += math.exp(a * math.log(x) - x - math.lgamma(a + 1))
        a += 1.
    return p


def write(path, records):
    with path.open("x", encoding="utf-8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(records)


def read(dest, name):
    with (dest / name).open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    table = {r["MarkerName"]: r for r in rows}
    require(len(rows) == len(table), f"{dest} repeated marker")
    return table


def simulate(root):
    rng = random.Random(3701)
    header = "MARKER ALLELE1 ALLELE2 EFFECT PVALUE N STDERR FREQ STRAND".split()
    panel = {scheme: [[header] for _ in range(8)] for scheme in ("stderr", "samplesize")}
    markers = {}
    for i in range(800):
        name = f"m{i}"
        studies = sorted(rng.sample(range(8), i % 8 + 1))
        high = Decimal(rng.choice((".005", ".01", ".010000000000000001", ".04", ".12")))
        strongest = rng.choice(studies)
        effects = []
        for study in studies:
            b = rng.choice((-1, 1)) * rng.choice((1, 2, 3, 5, 8))
            effects.append(b)
            f = high if study == strongest else Decimal(".001")
            swap = rng.randrange(2)
            alleles = ["C", "A"] if swap else ["A", "C"]
            if swap:
                b, f = -b, 1 - f
            panel["stderr"][study].append([name, *alleles, b, "-", 100, 1, f, "+"])
            sign = "+" if b > 0 else "-"
            panel["samplesize"][study].append([name, *alleles, sign, ".01", 100, "-", f, "+"])
        mean = sum(effects) / len(effects)
        q = sum((b - mean)**2 for b in effects)
        p = chi_tail(q, len(studies) - 1)
        major = sum(k < 3 for k in studies)
        freq = rng.choice((None, ".0009", ".001", ".005", ".006", ".01", ".08", ".22"))
        n = rng.choice((None, 299, 300, 301, 400, 401))
        mac = rng.choice((None, 19, 20, 21, 105))
        markers[name] = len(studies), major, high, p, Decimal(freq) if freq else None, n, mac
    for scheme, studies in panel.items():
        for j, rows in enumerate(studies):
            write(root / f"{scheme}{j}.tsv", rows)
    return markers


def decision(profile, k, major, high, p, maf, n, mac):
    if profile.startswith("p130"):
        if high < Decimal(".01") or (high == Decimal(".01") and profile.endswith("methods")):
            return "EXCLUDE_PRE"
        ok = None if mac is None else mac >= 20
    elif profile == "p107":
        ok = major >= 2 and p >= 5e-8
    elif profile == "p088":
        ok = None if maf is None else maf > Decimal(".005")
    elif profile == "p136":
        if p < 1e-6:
            ok = False
        else:
            ok = None if maf is None else maf >= Decimal(".001")
    elif profile == "p162":
        if (maf is not None and maf <= Decimal(".01")) or (n is not None and 4*n < 3*400):
            ok = False
        else:
            ok = None if maf is None or n is None or n > 400 else True
    else:
        ok = k >= 7
    return "SKIP" if ok is None else "INCLUDE" if ok else "EXCLUDE_POST"


def screen(cmd, root, panel, profile, scheme):
    dest = root / f"{profile}-{scheme}"
    inputs = [root / f"{scheme}{i}.tsv" for i in range(8)]
    args = [*cmd, "--scheme", scheme, "--qc-profile", profile, "--inputs", *inputs, "--out", dest]
    if profile == "p107":
        args.extend(["--major-studies", "1,2,3"])
    elif profile != "r034":
        fields = {"p162": ["MAF", "N"], "p088": ["MAF"], "p136": ["MAF"]}.get(profile, ["MAC"])
        records = [["MARKER", *fields]]
        for name, (_, _, _, _, maf, n, mac) in panel.items():
            values = {"MAF": maf, "N": n, "MAC": mac}
            records.append([name, *(values[k] if values[k] is not None else "-" for k in fields)])
        path = root / (profile + ".tsv")
        write(path, records)
        args.extend(["--qc-table", path])
        if profile == "p162":
            args.extend(["--total-n", "400"])
    subprocess.run(args, check=True)
    ledger = read(dest, "eligibility.tsv")
    primary = read(dest, "primary.tsv")
    selected = read(dest, "downstream.tsv")
    expected = {marker: decision(profile, *facts) for marker, facts in panel.items()}
    require({k: v["Decision"] for k, v in ledger.items()} == expected, f"{dest} decisions")
    require(set(primary) == {m for m, v in expected.items() if v != "EXCLUDE_PRE"}, f"{dest} fit")
    require(selected == {m: primary[m] for m, v in expected.items() if v == "INCLUDE"}, f"{dest} subset")
    for name, (k, major, high, p, *_) in panel.items():
        row = ledger[name]
        require(int(row["Cohorts"]) == k, f"{dest} cohort count {name}")
        if profile == "p107":
            require(int(row["MajorCohorts"]) == major, f"{dest} major {name}")
        if profile.startswith("p130"):
            require(Decimal(row["MaxCohortMAF"]) == high, f"{dest} maximum MAF {name}")
        if name in primary and scheme == "stderr" and k > 1:
            require(math.isclose(float(row["log10HetP"]), math.log10(p), abs_tol=1e-9),
                    f"{dest} heterogeneity {name}")
    return dict(decisions=dict(Counter(expected.values())), pooled=len(primary),
                hashes={name: sha(dest / name) for name in ("primary.tsv", "eligibility.tsv", "downstream.tsv")})


def verify(args):
    args.jar = args.jar.resolve(strict=True)
    jar_hash = sha(args.jar)
    args.out.mkdir(parents=True, exist_ok=False)
    root = args.out.resolve()
    cmd = [args.java, "-jar", args.jar, "metal-native"]
    panel = simulate(root)
    simulated = {}
    for profile in PROFILES:
        for scheme in (("stderr", "samplesize") if profile == "r034" else ("stderr",)):
            simulated[f"{profile}-{scheme}"] = screen(cmd, root, panel, profile, scheme)
    original = {}
    for name in ("check", "check_overlap"):
        report = root / (name + ".json")
        subprocess.run([sys.executable, "-B", HERE.with_name(name + ".py"), "--java", args.java,
                        "--jar", args.jar, "--report", report], check=True)
        result = json.loads(report.read_text(encoding="utf-8"))
        require(result["jar_sha256"] == jar_hash, "Unexpected METAL package")
        original[name] = {k: result[k] for k in ("archive_sha256", "original_sha256", "primary_rows",
                                                "post_gc_rows", "differences")}
    papers = validate(cmd, root / "papers")
    totals = {k: sum(s[k] for s in papers.values())
              for k in ("rows", "included", "excluded", "skipped", "boundary", "singletons")}
    require(sha(args.jar) == jar_hash, "JAR changed during comparison")
    result = dict(jar_sha256=jar_hash, verifier_sha256=sha(HERE),
                  source_sha256=sha(HERE.with_name("check_thresholds.py")), simulated=simulated,
                  original=original, books=BOOKS, papers=papers, totals=totals)
    with (root / "comparison.json").open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(totals)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    options = parser.parse_args()
    if Path(options.java).is_file():
        options.java = str(Path(options.java).resolve(strict=True))
    try:
        verify(options)
    except (FileNotFoundError, URLError, TimeoutError) as exc:
        print(f"SKIP3. Restore Java, JAR, archive and workbook access. Retry in a new directory. {exc}",
              file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, KeyError, subprocess.SubprocessError) as exc:
        print(f"FAIL2. Check input versions and the failed comparison. Retry in a new directory. {exc}", file=sys.stderr)
        sys.exit(2)
