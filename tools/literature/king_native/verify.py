# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline synthetic cross-checks of native KING tables with PLINK 2 and exact Python ratios."""
import argparse
from collections import Counter
import csv
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import sys


IDS = "FID1 IID1 FID2 IID2".split()
COUNTS = "NSNP HETHET IBS0 HET1_HOM2 HOM1_HET2".split()
HEADER = IDS + ["SCOPE", "FORMULA"] + COUNTS + (
    "NUMERATOR DENOMINATOR KINSHIP CUTOFF COMPARISON DECISION".split())
UPSTREAM = "#FID1 IID1 FID2 IID2 NSNP HETHET IBS0 HET1_HOM2 HET2_HOM1 KINSHIP".split()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(folder, command, expected=0):
    result = subprocess.run(command, cwd=folder, capture_output=True, timeout=300)
    if result.returncode != expected:
        raise RuntimeError(f"{Path(command[0]).name} returned {result.returncode}, expected {expected}. "
                           f"{result.stderr[-600:]!r} {result.stdout[-400:]!r}")


def boundary_panel():
    # Equal-sized sets of 5000 heterozygotes, overlapping in k markers.
    # With no opposite homozygotes the minimum estimator is exactly k / 10000.
    def overlap(k):
        return [1]*k + [0]*(5000-k) + [1]*(5000-k) + [0]*k

    lead = overlap(5000)
    low = [1]*2000 + [0]*8000
    return [
        ("family", "a", "red", lead),
        ("other", "a", "red", overlap(884)),       # .0884 within group
        ("family", "b", "blue", overlap(3540)),    # .354 across groups
        ("family", "low", "red", low),            # .125 minimum, 2/7 average
        ("0", "zero1", "blue", lead),
        ("0", "zero2", "blue", low),              # FID 0 is never a pedigree
        ("fixed", "one", "red", [0]*10000),
        ("fixed", "two", "red", [0]*10000),
        ("absent", "none", "blue", [None]*10000),
        ("mix", "partial", "red", [0, 1, None, 2, None]*2000),
        ("mix", "opposite", "blue", [2, 1, 1, 0, None]*2000),
        ("third", "b", "red", overlap(3450)),      # R048 within
        ("fourth", "b", "blue", overlap(1770)),    # R048 across
    ]


def large_panel():
    # Partial BED bytes and 64-marker block boundaries. Each site has a common
    # allele frequency across participants and two independent draws per sample.
    rng = random.Random(734831)
    people = [(f"fam{i//4}", f"id{i}", f"g{i%3}", []) for i in range(129)]
    for j in range(8195):
        p = 0.015 + 0.48*rng.random()
        for _, _, _, calls in people:
            g = (rng.random() < p) + (rng.random() < p)
            calls.append(None if rng.random() < 0.017 else g)
        # Include exact and near duplicates along with all-missing and fixed sites.
        people[3][3][-1] = people[0][3][-1]
        if j % 13:
            people[-1][3][-1] = people[1][3][-1]
        if j % 509 == 0:
            for _, _, _, calls in people:
                calls[-1] = 0 if j % 2 else None
    return people


def write_inputs(folder, people):
    folder.mkdir()
    n = len(people[0][3])
    require(all(len(p[3]) == n for p in people), "Unaligned fixture vectors")
    fam = "".join(f"{fid} {iid} 0 0 1 -9\n" for fid, iid, _, _ in people)
    (folder/"panel.fam").write_bytes(fam.encode())
    groups = "FID\tIID\tGROUP\n" + "".join(f"{f}\t{i}\t{g}\n" for f, i, g, _ in reversed(people))
    (folder/"groups.tsv").write_bytes(groups.encode())
    bim = "".join(f"{1 + j*22//n} v{j} 0 {100+j} A G\n" for j in range(n))
    (folder/"panel.bim").write_bytes(bim.encode())
    codes = {0: 0, 1: 2, 2: 3, None: 1}
    bed = bytearray(b"\x6c\x1b\x01")
    for calls in zip(*(p[3] for p in people)):
        for i in range(0, len(calls), 4):
            bed.append(sum(codes[g] << (2*k) for k, g in enumerate(calls[i:i+4])))
    (folder/"panel.bed").write_bytes(bed)


def count_pairs(people):
    # Scalar 3x3 contingency tables on the original, unpacked calls. Incomplete
    # pairs occupy separate Counter entries outside the nine joint categories.
    for i, first in enumerate(people):
        for second in people[:i]:
            cells = Counter(zip(first[3], second[3]))
            joint = sum(cells[x, y] for x in range(3) for y in range(3))
            counts = (joint, cells[1, 1], cells[0, 2] + cells[2, 0],
                      cells[1, 0] + cells[1, 2], cells[0, 1] + cells[2, 1])
            yield first[:2] + second[:2], first[2] == second[2], counts


def ratio(counts, average):
    _, both, opposite, left, right = counts
    h1, h2 = both + left, both + right
    if average:
        return both - 2*opposite, h1 + h2
    return 2*both - abs(h1-h2) - 4*opposite, 4*min(h1, h2)


def compare_plink(folder, exe, pairs):
    run(folder, [exe, "--bfile", "panel", "--threads", "1", "--memory", "800",
                 "--make-king-table", "counts", "cols=fid,id,nsnp,hethet,ibs0,ibs1,kinship",
                 "--out", "source"])
    report = folder/"source.kin0"
    classes = Counter()
    with report.open(encoding="utf-8") as stream:
        require(next(stream).split() == UPSTREAM, "Unexpected PLINK 2 header")
        for line, (ids, _, counts) in zip(stream, pairs, strict=True):
            fields = line.split()
            require(len(fields) == len(UPSTREAM) and tuple(fields[:4]) == ids, f"PLINK 2 IDs {ids}")
            require(tuple(map(int, fields[4:9])) == counts, f"PLINK 2 genotype counts {ids}")
            num, den = ratio(counts, False)
            raw = fields[-1].lower()
            if not den:
                if num == 0:
                    require(raw in {"na", "nan", "+nan", "-nan", "nan(ind)", "-nan(ind)"},
                            f"PLINK 2 undefined estimate {ids}")
                    classes["nan"] += 1
                else:
                    require(float(raw) == -math.inf, f"PLINK 2 negative infinity {ids}")
                    classes["negative_infinity"] += 1
            else:
                expected = num / den
                # Upstream prints six significant digits after floating-point subtraction.
                limit = 0 if not num else 0.5001 * 10**(math.floor(math.log10(abs(expected))) - 5)
                require(abs(float(raw) - expected) <= limit + 2e-15, f"PLINK 2 kinship {ids}")
                classes["finite"] += 1
    return dict(pairs=len(pairs), classes=dict(classes), sha256=sha(report))


def check_run(dest, code, inputs=()):
    status = {0: "completed-with-warnings", 2: "failed", 3: "skipped"}[code]
    result = json.loads((dest/"analysis-status.json").read_text(encoding="utf-8"))
    require(result == dict(status=status, exit_code=code), f"Check status for {dest.name}")
    warnings = (dest/"WARNINGS.md").read_text(encoding="utf-8")
    outputs = [dest/"WARNINGS.md", dest/"analysis-status.json"]
    if code:
        require(("SKIP3" if code == 3 else "FAIL2") in warnings, "Missing corrective action")
        require(not (dest/"pairs.tsv").exists(), "Partial pairs table on skip or failure")
    else:
        outputs.append(dest/"pairs.tsv")
    manifest = (dest/"manifest.yaml").read_text(encoding="utf-8")
    require(warnings.strip() and all(sha(f) in manifest for f in [*outputs, *inputs]),
            f"Check warning or manifest hashes for {dest.name}")


def compare_java(folder, command, pairs, name, cutoff, boundary, cross=None, pedigree=False, batch=None):
    dest = folder/name
    flags = ["--bfile", "panel", "--cutoff", cutoff, "--boundary", boundary, "--out", dest]
    inputs = [folder/("panel." + ext) for ext in ("bed", "bim", "fam")]
    if cross is not None:
        flags.extend(["--groups", "groups.tsv", "--cross-cutoff", cross])
        inputs.append(folder/"groups.tsv")
    if pedigree:
        flags.extend(["--formula", "pedigree"])
    if batch:
        flags.extend(["--batch-pairs", str(batch)])
    run(folder, [*command, *flags])
    check_run(dest, 0, inputs)
    decisions, comparisons, ties, formulas = Counter(), Counter(), Counter(), Counter()
    with (dest/"pairs.tsv").open(encoding="utf-8", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        require(rows.fieldnames == HEADER, "Unexpected pairs.tsv header")
        for row, (ids, same_group, counts) in zip(rows, pairs, strict=True):
            label = f"{name} {ids}"
            require(None not in row and None not in row.values(), "Column count " + label)
            require(tuple(row[k] for k in IDS) == ids, "Pair identity/order " + label)
            require(tuple(int(row[k]) for k in COUNTS) == counts, "Pair counts " + label)
            average = pedigree and ids[0] == ids[2] and ids[0] != "0"
            formula = "average" if average else "minimum"
            scope = "pooled" if cross is None else "within" if same_group else "cross"
            limit = Fraction(cross if scope == "cross" else cutoff)
            require(row["SCOPE"] == scope and row["FORMULA"] == formula, "Rule selection " + label)
            require(Fraction(row["CUTOFF"]) == limit, "Decimal precision " + label)
            num, den = ratio(counts, average)
            require((int(row["NUMERATOR"]), int(row["DENOMINATOR"])) == (num, den), "Ratio " + label)
            if den:
                value = Fraction(num, den)
                require(math.isclose(float(row["KINSHIP"]), float(value), rel_tol=1e-14, abs_tol=1e-15),
                        "Coefficient " + label)
                comparison = "ABOVE" if value > limit else "BELOW" if value < limit else "EQUAL"
                flag = value >= limit if boundary == "ge" else value > limit
                decision = "FLAG" if flag else "PASS"
                if comparison == "EQUAL":
                    ties[scope] += 1
            else:
                require(row["KINSHIP"] == "NA", "Unassessable coefficient " + label)
                comparison = "ZERO_HETEROZYGOSITY" if counts[0] else "NO_JOINT_CALLS"
                decision = "UNRESOLVED"
            require(row["COMPARISON"] == comparison and row["DECISION"] == decision,
                    "Threshold decision " + label)
            formulas[formula] += 1
            decisions[decision] += 1
            comparisons[comparison] += 1
    return dict(pairs=len(pairs), formulas=dict(formulas), decisions=dict(decisions), ties=dict(ties),
                comparisons=dict(comparisons), sha256=sha(dest/"pairs.tsv"), cutoff=cutoff,
                cross_cutoff=cross, boundary=boundary, batch_pairs=batch)


def check_errors(root, command):
    # This entire panel is unassessable, even where joint calls exist.
    fixed = root/"fixed"
    write_inputs(fixed, [("a", "1", "g", [0, None]), ("b", "2", "g", [0, 0])])
    edge = root/"edge"
    (edge/"incomplete.tsv").write_bytes(b"FID\tIID\tGROUP\nfamily\ta\tred\n")
    failures = {}
    for name, folder, prefix, extra, code in [
            ("missing", edge, "absent", [], 3), ("unassessable", fixed, "panel", [], 3),
            ("incomplete", edge, "panel", ["--groups", "incomplete.tsv", "--cross-cutoff", "0.177"], 2),
            ("invalid", edge, "panel", ["--groups", "groups.tsv"], 2)]:
        dest = folder/name
        run(folder, [*command, "--bfile", prefix, "--cutoff", "0.345", "--boundary", "ge",
                     "--out", dest, *extra], code)
        check_run(dest, code)
        failures[name] = code
    return failures


def verify(root, plink2, command):
    result = {}
    for label, build in [("edge", boundary_panel), ("large", large_panel)]:
        folder = root/label
        people = build()
        write_inputs(folder, people)
        pairs = list(count_pairs(people))
        source = compare_plink(folder, plink2, pairs)
        cases = {}

        def test(name, *args, **kwargs):
            cases[name] = compare_java(folder, command, pairs, name, *args, **kwargs)

        if label == "edge":
            test("pooled", "0.177", "gt")
            test("pedigree", "0.177", "gt", pedigree=True, batch=7)
            test("strict", "0.0884", "gt", "0.354", batch=5)
            test("inclusive", "0.0884", "ge", "0.354")
            # Both decimal thresholds round to the same binary64 numbers as
            # the preceding case. The exact rational comparison must differ.
            test("above", "0.088400000000000001", "ge", "0.354000000000000001")
            test("r048", "0.345", "ge", "0.177")
            for case in ["strict", "inclusive", "r048"]:
                require(set(cases[case]["ties"]) == {"within", "cross"}, f"Missing ties in {case}")
            require(cases["inclusive"]["decisions"] != cases["strict"]["decisions"]
                    == cases["above"]["decisions"], "Threshold controls ineffective")
            require(cases["pooled"]["decisions"] != cases["pedigree"]["decisions"],
                    "Average formula control ineffective")
            require({"NO_JOINT_CALLS", "ZERO_HETEROZYGOSITY"} <= cases["pooled"]["comparisons"].keys(),
                    "Missing unassessable classes")
        else:
            test("r048", "0.345", "ge", "0.177", batch=701)
        result[label] = dict(samples=len(people), markers=len(people[0][3]), plink2=source, java=cases,
                             inputs={p.name: sha(p) for p in [*folder.glob("panel.*"), folder/"groups.tsv"]})
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "plink2", "work"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    root, jar, java, plink2 = (p.resolve() for p in (args.work, args.jar, args.java, args.plink2))
    lock_path = Path(__file__).resolve().parents[1]/"plink-runtime-lock.json"
    lock = json.loads(lock_path.read_text(encoding="utf-8"))
    require(sha(plink2) == lock["archives"]["plink2"]["members"]["plink2.exe"],
            "Supply the pinned PLINK 2 executable from plink-runtime-lock.json")
    for path in (java, jar):
        if not path.is_file():
            raise FileNotFoundError(2, "Missing Java runtime or JAR", str(path))
    root.mkdir(parents=True)
    command = [java, "-jar", jar, "plink-tools", "--task", "king", "--no-config", "--no-log"]
    report = dict(jar_sha256=sha(jar), plink2_sha256=sha(plink2), verifier_sha256=sha(Path(__file__)),
                  lock_sha256=sha(lock_path), scope="Synthetic diploid hard calls. PLINK 2 checks "
                  "counts and minimum kinship. Python checks both formulas and all decisions.")
    panels = verify(root, plink2, command)
    report["panels"] = panels
    report["negative"] = check_errors(root, command)
    report["plink2_rows"] = sum(p["plink2"]["pairs"] for p in panels.values())
    report["java_rows"] = sum(case["pairs"] for p in panels.values() for case in p["java"].values())
    (root/"comparison.json").write_bytes((json.dumps(report, sort_keys=True, indent=2) + "\n").encode())
    print("PLINK 2 rows", report["plink2_rows"], "Java rows", report["java_rows"], report["negative"])


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as error:
        print(f"SKIP3. Restore {error.filename} and retry with a new work directory.", file=sys.stderr)
        sys.exit(3)
    except Exception as error:
        print(f"FAIL2. {error}. Check inputs and builds. Use a fresh work directory.", file=sys.stderr)
        sys.exit(2)
