# SPDX-License-Identifier: GPL-3.0-or-later
"""Original PLINK 1.9 --het controls and independent, explicitly chosen rate screens."""
import csv
import hashlib
import math
from pathlib import Path
import statistics
import subprocess

PLINK_SHA = "efc55270aba7216e4fcebdf781ee04e9fa556c2fe5be1f71c836ba73930a6b6b"
HET = ["FID", "IID", "O(HOM)", "E(HOM)", "N(NM)", "F"]
SCREEN = "FID IID GROUP HET_RATE MEAN SD Z DECISION".split()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def panel(prefix, people, markers):
    """Variant-major BED. Each fixture entry is the count of the second BIM allele."""
    fam = "".join(f"{fid} {iid} {father} {mother} {sex} -9\n"
                  for fid, iid, father, mother, sex in people)
    prefix.with_suffix(".fam").write_bytes(fam.encode())
    bim = "".join(f"1 v{j} 0 {100*j} A G\n" for j in range(1, len(markers)+1))
    prefix.with_suffix(".bim").write_bytes(bim.encode())
    bed = bytearray(b"\x6c\x1b\x01")
    for marker in markers:
        require(len(marker) == len(people), "Invalid synthetic variant width")
        for pos in range(0, len(marker), 4):
            bed.append(sum({0: 0, 1: 2, 2: 3, None: 1}[x] << (2*k)
                           for k, x in enumerate(marker[pos:pos+4])))
    prefix.with_suffix(".bed").write_bytes(bed)


def family(root):
    people = [("f", "father", "0", "0", 1), ("f", "mother", "0", "0", 2),
              ("f", "child1", "father", "mother", 1), ("f", "child2", "father", "mother", 2),
              ("g", "other", "0", "0", 1), ("h", "partial", "0", "0", 2),
              ("i", "absent", "0", "0", 1)]
    markers = [
        [0, 2, 1, 1, 1, 0, None],
        [1, 1, 1, None, 1, 1, None],                 # all observed calls heterozygous
        [None, None, 0, 1, None, None, None],         # no founder call
        [0, 0, 1, 2, 0, None, None],                 # founder monomorphism
        [None, 1, 2, 0, None, None, None],            # one called founder
        [None] * 7,
        [0, 0, 0, 0, 0, 0, None],
        [2, None, 2, 2, 1, None, None],
        [2, 0, 0, 1, 2, 0, None],
    ]
    panel(root/"family", people, markers)
    retained = [0, 1, 2, 4, 6]
    (root/"keep.txt").write_bytes("".join(f"{people[i][0]}\t{people[i][1]}\n"
                                        for i in reversed(retained)).encode())
    return people, markers, retained


def strata(root):
    # First group has one high outlier. Second group has |Z| exactly one with
    # population SD. Third has zero variance. The final sample has no calls.
    groups = ["main"]*16 + ["tie"]*4 + ["flat"]*2 + ["main"]
    people = [(f"f{i}", f"s{i}", "0", "0", 1) for i in range(len(groups))]
    counts = [0]*15 + [16, 0, 0, 16, 16, 8, 8, None]
    markers = [[None if n is None else 1 if j < n else 2*((i+j) % 2)
                for i, n in enumerate(counts)] for j in range(16)]
    panel(root/"strata", people, markers)
    with (root/"groups.tsv").open("x", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["FID", "IID", "GROUP"])
        for person, group in reversed(list(zip(people, groups))):
            writer.writerow([*person[:2], group])
    return people, markers, groups


def run(root, args):
    result = subprocess.run(args, cwd=root, capture_output=True, text=True,
                            errors="replace", timeout=120)
    if result.returncode:
        raise RuntimeError(f"Control exited {result.returncode}: {(result.stdout + result.stderr)[-900:]}")


def original(root, plink, name, prefix, small, nonfounders, keep):
    args = [plink, "--bfile", prefix, "--threads", "1", "--memory", "128", "--het"]
    if small:
        args.append("small-sample")
    if nonfounders:
        args.append("--nonfounders")
    if keep:
        args.extend(["--keep", root/"keep.txt"])
    run(root, [*args, "--out", name])
    lines = [line.split() for line in (root/(name+".het")).read_text().splitlines()]
    require(lines[0] == HET and all(len(row) == 6 for row in lines[1:]), "Unexpected .het report")
    return lines[1:]


def read(path, header):
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        require(reader.fieldnames == header, f"Unexpected {path.name} header")
        rows = list(reader)
    require(all(len(row) == len(header) and None not in row.values() for row in rows),
            f"Unexpected {path.name} row")
    return rows


def close(text, expected, label):
    require(math.isclose(float(text), expected, rel_tol=1e-12, abs_tol=1e-13), label)


def printed(raw, expected, label):
    # PLINK prints E(HOM) and F with four significant digits. Use the exponent
    # of the unrounded estimate, including at crossings of powers of ten.
    tolerance = 0 if expected == 0 else .5 * 10**(math.floor(math.log10(abs(expected))) - 3)
    require(abs(float(raw) - expected) <= tolerance + 1e-13, label)


def expected_values(people, markers, selected, small, nonfounders):
    # Count observed A2 copies directly. A site with no called founder but a
    # called child receives p=.5 in default mode and is omitted in small-sample mode.
    reference = [i for i in selected if people[i][2:4] == ("0", "0") or (nonfounders and not small)]
    sites = []
    for calls in markers:
        if not any(calls[i] is not None for i in selected):
            continue
        observed = [calls[i] for i in reference if calls[i] is not None]
        n, a = 2*len(observed), sum(observed)
        if small and not n:
            continue
        p = a/n if n else .5
        if not 1e-8 <= p <= 1-1e-8:
            continue
        correction = n/(n-1) if small else 1
        sites.append((calls, 1 - 2*p*(1-p)*correction))
    result = {}
    for i in selected:
        usable = [(v[i], e) for v, e in sites if v[i] is not None]
        n = len(usable)
        obs = sum(g != 1 for g, _ in usable)
        exp = math.fsum(e for _, e in usable)
        result[people[i][:2]] = (n, obs, exp, (obs-exp)/(n-exp) if n else None)
    return result


def check_het(directory, ref, expected):
    actual = read(directory/"het.tsv", HET + ["HET_RATE", "STATUS"])
    require([tuple(r[:2]) for r in ref] == [(r["FID"], r["IID"]) for r in actual] == list(expected),
            "Check retained FID/IID pairs and FAM order")
    rates = {}
    for raw, row in zip(ref, actual):
        key = tuple(raw[:2])
        n, obs, exp, coeff = expected[key]
        require(int(raw[2]) == int(row["O(HOM)"]) == obs and int(raw[4]) == int(row["N(NM)"]) == n,
                "Observed homozygote or nonmissing count differs")
        printed(raw[3], exp, "Original PLINK E(HOM) differs")
        close(row["E(HOM)"], exp, "Native E(HOM) differs")
        if n == 0:
            require(math.isnan(float(raw[5])) and row["STATUS"] == "NO_CALLS"
                    and row["F"] == row["HET_RATE"] == "NA", "Missing calls must be flagged")
            rates[key] = None
            continue
        require(row["STATUS"] == "OK", "Unexpected call status")
        printed(raw[5], coeff, "Original PLINK F differs")
        close(row["F"], coeff, "Native F differs")
        rates[key] = (n-obs)/n
        close(row["HET_RATE"], rates[key], "Heterozygote fraction differs")
    return rates


def check_screen(directory, groups, rates, sd, cutoff, boundary):
    rows = read(directory/"screen.tsv", SCREEN)
    require([(row["FID"], row["IID"]) for row in rows] == list(rates), "Screen sample order differs")
    decisions = {}
    for row, (key, rate) in zip(rows, rates.items()):
        group = groups[key]
        require(row["GROUP"] == group, "Check group mapping")
        values = [v for k, v in rates.items() if v is not None and groups[k] == group]
        mean = statistics.mean(values)
        spread = (statistics.stdev if sd == "sample" else statistics.pstdev)(values)
        if rate is None:
            require(row["HET_RATE"] == row["Z"] == "NA", "Missing sample received a score")
            decision = "NO_CALLS"
        else:
            close(row["HET_RATE"], rate, "Check grouped rate")
            close(row["MEAN"], mean, "Check grouped mean")
            close(row["SD"], spread, "Check grouped standard deviation")
            if spread == 0:
                require(row["Z"] == "NA", "Constant group received a score")
                decision = "UNRESOLVED"
            else:
                z = (rate-mean)/spread
                close(row["Z"], z, "Check signed z score")
                trigger = abs(z) > cutoff if boundary == "strict" else abs(z) >= cutoff
                decision = "REVIEW" if trigger else "KEEP"
        require(row["DECISION"] == decision, "Check screen decision")
        decisions[decision] = decisions.get(decision, 0) + 1
    return decisions


def controls(root: Path, plink: Path, java: Path, jar: Path):
    root, plink, java, jar = (p.resolve() for p in (root, plink, java, jar))
    require(hashlib.sha256(plink.read_bytes()).hexdigest() == PLINK_SHA, "Check pinned PLINK 1.9.0")
    root.mkdir(parents=True)
    people, markers, retained = family(root)
    cases = {}
    command = [java, "-jar", jar, "plink-tools", "--task", "het", "--no-config", "--no-log"]
    small_reference = None
    for name, small, all_samples, keep in [
            ("default", False, False, False), ("nonfounders", False, True, False),
            ("small", True, False, False), ("small-all", True, True, False),
            ("keep", False, False, True), ("keep-small", True, False, True)]:
        ref = original(root, plink, name, "family", small, all_samples, keep)
        if name == "small":
            small_reference = ref
        if name == "small-all":
            require(ref == small_reference, "Small-sample correction should still use founders")
        selected = retained if keep else list(range(len(people)))
        expected = expected_values(people, markers, selected, small, all_samples)
        dest = root/("java-"+name)
        args = [*command, "--bfile", root/"family", "--out", dest]
        if name != "default":
            args.extend(["--small-sample", str(small).lower(), "--nonfounders", str(all_samples).lower()])
        if keep:
            args.extend(["--keep", root/"keep.txt"])
        run(root, args)
        rates = check_het(dest, ref, expected)
        cases[name] = {"matched_rows": len(ref), "no_calls": sum(v is None for v in rates.values()),
                       "child1_nonmissing": expected[("f", "child1")][0]}

    people, markers, strata_names = strata(root)
    ref = original(root, plink, "groups", "strata", False, False, False)
    expected = expected_values(people, markers, list(range(len(people))), False, False)
    groups = {p[:2]: g for p, g in zip(people, strata_names)}
    screens = {}
    for sd, cutoff, boundary in [("sample", 3, "strict"), ("population", 1, "strict"),
                                  ("population", 1, "inclusive")]:
        label = f"{sd}-{cutoff}-{boundary}"
        dest = root/("java-"+label)
        run(root, [*command, "--bfile", root/"strata", "--out", dest, "--groups", root/"groups.tsv",
                   "--sd", sd, "--cutoff", str(cutoff), "--boundary", boundary])
        rates = check_het(dest, ref, expected)
        screens[label] = check_screen(dest, groups, rates, sd, cutoff, boundary)
    return {"plink_sha256": PLINK_SHA, "family": cases, "screens": screens,
            "distinct_plink_rows": sum(v["matched_rows"] for v in cases.values()) + len(ref),
            "matched_java_rows": sum(v["matched_rows"] for v in cases.values()) + len(ref)*len(screens),
            "screen_rows": len(ref)*len(screens), "small_sample_uses_founders_with_nonfounders": True,
            "scope": "PLINK validates heterozygosity tables. Grouped rate screens use Python statistics."}
