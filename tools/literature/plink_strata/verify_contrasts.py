#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check native shared-control contrasts against six independent PLINK 2 logistic scans.

Requires the pinned local PLINK 2, a built OmicsMatic JAR, and the shipped simulations.
The three names describe artificial nested and disjoint groups, not study phenotypes.
"""
import argparse
from itertools import combinations
import json
from pathlib import Path
import subprocess
import sys
import tempfile

from verify import FIXTURES, PCS, compare, digest, execute, generate, read, table, upstream


HERE = Path(__file__).resolve().parent
FIXTURE_DIR = HERE.parents[2] / "src/test/resources/regenie"
NAMES = ("before11", "after10", "before9")
PROFILES = {"shared": ("0/1", "error"), "partial": ("1/2", "exclude")}


def check_plink(exe):
    lock = json.loads((HERE.parent / "plink-runtime-lock.json").read_bytes())
    if digest(exe) != lock["files"]["plink2/plink2.exe"]:
        raise ValueError("Supply the pinned PLINK 2 from plink-runtime-lock.json")
    version = execute([exe, "--version"], exe.parent).stdout.strip()
    if version != lock["engines"]["plink2"]["version_stdout"]:
        raise ValueError("Unexpected PLINK 2 version")
    return version


def cohort(work, people, profile):
    coding, policy = PROFILES[profile]
    header = ["fid", "iid", *NAMES, *PCS]
    values = []
    sequence = [0, 0]
    for i, person in enumerate(people):
        case = person["bt"]
        k = sequence[case]
        sequence[case] += 1
        if case:
            # Every before9 case is also a before11 case. Neither is an after10 case.
            include = (k % 7 < 4, k % 7 >= 4, k % 7 < 3)
        elif profile == "partial":
            include = (k % 6 not in (0, 1), k % 6 not in (0, 2), k % 6 not in (0, 3))
        else:
            include = (k % 47 != 0,) * 3
        codes = [str(case + int(coding[0])) if selected else "." for selected in include]
        pcs = [person[pc] for pc in PCS]
        if profile == "partial":
            if i % 43 == 6:
                pcs[-1] = "NA"
            if case and k % 29 == 0:
                codes = ["NA" if flag else "." for flag in include]
            if not case and k % 67 == 4:
                codes[0] = "NA"
        values.append([person["fid"], person["iid"], *codes, *pcs])
    table(work / "cohort.tsv", [header, *reversed(values)])
    return ["plink-tools", "--task", "glm", "--engine", "native", "--bfile", "test",
            "--cohort", "cohort.tsv", "--model", "logistic", "--binary-coding", coding,
            "--covariates", ",".join(PCS), "--contrasts", ",".join(NAMES), "--missing", policy,
            "--genome-build", "GRCh38", "--out", "native"]


def reference(work, plink, profile):
    people, ids = generate(FIXTURE_DIR, work)
    command = cohort(work, people, profile)
    # Decode the physical cohort by paired identities, independently of FAM order.
    samples = {(r["fid"], r["iid"]): r for r in read(work / "cohort.tsv")}
    order = [(r["fid"], r["iid"]) for r in people]
    assert len(order) == len(samples) == 500 and set(order) == samples.keys()
    coding = PROFILES[profile][0].split("/")
    members, scans, membership, overlap = {}, {}, [], []
    for name in NAMES:
        controls, cases = set(), set()
        outside = missing = 0
        selected = []
        for key, row in samples.items():
            if row[name] == ".":
                outside += 1
            elif row[name] == "NA" or any(row[pc] == "NA" for pc in PCS):
                missing += 1
            else:
                y = coding.index(row[name])
                (controls, cases)[y].add(key)
                selected.append(dict(row, group=name, phenotype=y))
        members[name] = (cases, controls)
        scan, n = upstream(work, plink, selected, name, "base", "logistic")
        assert n == len(cases) + len(controls) == 500 - outside - missing
        assert [r["ID"] for r in scan] == ids
        scans[name] = scan
        membership.append(dict(stratum=name, panel="base", outside=outside, missing=missing,
                               cases=len(cases), controls=len(controls)))
    for left, right in combinations(NAMES, 2):
        a, b = members[left], members[right]
        shared_cases, shared_controls = len(a[0] & b[0]), len(a[1] & b[1])
        assert not (a[0] & b[1] or b[0] & a[1])
        assert 0 < shared_controls and (a[1] == b[1]) == (profile == "shared")
        assert shared_cases == (len(b[0]) if (left, right) == ("before11", "before9") else 0)
        overlap.append(dict(panel="base", left=left, right=right, shared_cases=shared_cases,
                            shared_controls=shared_controls))
    return command, ids, order, members, scans, membership, overlap


def check_table(path, expected):
    rows = [{k: str(v) for k, v in row.items()} for row in expected]
    assert read(path) == rows, (path.name, rows, read(path))


def check_profile(work, plink, java, profile):
    command, ids, order, members, scans, membership, overlap = reference(work, plink, profile)
    inputs = ["test.bed", "test.bim", "test.fam", "cohort.tsv"]
    hashes = {key: digest(work / key) for key in inputs}
    process = execute([*java, *command], work)
    dest = work / "native"
    assert "WARNING" in process.stderr and "issues.tsv" in (dest / "WARNINGS.md").read_text(encoding="utf8")
    assert json.loads((dest / "analysis-status.json").read_bytes())["status"] == "completed-with-warnings"
    check_table(dest / "membership.tsv", membership)
    check_table(dest / "overlap.tsv", overlap)
    panels = read(dest / "panels.tsv")
    assert [(p["stratum"], p["panel"]) for p in panels] == [(name, "base") for name in NAMES]
    emitted, withheld = read(dest / "results.tsv"), read(dest / "issues.tsv")
    assert len(emitted) + len(withheld) == len(NAMES) * len(ids)
    # Before scanning, PLINK excludes outside and missing people. At each marker,
    # count called cases and controls directly from the packed BED, even on failed fits.
    bed = (work / "test.bed").read_bytes()
    called = {marker: {key for i, key in enumerate(order)
                       if (bed[3 + 125*j + i//4] >> (2*(i % 4))) & 3 != 1}
              for j, marker in enumerate(ids)}
    reports = []
    for panel in panels:
        name = panel["stratum"]
        cases, controls = members[name]
        assert int(panel["eligible"]) == len(cases) + len(controls)
        assert int(panel["covariate_terms"]) == len(PCS)
        for row in emitted + withheld:
            if row["stratum"] != name:
                continue
            available = called[row["id"]]
            positive, negative = len(cases & available), len(controls & available)
            assert int(row["n"]) == positive + negative, (name, row)
            if "cases" in row:
                assert (int(row["cases"]), int(row["controls"])) == (positive, negative)
        result = compare(dest, scans[name], name, "base", "logistic", ids)
        assert result["withheld"]["fixed"] == "CONST_OMITTED_ALLELE"
        assert result["withheld"]["sparse"] == "SEPARATION,ALT1"
        result["reference_sha256"] = digest(work / f"logistic-{name}-base.Y.glm.logistic")
        reports.append(result)
    assert all(digest(work / key) == expected for key, expected in hashes.items())
    outputs = ("panels.tsv", "membership.tsv", "overlap.tsv", "results.tsv", "issues.tsv")
    return dict(profile=profile, arguments=command, membership=membership, overlap=overlap,
                comparisons=reports, inputs=hashes, outputs={k: digest(dest / k) for k in outputs})


def main():
    if not __debug__:
        raise ValueError("Run without Python optimization to enable all checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", type=Path, default=Path("java"))
    for name in ("jar", "plink2", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise ValueError("Choose a new --out JSON file")
    plink = args.plink2.resolve()
    java = [args.java.resolve() if args.java.is_file() else str(args.java), "-jar", args.jar.resolve()]
    files = {"jar": args.jar, "plink2": plink, "verifier": Path(__file__),
             "helpers": HERE / "verify.py", "lock": HERE.parent / "plink-runtime-lock.json"}
    hashes = {k: digest(path) for k, path in files.items()}
    version = check_plink(plink)
    profiles = []
    for key in PROFILES:
        with tempfile.TemporaryDirectory(prefix="plink-contrasts-") as temp:
            profiles.append(check_profile(Path(temp), plink, java, key))
    assert all(digest(path) == hashes[k] for k, path in files.items())
    reports = [row for profile in profiles for row in profile["comparisons"]]
    reported = sum(row["reported"] for row in reports)
    withheld = sum(len(row["withheld"]) for row in reports)
    assert reported + withheld == 6 * 102
    result = dict(plink2=version, sha256=hashes, fixtures=FIXTURES, profiles=profiles,
                  reported=reported, withheld=withheld)
    with args.out.open("xb") as output:
        output.write((json.dumps(result, indent=2) + "\n").encode("utf8"))
    print(f"Verified {reported} associations and {withheld} withheld tests across six contrasts.")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print(f"SKIP3. Missing {exc.filename}. Supply Java, the JAR, original PLINK 2 and examples.",
              file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, AssertionError, KeyError, subprocess.TimeoutExpired) as exc:
        print(f"FAIL2. {exc or 'Comparison failed'}. Check memberships, exclusions, estimates and inputs. "
              "Use a new --out JSON file.", file=sys.stderr)
        sys.exit(2)
