# SPDX-License-Identifier: GPL-3.0-or-later
"""Reproduce both local R047 review modes. Use python -B, without -O."""
import argparse
import csv
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from reference import SOURCES, expected, fetch, read_rules

DECODE = ("sample auto_mean_coverage auto_pct_exc_dupe auto_pct_exc_overlap auto_pct_exc_adapter "
          "auto_pct_exc_total auto_pct_15x genome_mean_coverage genome_pct_exc_dupe genome_pct_exc_overlap "
          "genome_pct_exc_adapter genome_pct_exc_total genome_territory nx double_error_fraction freemix "
          "reads_properly_paired reads_mapped non_ref_genotype_concordance").split()
REPORTS = "sample auto_wgs genome_wgs stats selfsm nx read_haps concordance truth_sample variant_type".split()
SANGER = "sample freemix double_error_fraction coverage_15x proper_pairs min_length nrd".split()


def write(path, rows):
    with path.open("w", encoding="utf8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.reader(f, delimiter="\t"))


def grid():
    # The first three autosomal means straddle corrected 26X. Genome fields differ.
    mixes = ["0", ".00999999999999999999", ".01", ".0499999999999999999", ".05", "1"]
    depths = ["20.7" + "9" * 65, "20.8", "20.8" + "0" * 65 + "1"]
    pairs = [str(95 * 10**45 + i) for i in (-1, 0, 1)]
    chips = ["-", ".97999999999999999999", ".98", ".98000000000000000001", "1"]
    coverage = [".9499999999999999999", ".95", ".9500000000000000001"]
    for i, (mix, depth, paired, chip, at15, nx) in enumerate(product(
            mixes, depths, pairs, chips, coverage, ["-", ".3", ".5", ".7"])):
        yield [f"T{i}", depth, ".1", ".05", ".05", ".36", at15, "30", ".02", ".03", "0",
               ".3", "3000000000", nx, ["-", "0", "2e-3", ".01"][i % 4],
               mix, paired, str(100 * 10**45), chip]


def check_decode(path, inputs, fields, rules):
    metrics = read(path / "qaqc_metric.tsv")
    decisions = read(path / "decisions.tsv")
    assert metrics[0] == ["sample", *fields]
    assert len(metrics) == len(decisions) == 1 + len(inputs)
    totals = dict.fromkeys("samples pass review fail review_overridden missing_chip missing_nx missing_haps discordance_at_2pct".split(), 0)
    for row, actual, decision in zip(inputs, metrics[1:], decisions[1:]):
        values, result = expected(row, rules)
        assert decision == result and actual[0] == row[0] and len(actual) == 9, row[0]
        for i, (v, observed) in enumerate(zip(values, actual[1:])):
            if isinstance(v, str):
                assert observed == v
            elif i in (1, 3, 6):
                assert abs(Fraction(observed) - v) <= abs(v) / 10**33
            else:
                assert Fraction(observed) == v
        totals["samples"] += 1
        totals[result[1].lower()] += 1
        totals["review_overridden"] += result[2] != "-" and result[3] != "-"
        totals["missing_chip"] += values[7] == -1
        totals["missing_nx"] += values[2] == "-"
        totals["missing_haps"] += values[4] == "-"
        totals["discordance_at_2pct"] += values[7] == 2
    assert read(path / "summary.tsv") == [list(totals), list(map(str, totals.values()))]
    return totals


def sanger():
    cases, answers = [], []
    def neighbors(percent):
        return [f"{percent * 10**44 + i}/{100 * 10**44}" for i in (-1, 0, 1)]

    def status(ok):
        return "PASS" if ok else "FAIL"

    for mix, haps, bases, pairs, length in product(["0", ".01", ".049", ".05"],
                                                  ["-", "1/501", "1/500", "1/499"],
                                                  neighbors(95), neighbors(95), ["100", "101"]):
        check = "MISSING" if haps == "-" else status(Fraction(haps) < Fraction(1, 500))
        contamination = "PASS" if mix == "0" else "FAIL" if mix == ".05" else check
        coverage = status(Fraction(bases) >= Fraction(19, 20))
        paired = status(Fraction(pairs) > Fraction(19, 20))
        size = status(int(length) > 100)
        if "FAIL" in (contamination, paired, size):
            phase = "FAIL"
        elif contamination == "MISSING":
            phase = "HOLD"
        elif coverage == "FAIL":
            phase = "TOP_UP"
        else:
            phase = "PROCEED"
        for nrd in ["-", *neighbors(2)] if phase == "PROCEED" else ["-"]:
            identifier = f"S{len(cases)}"
            identity = "NOT_REACHED" if phase != "PROCEED" else (
                "MISSING" if nrd == "-" else status(Fraction(nrd) < Fraction(1, 50)))
            cases.append([identifier, mix, haps, bases, pairs, length, nrd])
            answers.append([identifier, contamination, coverage, paired, size, phase, identity])
    return cases, answers


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    jar = args.jar.resolve(strict=True)
    root = args.out.resolve()
    root.mkdir()
    fields, rules = read_rules()

    def run(folder, source, mode="input", code=0):
        command = [args.java, "-jar", str(jar), "seven-bridges-qc"]
        if folder != "sanger":
            command.append("decode")
        command.extend(["--" + mode, str(source), "--out", folder, "--no-log", "--no-config"])
        p = subprocess.run(command, capture_output=True, cwd=root, timeout=150)
        assert p.returncode == code, (folder, p.returncode, p.stderr[-500:])
        status = json.loads((root / folder / "analysis-status.json").read_text())
        assert status["exit_code"] == code
        if code:
            assert not list((root / folder).glob("*.tsv"))
            assert (b"SKIP3" if code == 3 else b"FAIL2") in p.stderr
        return p.stderr.decode(errors="replace")

    controls = list(grid())
    write(root / "measurements.tsv", [DECODE, *controls])
    warnings = run("decode", "measurements.tsv")
    assert all(name in warnings for name in ("NO_CHIP", "DISCORDANCE TIE", "NX", "INCOMPLETE"))
    decode = check_decode(root / "decode", controls, fields, rules)
    cases, answers = sanger()
    write(root / "sanger.tsv", [SANGER, *cases])
    run("sanger", "sanger.tsv")
    assert read(root / "sanger/decisions.tsv")[1:] == answers

    # One synthetic report set, reused for the guide. No participant records.
    wgs = "GENOME_TERRITORY MEAN_COVERAGE PCT_EXC_DUPE PCT_EXC_OVERLAP PCT_EXC_ADAPTER PCT_EXC_TOTAL PCT_15X".split()
    write(root / "auto", [wgs, "800 20.8 .1 .05 .05 .36 .95".split()])
    write(root / "genome", [wgs, "1000 30 .1 0 0 .25 .7".split()])
    write(root / "counts", [["SN", "reads properly paired:", "19"], ["SN", "reads mapped:", "20"]])
    write(root / "mix", [["#SEQ_ID", "RG", "FREEMIX"], ["X", "ALL", ".009"]])
    write(root / "chip", [["VARIANT_TYPE", "TRUTH_SAMPLE", "CALL_SAMPLE", "NON_REF_GENOTYPE_CONCORDANCE"],
                          ["SNP", "Y", "X", ".99"], ["INDEL", "Y", "X", "?"]])
    report = "X auto genome counts mix .3 - chip Y SNP".split()
    row = "X 20.8 .1 .05 .05 .36 .95 30 .1 0 0 .25 1000 .3 - .009 19 20 .99".split()
    write(root / "reports.tsv", [REPORTS, report])
    run("review", "reports.tsv", "reports")
    check_decode(root / "review", [row], fields, rules)

    # Keep unrelated upstream fixtures in separate tests with synthetic companions.
    tests = {}
    with TemporaryDirectory(dir=root) as d:
        src = Path(d)
        for name in SOURCES:
            if name != "supplement":
                (src / name).write_bytes(fetch(name))
        for name in ("auto", "genome", "counts", "chip", "mix"):
            (src / name).write_bytes((root / name).read_bytes())
        for name in ("stats", "concordance", "selfsm"):
            m, r = report.copy(), row.copy()
            if name == "stats":
                m[3] = "stats"
                r[16:18] = ["24", "26"]
            elif name == "concordance":
                m[0] = m[8] = r[0] = "NA12878"
                m[7] = "concordance"
                r[18] = "1"
                m[4] = "control"
                write(src / "control", [["#SEQ_ID", "RG", "FREEMIX"], [m[0], "ALL", ".009"]])
            else:
                m[0] = r[0] = "UNKNOWN_SM"
                m[4], m[6] = "selfsm", "haps"
                m[7:] = ["-"] * 3
                r[14:16] = ["2.51875e-05", ".00093"]
                r[18] = "-"
            write(src / "cases.tsv", [REPORTS, m])
            message = run(name, src / "cases.tsv", "reports")
            if name == "selfsm":
                assert "UNBOUND SAMPLE" in message
            tests[name] = check_decode(root / name, [r], fields, rules)
            actual = {entry[1]: entry[2] for entry in read(root / name / "sources.tsv")[1:]}
            files = {"reports": "cases.tsv", **{REPORTS[k]: m[k] for k in [1, 2, 3, 4, 6, 7] if m[k] != "-"}}
            assert actual == {key: sha256((src / file).read_bytes()).hexdigest() for key, file in files.items()}
        m = report.copy()
        m[1] = "legacy_wgs"
        write(src / "cases.tsv", [REPORTS, m])
        assert "PCT_EXC_ADAPTER" in run("legacy", src / "cases.tsv", "reports", 2)
    run("missing", "absent.tsv", code=3)
    write(root / "invalid.tsv", [DECODE, row, ["B", *row[1:17], "0", "-"]])
    assert "Line 3" in run("invalid", "invalid.tsv", code=2)
    print(json.dumps(dict(sources=SOURCES, rules=len(rules), metrics=fields, decode=decode,
                          sanger=len(answers), reports=tests, exit_checks=[3, 2, 2]), sort_keys=True))


if __name__ == "__main__":
    main()
