# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the packaged genotype comparison against P042, R and fixed synthetic rankings."""
import argparse
import csv
from hashlib import sha256
import json
from math import isclose
from pathlib import Path
import random
import subprocess
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET

from reference import FILES, references


def write(path, rows):
    with path.open("w", encoding="utf8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check_frequency(file, expected):
    rows = read(file)
    assert len(rows) == len(expected)
    for row, (name, counts) in zip(rows, expected.items()):
        n = sum(counts)
        wt, het, hom = counts
        assert next(iter(row.values())) == name and int(row["n"]) == n
        for key, count in zip(("wt", "hetero", "homo"), counts):
            assert int(row[key]) == count and float(row[key+"_fraction"]) == count/n
        assert int(row["carriers"]) == het + hom and float(row["carrier_fraction"]) == (het + hom)/n
        assert int(row["deletion_copies"]) == het + 2*hom and int(row["alleles"]) == 2*n
        assert float(row["allele_frequency"]) == (het + 2*hom)/(2*n)


def check_plot(path, expected):
    doc = ET.parse(path)
    bars = doc.findall("./{*}g/{*}g")
    assert len(bars) == len(expected)
    for bar, values in zip(bars, expected):
        segments = bar.findall("./{*}rect")
        assert len(segments) == 3
        x = 220
        for rect, n in zip(segments, values):
            width = 620*n/sum(values)
            assert isclose(float(rect.get("x")), x, abs_tol=1e-9)
            assert isclose(float(rect.get("width")), width, abs_tol=1e-9)
            assert rect.findtext("{*}title").endswith(f" {n}/{sum(values)}")
            x += width


def controls(out, actual):
    rng = random.Random(20261223)
    counts = dict(actual)
    for i in range(150):
        counts[f"test{i}"] = [rng.randrange(1, n) for n in (900, 1000, 300)]
    counts.update(equal=[628, 605, 131], sparse=[1, 2, 1], extreme=[4000, 2, 3])
    write(out/"counts.tsv", [["cohort", "wt", "hetero", "homo"],
                             *[[k, *v] for k, v in counts.items()]])
    write(out/"top.tsv", [["wt", "carriers"], [3, 27], [0, 30], [15, 15], [30, 0], [26, 49]])
    calls, scores = [], []
    for kind, n in zip(("wt", "hetero", "homo"), counts["CUBRICS"]):
        for _ in range(n):
            name = f"T{len(calls)+1}"
            calls.append([name, kind, "FALSE", "S"+name])
            # Discrete percentage pairs create ties. Only genotype totals mirror the paper.
            scores.append([name, rng.randrange(31), rng.randrange(31)])
    rng.shuffle(calls)
    rng.shuffle(scores)
    calls.append(["NA", "wt", "TRUE", "control"])
    write(out/"calls.tsv", [["tumor_id", "gdel", "normal_control", "patient_id"], *calls])
    write(out/"scores.tsv", [["tumor_id", "v3_2", "v3_13"], *scores])
    return counts


def compare_results(out):
    tests = read(out/"aggregate/comparisons.tsv")
    reference = read(out/"r-contrasts.tsv")
    cells = read(out/"aggregate/cells.tsv")
    assert len(tests) == len(reference) and len(cells) == 6 * len(tests)
    for i, (test, target) in enumerate(zip(tests, reference)):
        assert test["comparison"] == target["label"]
        assert test["df"] == target["df"] == "2"
        assert test["expected_below_5"] == target["sparse"]
        assert test["status"] == ("SPARSE" if int(target["sparse"]) else "TESTED")
        for a, b in (("chi_square", "chi2"), ("log_p", "log_p"), ("min_expected", "minimum")):
            assert isclose(float(test[a]), float(target[b]), rel_tol=1e-11, abs_tol=1e-12)
        if float(target["p"]) == 0:
            assert test["p"] == "NA" and float(test["log_p"]) < -745
        else:
            assert isclose(float(test["p"]), float(target["p"]), rel_tol=1e-10)
        for j, v in enumerate(list(target.values())[-6:]):
            assert isclose(float(v), float(cells[6*i+j]["expected"]), rel_tol=1e-12)
    return len(tests)


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    jar = args.jar.resolve(strict=True)
    out = args.out.resolve()
    out.mkdir()

    def run(dest, source, file, *flags, code=0):
        cmd = [args.java, "-jar", str(jar), "study-stats", "genotype-compare", "--source", source,
               "--input", str(file), "--out", dest, *map(str, flags), "--no-config", "--no-log"]
        p = subprocess.run(cmd, capture_output=True, cwd=out, timeout=120)
        assert p.returncode == code, (dest, p.returncode, p.stderr[-500:])
        status = json.loads((out/dest/"analysis-status.json").read_text())
        assert status["exit_code"] == code
        if code:
            assert not list((out/dest).glob("*.tsv")) and not list((out/dest).glob("*.svg"))
            assert (b"SKIP3" if code == 3 else b"FAIL2") in p.stderr
        return p.stderr.decode(errors="replace")

    with TemporaryDirectory(dir=out) as d:
        source = Path(d)
        counts, pam50, top = references(source)
        assert "RECONSTRUCTED" in run("published", "p042", source/"st12.xlsx")
        warnings = run("example", "signatures", source/"df_apobec.tsv")
        assert "ZERO_MARGIN" in warnings and "RANKING SKIPPED" in warnings
        check_frequency(out/"example/frequencies.tsv", {"cases": [4, 1, 0], "controls": [3, 2, 0]})
        warnings = run("unmatched", "signatures", source/"df_apobec.tsv",
                       "--scores", source/"df_sig_snv_proportion.tsv", code=2)
        assert "Unmatched or duplicate score ID" in warnings
    check_frequency(out/"published/frequencies.tsv", counts)
    check_frequency(out/"published/pam50.tsv", pam50)
    check_plot(out/"published/frequencies.svg", counts.values())
    published = read(out/"published/comparisons.tsv")
    assert round(float(published[0]["p"]), 3) == 0.276 and float(published[1]["p"]) < .001
    rebuilt = read(out/"published/enrichment.tsv")[0]
    assert rebuilt["source"] == "PUBLISHED_PERCENTAGE"
    assert [int(rebuilt[k]) for k in ("top_wt", "top_carriers")] == top
    full = controls(out, counts)
    r = Path(__file__).resolve().with_name("reference.R")
    p = subprocess.run([args.rscript, "--vanilla", str(r)], cwd=out, capture_output=True, timeout=90)
    assert p.returncode == 0, p.stderr[-500:]
    version = p.stdout.decode().strip()
    run("aggregate", "counts", "counts.tsv", "--index", "CUBRICS")
    check_frequency(out/"aggregate/frequencies.tsv", full)
    check_plot(out/"aggregate/frequencies.svg", full.values())
    assert read(out/"aggregate/comparisons.tsv")[:2] == published
    n_tests = compare_results(out)
    write(out/"study.tsv", [["cohort", "wt", "hetero", "homo"], *[[k, *v] for k, v in counts.items()]])
    for j, target in enumerate(read(out/"r-top.tsv")):
        run(f"top{j}", "counts", "study.tsv", "--index", "CUBRICS",
            "--top-wt", target["wt"], "--top-carriers", target["carriers"])
        actual = read(out/f"top{j}/enrichment.tsv")[0]
        assert isclose(float(target["probability"]), float(actual["fisher_two_sided_p"]), rel_tol=1e-10)
        if not j:
            assert list(actual.values())[1:] == list(rebuilt.values())[1:]
    message = run("ranking", "signatures", "calls.tsv", "--scores", "scores.tsv", "--bin-size", "30")
    assert "BOUNDARY TIES" in message
    actual = read(out/"ranking/bins.tsv")
    expected = read(out/"r-bins.tsv")
    assert len(actual) == len(expected) == 46 and actual[-1]["n"] == "14"
    keys = ("wt", "hetero", "homo")
    check_plot(out/"ranking/bins.svg", [[int(row[k]) for k in keys] for row in expected])
    for i, (record, result) in enumerate(zip(actual, expected)):
        for k in (*keys, "bin"):
            assert record[k] == result[k]
        assert float(record["maximum_pct"]) == float(result["max"])
        assert float(record["minimum_pct"]) == float(result["min"])
        assert int(record["rank_start"]) == 30*i+1 and int(record["rank_end"]) == min(1364, 30*i+30)
        for key in keys:
            assert float(record[key+"_fraction"]) == int(result[key])/int(record["n"])
    test = read(out/"ranking/enrichment.tsv")[0]
    assert test["source"] == "MATCHED_SCORES"
    assert isclose(float(test["fisher_two_sided_p"]), float(read(out/"r-ranked.tsv")[0]["p"]), rel_tol=1e-10)
    run("missing", "p042", "missing.xlsx", code=3)
    run("altered", "p042", "study.tsv", code=2)
    print(json.dumps(dict(inputs=FILES, r=version, groups=counts, subtypes=pam50,
                          study=published, reconstructed=rebuilt, pearson_checks=n_tests,
                          fisher_checks=len(read(out/"r-top.tsv"))+1, simulated_bins=len(actual),
                          simulated_ties=sum(row["tie_at_end"] == "true" for row in actual),
                          public_id_overlap=0, exit_checks=[2, 3, 2]), sort_keys=True))


if __name__ == "__main__":
    main()
