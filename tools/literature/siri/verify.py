# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare SIRI's ordered annotations, six raw counts per sample, PI values and NA masks."""
import csv
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess
import sys


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def rows(p):
    with p.open(encoding="utf8", newline="") as f:
        return list(csv.reader(f, delimiter="\t"))


def compare(original, native, samples):
    expected = rows(original / "results/intron.PI.txt")
    observed = rows(native / "intron.PI.txt")
    assert observed[0] == expected[0] and len(observed) == len(expected) > 1
    counts = rows(original / "count/count_intron.txt")
    assert rows(native / "count_intron.txt") == counts and len(counts) == len(expected) - 1
    assert all(len(row) == 7 + 6 * samples for row in counts)
    assert rows(native / "intron.U.txt") == [expected[0]] + [r for r in observed[1:] if r[7] == "U"]
    totals = rows(original / "count/Total.txt")[0]
    audit = rows(native / "samples.tsv")[1:]
    assert [row[1] for row in audit] == [f"s{i+1}" for i in range(samples)]
    assert [row[7] for row in audit] == totals
    missing = numeric = 0
    maximum = 0.0
    for ref, check in zip(expected[1:], observed[1:], strict=True):
        assert len(ref) == len(check) == 16 and ref[:14] == check[:14], (ref, check)
        for j in (14, 15):
            actual = check[j].split(",")
            assert len(actual) == samples
            for a, b in zip(actual, ref[j].split(","), strict=True):
                if b == "NA":
                    assert a == "NA"
                    missing += 1
                else:
                    diff = abs(float(a) - float(b))
                    assert 0 <= float(a) <= 1 and diff < 5.1e-12, (ref, check, j)
                    numeric += 1
                    maximum = max(maximum, diff)
    assert missing + numeric == len(counts) * 2 * samples
    return dict(events=len(counts), classes=dict(Counter(r[7] for r in expected[1:])),
                reads=list(map(int, totals)), raw_counts=len(counts)*6*samples,
                numeric_pi=numeric, missing_pi=missing, max_absolute_difference=maximum)


def verify(java, jar, control, out):
    out.mkdir()
    result = {}
    for tag, case in json.loads((control / "cases.json").read_text()).items():
        original = control / tag
        for file, checksum in case["sha256"].items():
            assert digest(original / file) == checksum
        files = control / "inputs"
        sample_list = out / (tag + ".tsv")
        with sample_list.open("x") as fh:
            fh.write("sample\talignment\n")
            for i, file in enumerate(case["bams"], 1):
                fh.write(f"s{i}\t{(files / file).resolve()}\n")
        folder = out / tag
        subprocess.run([java, "-jar", jar, "study-stats", "siri", "--input", sample_list,
                        "--gtf", files / case["gtf"], "--length", "100", "--anchor", "8",
                        "--read", case["layout"], "--lib", case["library"], "--out", folder,
                        "--no-config", "--no-log"], check=True)
        assert json.loads((folder / "analysis-status.json").read_text())["exit_code"] == 0
        result[tag] = compare(original, folder, len(case["bams"]))
    assert set(result) == {layout + "-" + lib for layout in ("S", "P") for lib in ("first", "second", "unstrand")}
    (out / "comparison.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Python assertions must be enabled")
    verify(sys.argv[1], *map(Path, sys.argv[2:]))
