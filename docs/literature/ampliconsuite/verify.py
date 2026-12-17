"""R005 comparisons on anonymous summary values and published Table 1. Python 3.11+ with openpyxl."""
import argparse
import ast
import csv
import hashlib
import io
import json
import operator
import os
import random
import subprocess
import tempfile
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

import openpyxl

PINS = {
    "amplicon_classifier.py": (
        "https://raw.githubusercontent.com/AmpliconSuite/AmpliconClassifier/"
        "f65fca00dca571e9b139999422428614c2009921/amplicon_classifier.py",
        "22d536be87f72cca3d09e7d9b4985505696bd39a19a927a228bbd9d559d48e3f"),
    "75a862bb-PrepareAA.py": (
        "https://raw.githubusercontent.com/AmpliconSuite/AmpliconSuite-pipeline/"
        "75a862bb9564eb00f16ed2aafceb02ee2060884e/PrepareAA.py",
        "cbc2593db3e002fb236721e7e1e44376453f9e873bc6ca7ef16559b20e101e32"),
    "cohort.xlsx": (
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC11549044.1/41588_2024_1949_MOESM3_ESM.xlsx",
        "8c6a883bbeebcb9c387ef40e6f37b10aa2afe88a61ec77d5ecb857f9821585b7"),
}


def read_pins(source):
    result = {}
    for name, (url, sha) in PINS.items():
        if source:
            payload = (source / name).read_bytes()
        else:
            with urllib.request.urlopen(url, timeout=120) as stream:
                payload = stream.read()
        if hashlib.sha256(payload).hexdigest() != sha:
            raise ValueError(f"Check source version for {name}")
        result[name] = payload
    return result


def write(file, header, rows):
    with file.open("w", newline="", encoding="utf8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)
    return file


def data(file):
    with file.open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def reference(pins):
    constants = {"categories", "compCycContCut", "cycCut", "compCut", "min_score_for_bfb", "__version__"}
    funcs = {"classifyAmpliconProfile", "classifyBFB", "convert_cnvkit_cnv_to_seeds"}
    scope = {"operator": operator}
    for name, version in (("amplicon_classifier.py", "0.4.11"), ("75a862bb-PrepareAA.py", "0.1344.1")):
        for node in ast.parse(pins[name]).body:
            if isinstance(node, ast.Assign):
                for target in node.targets:
                    if isinstance(target, ast.Name) and target.id in constants:
                        scope[target.id] = ast.literal_eval(node.value)
            if isinstance(node, ast.FunctionDef) and node.name in funcs:
                exec(compile(ast.Module(body=[node], type_ignores=[]), name, "exec"), scope)
        assert scope.pop("__version__") == version
    return scope


def run(opts, root, operation, file, *flags):
    folder = root / operation
    subprocess.run([opts.java, "-jar", opts.jar, "ampliconsuite", operation,
                    "--input", file, *flags, "--out", folder, "--no-config", "--no-log"],
                   cwd=root, timeout=90, check=True)
    return folder


def span_stats(axes):
    components = width = 0
    for windows in axes.values():
        points = sorted({p for w in windows for p in w})
        previous = False
        for a, b in zip(points, points[1:]):
            covered = any(x <= a and y >= b for x, y in windows)
            if covered:
                components += int(not previous)
                width += b - a
            previous = covered
    return components, width


def numerical(opts, root, pins):
    scope = reference(pins)
    choose = random.Random(11549044).choice
    controls = ([0] * 5, [88, 0, 12, 0, 0], [70, 0, 0, 30, 0], [80, 20, 0, 0, 0])
    targets, profiles, segments, reduced = {}, [], [], []
    kind = "multi timepoint"
    for i in range(480):
        key = f"s{i}"
        weights = list(controls[i % 4]) if i % 8 < 4 else [choose(range(21)) for _ in range(5)]
        signal = [choose((0, 1, 2, 4, 5)), choose((49999, 50000, 50001)),
                  choose((9999, 10000, 10001, 20000)), choose((4999, 5000, 5001, 10000))]
        criteria = [choose((.249, .25, .4)), choose((.294, .295, .5)), choose((.5, .501)),
                    choose((.599, .6)), choose((3.99, 4, 6))]
        amp = dict.fromkeys(scope["categories"][:5], 0.)
        for k, n in zip(amp, weights):
            amp[k] = n / max(1, sum(weights))
        initial = scope["classifyAmpliconProfile"](amp, *signal)
        bfb = scope["classifyBFB"](*criteria) is not None and initial != "No amp/Invalid"
        includes = choose((0, 1))
        flagged = bool(includes) if bfb else initial == "Cyclic"
        clusters = choose(range(4)) if flagged else 0
        empty = flagged and clusters == 0
        after = initial
        if empty and not bfb:
            after = max(("No amp/Invalid", "Linear amplification", "Complex non-cyclic"), key=amp.get)
        targets[key] = [initial, after, str(flagged and not empty).lower(), str(bfb).lower(),
                        str(max(int(flagged), clusters)), str(empty).lower()]
        profiles.append([kind, key, 1, *weights, *signal, *criteria, includes, clusters])
        for j, a in enumerate((0, 48000, 80000)):
            axis = f"axis{j // 2}"
            b, value = a + choose((49999, 50000, 55000)), choose((0, 1, 2, 3.2, 4.3))
            segments.append([kind, key, f"p{i // 2}", axis, a, b, value])
            reduced.append([axis, a, b, key, value])
    profile_file = write(root / "profiles.tsv",
                         "analysis_type sample_id amplicon_index invalid linear trivial noncyclic cyclic "
                         "rearrangements complex_content cyclic_content above_minimum foldback bfb_weight "
                         "distal bfb_ratio maximum bfb_has_ec ec_clusters", profiles)
    segment_file = write(root / "segments.tsv", "analysis_type sample_id subject axis start end log2", segments)
    numeric = write(root / "values.tsv", "axis x y name log2", reduced)
    f = scope["convert_cnvkit_cnv_to_seeds"](str(root) + os.sep, "numeric", str(numeric))
    expected = [float(line.split("\t")[-1]) for line in Path(f).read_text().splitlines()]
    result = run(opts, root, "review", profile_file, "--segments", segment_file)
    actual = data(result / "profiles.tsv")
    assert len(actual) == len(targets)
    assert {r["sample_id"]: list(r.values())[3:] for r in actual} == targets
    groups = defaultdict(lambda: defaultdict(list))
    error = 0.
    for row, value, segment in zip(data(result / "measurements.tsv"), expected, segments, strict=True):
        _, key, subject, axis, a, b, _ = segment
        assert row["sample_id"] == key and int(row["width"]) == b - a
        error = max(error, abs(float(row["copies"]) - value))
        eligible = b - a >= 50000 and value >= 4.5
        assert row["eligible"] == str(eligible).lower()
        if eligible:
            groups[subject][axis].append((a, b))
    assert error < 1e-12
    samples = data(result / "samples.tsv")
    assert len(samples) == len(targets) and {r["sample_id"] for r in samples} == set(targets)
    for row in samples:
        group = "p" + str(int(row["sample_id"][1:]) // 2)
        assert (int(row["merged_components"]), int(row["merged_width"])) == span_stats(groups[group])
    return dict(profiles=len(targets), initial_classes=dict(Counter(v[0] for v in targets.values())),
                bfb=sum(v[3] == "true" for v in targets.values()),
                fallback=sum(v[5] == "true" for v in targets.values()),
                measurements=len(expected), max_absolute_error=error, merged_subjects=len(samples) // 2)


def table1(opts, root, pins):
    wb = openpyxl.load_workbook(io.BytesIO(pins["cohort.xlsx"]), read_only=True, data_only=True)
    try:
        rows = iter(wb.worksheets[0].values)
        next(rows)
        next(rows)
        records = [tuple(row[i] for i in (0, 1, 2, 5)) for row in rows]
    finally:
        wb.close()
    assert len(records) == 4509
    header = "analysis_type sample_id amplicon_index amplicon_classification"
    result = run(opts, root, "cohort", write(root / "table.tsv", header, records))
    counts = defaultdict(Counter)
    for kind, key, index, label in records:
        assert (index == "#N/A") == (label == "#N/A")
        counts[kind, key][label] += 1
    calculated = {}
    for pair, c in counts.items():
        assert c.keys() <= {"ecDNA", "ChrAmp", "#N/A"}
        calculated[pair] = "ecDNA" if c["ecDNA"] else "ChrAmp" if c["ChrAmp"] else "NoAmp"
    samples = data(result / "samples.tsv")
    assert len(samples) == len(calculated) == 2344
    assert {(r["analysis_type"], r["sample_id"]): r["sample_classification"] for r in samples} == calculated
    expected = {"single timepoint": [2196, 654, 2126, 0, 458, 397, 1341, 0],
                "multi timepoint": [148, 47, 258, 0, 41, 24, 83, 0]}
    cohort = data(result / "cohort.tsv")
    assert len(cohort) == 2
    assert {r["analysis_type"]: list(map(int, list(r.values())[1:])) for r in cohort} == expected
    return dict(rows=len(records), samples_by_stratum=len(samples), cohort=cohort)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable verification")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    opts = parser.parse_args()
    opts.jar = opts.jar.resolve(strict=True)
    pins = read_pins(opts.source)
    with tempfile.TemporaryDirectory() as tmp:
        result = dict(jar_sha256=hashlib.sha256(opts.jar.read_bytes()).hexdigest(),
                      upstream_sha256={k: v[1] for k, v in PINS.items()},
                      sources={k: v[0] for k, v in PINS.items()},
                      numerical=numerical(opts, Path(tmp), pins), table1=table1(opts, Path(tmp), pins),
                      scope="Supplied summary statistics and Table 1 only. No full cohort inference.")
    with opts.out.open("x", encoding="utf8") as f:
        json.dump(result, f, indent=2, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
