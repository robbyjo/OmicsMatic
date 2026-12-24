# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare GraftM assignments on synthetic weights over the four P054 taxonomies.

Provide a GraftM v0.14.0 checkout and the directory from danica.py. No sequences
or original placement calls are used. Only summary.json is an aggregate report.
"""
import argparse
import ast
import csv
import hashlib
import io
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys


SOURCE = {
    "classify.py": "2f88fa8bc7b3e2afd50bfdec43b70c8f4bbd5bad95a6b921d3d5f4025bffba9f",
    "summarise.py": "a6d839d99ad9c03b28d3b89412e95989432ea754fd340218ec5e65042127722e",
}
TAXONOMIES = {
    "bac_amoA": ("derep_combined_1_taxonomy.csv",
                 "a5cf3e9a1ac30412874656dc2dd1c0446e4e32c8f923440361f6a02c037bc630"),
    "arch_amoA": ("SR_Nitrososphaeraceae_amoA_pack_derep_taxonomy.csv",
                  "2903124adbfe837fb1fc62066ae2d2a5028e3fbea2e6fb2b5aed9dbea52a315e"),
    "pNXR": ("peri_nxrA_nar_taxonomy.csv",
             "e0e04ed45645f34c37d4da66e5342ff41925451a630dccdad59faf805892b97b"),
    "cNXR": ("cNXR_NAR_taxonomy.csv",
             "a065aaba4465efe231307004db6e14e58dcfbaa81232b42d5d222a513242165f"),
}
TOLERANCE = 1e-12


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def checked(path, expected):
    data = path.read_bytes()
    require(digest(data) == expected, f"Unexpected SHA-256 for {path.name}. Restore the specified release.")
    return data


def upstream(source):
    folder = source / "graftm"
    code = {name: checked(folder / name, expected) for name, expected in SOURCE.items()}
    classifier, writer = {}, {}
    exec(compile(code["classify.py"], "classify.py", "exec"), classifier)
    # The tabular writer uses only builtins. Load the original class as-is
    # without importing the unrelated BIOM and plotting dependencies.
    tree = ast.parse(code["summarise.py"], "summarise.py")
    node, = (n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == "Stats_And_Summary")
    exec(compile(ast.Module(body=[node], type_ignores=[]), "summarise.py", "exec"), writer)
    return classifier["Classify"], writer["Stats_And_Summary"]()


def fixtures(taxonomy):
    ids = list(taxonomy)
    groups, cases = [], {}

    def add(kind, *entries):
        i = len(groups)
        names = [[f"synthetic_read_{i}_{i % 3}", 1]]
        if i % 11 == 0:
            names.append([f"synthetic_read_{i}_{(i + 1) % 3}", 3])
        groups.append({"nm": names, "p": [[key, 0, weight] for key, weight in entries]})
        cases[kind] = cases.get(kind, 0) + 1

    for i, key in enumerate(ids):
        add("single", (key, 1.0))
        add("single_boundary", (key, .25), (key, .5))
        other, third = ids[(i + 1) % len(ids)], ids[(i + 2) % len(ids)]
        add("repeated_id", (key, .625), (other, .125), (key, .25))
        add("mixed", (key, .45), (other, .3), (third, .15))
    for a, b in itertools.combinations(ids, 2):
        add("tie", (a, .5), (b, .5))
        add("boundary", (a, .75), (b, .25))
        add("above_boundary", (a, .125), (b, .875))
        # Two siblings win the parent vote but an outsider wins the next
        # rank in isolation. Resolve must reject its incompatible parent.
        if len(taxonomy[a]) >= 3 and taxonomy[a][:-1] == taxonomy[b][:-1]:
            d = len(taxonomy[a]) - 1
            outsider = next((k for k in ids if len(taxonomy[k]) > d
                             and taxonomy[k][d - 1] != taxonomy[a][d - 1]), None)
            if outsider:
                add("parent_conflict", (a, .3125), (b, .3125), (outsider, .375))
    add("null", (None, .25), (ids[-1], .75))
    add("unknown", (ids[-2], .5), ("__unknown__", .375), (ids[-1], .125))
    return {"fields": ["classification", "unused", "like_weight_ratio"], "placements": groups}, cases


def compare(folder, reference, writer):
    expected = {(sample, name): call for sample, reads in reference.items() for name, call in reads.items()}
    total = len(expected)
    compared, worst = 0, 0.0
    assignments = folder / "assignments.tsv"
    with assignments.open(encoding="utf-8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t", strict=True)
        require(next(rows) == ["sample", "read", "lineage", "confidence"], "Assignment header changed")
        for sample, name, lineage, confidence in rows:
            call = expected.pop((sample, name), None)
            require(call is not None, f"Unexpected or duplicate read {sample}/{name}")
            require(lineage.split("; ") == call["placement"], f"Different lineage for {sample}/{name}")
            actual = [float(x) for x in confidence.split(";")]
            require(len(actual) == len(call["confidence"]), f"Different rank count for {sample}/{name}")
            for left, right in zip(actual, call["confidence"]):
                error = abs(left - right)
                require(math.isfinite(error) and error <= TOLERANCE,
                        f"Different confidence for {sample}/{name}, {left} versus {right}")
                worst = max(worst, error)
                compared += 1
    require(total and not expected, f"Missing {len(expected)} assignments")
    table = io.StringIO()
    paths = [{name: call["placement"] for name, call in reads.items()} for reads in reference.values()]
    writer.write_tabular_otu_table(list(reference), paths, table)
    want = table.getvalue().encode("utf-8")
    require((folder / "combined_count_table.txt").read_bytes() == want, "Nonidentical lineage count table")
    return dict(samples=len(reference), assignments=total, confidence_values=compared,
                max_abs_error=worst, count_rows=want.count(b"\n") - 1,
                count_table_exact=True, count_table_sha256=digest(want))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for key in ("jar", "source", "inputs", "out"):
        parser.add_argument("--" + key, required=True, type=Path)
    args = parser.parse_args()
    classify, writer = upstream(args.source)
    for name, sha in TAXONOMIES.values():
        checked(args.inputs / name, sha)
    args.out.mkdir(parents=True, exist_ok=False)
    report = dict(upstream_version="0.14.0", upstream_sha256=SOURCE, absolute_tolerance=TOLERANCE,
                  placements="Synthetic weights on deposited P054 taxonomy labels", markers={})
    for marker, (name, sha) in TAXONOMIES.items():
        path = args.inputs / name
        classifier = classify(str(path))
        data, cases = fixtures(classifier.taxonomy)
        placements = args.out / (marker + ".json")
        placements.write_bytes(json.dumps(data, separators=(",", ":")).encode("ascii"))
        result = dict(taxonomy=name, taxonomy_sha256=sha, ids=len(classifier.taxonomy),
                      placement_groups=len(data["placements"]), cases=cases, modes={})
        for mode in ("cutoff", "resolve"):
            reference = classifier.assignPlacement(str(placements), .75, mode == "resolve")
            folder = args.out / f"{marker}-{mode}"
            subprocess.run([args.java, "-jar", str(args.jar), "graftm", "classify",
                            "--taxonomy", str(path), "--placements", str(placements),
                            "--mode", mode, "--out", str(folder)], check=True)
            result["modes"][mode] = compare(folder, reference, writer)
        report["markers"][marker] = result
    runs = [r for m in report["markers"].values() for r in m["modes"].values()]
    report["totals"] = dict(taxonomy_ids=sum(m["ids"] for m in report["markers"].values()),
                            groups_per_mode=sum(m["placement_groups"] for m in report["markers"].values()),
                            assignments=sum(r["assignments"] for r in runs),
                            confidence_values=sum(r["confidence_values"] for r in runs),
                            max_abs_error=max(r["max_abs_error"] for r in runs),
                            exact_tables=sum(r["count_table_exact"] for r in runs))
    (args.out / "summary.json").write_bytes((json.dumps(report, indent=2) + "\n").encode("utf-8"))
    print(json.dumps(report["totals"]))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        sys.exit(f"FAIL2. {exc}. Check inputs and the Java build, then use a new output directory.")
