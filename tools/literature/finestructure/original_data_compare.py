"""Check the complete published East Asian matrix and optional packaged extractions."""
import argparse
import csv
import hashlib
import json
import math
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path


PREFIX = "EastAsiaSimple.EMlinked."
SOURCE = {
    "chunkcounts.out": "82fc8f8eb9d1ced649f75b7172db5529ff13b7613f858125140c07101738e4bc",
    "mcmc.xml": "ac49543953a1d6ebb139ebe3557b0e2db42f8f7b41c4702221d096af5f175e96",
    "tree.xml": "dd6c40b4e5c1065176ae0c218293cd4d045ae62cbcb61dded9388d40a029d6bf",
    "mapstate.csv": "2cb3658e947319e9ec58af84734c0b28f4b25d4e85e837d3e6298bff90de5194",
    "meancoincidence.csv": "fa3530daf044615abed1ba2426c72d503491b92368084b19cd0d79114d8ea312",
}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path, sep, comment=False):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        if comment:
            assert next(stream).startswith("#Cfactor ")
        rows = list(csv.reader(stream, delimiter=sep, skipinitialspace=True))
    axis = [v.strip() for v in rows[0][1:]]
    assert len(set(axis)) == len(axis)
    assert [row[0].strip() for row in rows[1:]] == axis
    values = []
    for row in rows[1:]:
        assert len(row) == len(axis) + 1
        values.append([float(v) for v in row[1:]])
    return rows[0][0], axis, values


def partition(iteration, indices):
    raw = iteration.findtext("Pop")
    tokens = re.findall(r"\(([^()]*)\)", raw)
    assert "".join("(" + s + ")" for s in tokens) == raw
    groups = [[indices[label.strip()] for label in s.split(",")] for s in tokens]
    assert sorted(x for group in groups for x in group) == list(range(len(indices)))
    return groups


def compare(expected, observed, six_significant=False):
    assert len(expected) == len(observed)
    largest = 0
    unequal = 0
    rounded_matches = 0
    for xs, ys in zip(expected, observed):
        assert len(xs) == len(ys)
        for x, y in zip(xs, ys):
            assert math.isfinite(x) and math.isfinite(y)
            delta = abs(x - y)
            largest = max(largest, delta)
            unequal += x != y
            if six_significant:
                # The historical C++ printed with its default six significant digits.
                rounded_matches += float(format(x, ".6g")) == y
            else:
                assert math.isclose(x, y, rel_tol=1e-13, abs_tol=1e-15), (x, y)
    result = {"cells": sum(map(len, expected)), "max_absolute_error": largest,
              "nonidentical_binary64_values": unequal}
    if six_significant:
        result["matching_at_six_significant_digits"] = rounded_matches
    return result


def check(inputs, jar=None, legacy_bin=None):
    paths = {k: inputs / (PREFIX + k) for k in SOURCE}
    assert {k: digest(p) for k, p in paths.items()} == SOURCE
    corner, ids, counts = table(paths["chunkcounts.out"], " ", comment=True)
    assert corner == "Recipient"
    inds = {key: i for i, key in enumerate(ids)}
    ns = len(ids)
    root = ET.parse(paths["mcmc.xml"]).getroot()
    draws = root.findall("Iteration")
    comment = root.findtext("comment")
    assert "Version: finestructure 0.0.2" in comment and "Seed: 1" in comment
    seen = [[0] * ns for _ in ids]
    sizes = Counter()
    numbers = []
    for draw in draws:
        groups = partition(draw, inds)
        assert len(groups) == int(draw.findtext("K"))
        sizes[len(groups)] += 1
        numbers.append(int(draw.findtext("Number")))
        for g in groups:
            for i in g:
                for j in g:
                    seen[i][j] += 1
    probabilities = [[v / len(draws) for v in row] for row in seen]
    name, rows, given = table(paths["meancoincidence.csv"], ",")
    assert name == "coincidence" and rows == ids
    pub_probability = compare(probabilities, given)
    assert pub_probability["nonidentical_binary64_values"] == 0
    tree = ET.parse(paths["tree.xml"]).getroot()
    assert len(tree.findall("Iteration")) == 1
    groups = partition(tree.find("Iteration"), inds)
    all_amounts = [math.fsum(counts[r][c] for r in g for c in range(ns)) for g in groups]
    relative = []
    for i, g in enumerate(groups):
        row = []
        for j, h in enumerate(groups):
            denominator = all_amounts[i] * (len(h) - int(i == j))
            amount = math.fsum(counts[r][c] for r in g for c in h)
            row.append(amount / denominator if denominator else 0.0)
        relative.append(row)
    name, labels, given = table(paths["mapstate.csv"], ",")
    assert name == "relXmat" and labels == [str(i) for i in range(len(groups))]
    pub_relative = compare(relative, given, six_significant=True)
    # The original public probability matrix matches exactly; the released X2
    # matrix has a reproducible discrepancy with its supplied inputs.
    assert pub_relative["matching_at_six_significant_digits"] == 1
    singleton_index = next(i for i, group in enumerate(groups) if len(group) == 1)
    weighted = lambda row: math.fsum(value * (len(groups[j]) - int(j == singleton_index))
                                      for j, value in enumerate(row))
    assert math.isclose(weighted(relative[singleton_index]), 1.0, abs_tol=1e-14)
    data = {"status": "PASS", "original_sample_count": ns, "original_draws": len(draws),
            "original_software_version": "0.0.2", "original_seed": 1,
            "published_xml_header": {x.tag: x.text for x in root.find("header")},
            "draw_numbers": {"first": numbers[0], "last": numbers[-1], "step": numbers[1]-numbers[0]},
            "clusters_per_draw": dict(sorted(sizes.items())), "tree_state_clusters": len(groups),
            "tree_singleton_groups": sum(len(g) == 1 for g in groups),
            "pairwise_probability_strictly_between_zero_and_one": sum(0 < x < 1 for row in probabilities for x in row),
            "published_coincidence": pub_probability, "published_X2": pub_relative,
            "all_X2_match_as_six_significant_digits": False, "source_members_sha256": SOURCE,
            "singleton_row_weighted_total": {"published": weighted(given[singleton_index]),
                         "recomputed": weighted(relative[singleton_index])},
            "X2_scope": "The distributed 17-by-17 relative copying table differs from the source formula applied to the distributed count matrix and tree grouping. The sole value equal at reported precision is the singleton diagonal."}
    assert numbers == list(range(0, 100000, 100)) and len(groups) == 17 and ns == 140
    if legacy_bin:
        engine = str(legacy_bin.resolve())
        version = subprocess.check_output([engine, "-V"], text=True).strip()
        assert version.startswith("finestructure 0.0.2 build date")
        data["standalone_0.0.2"] = {"version": version, "binary_sha256": digest(legacy_bin)}
        with tempfile.TemporaryDirectory(prefix="finestructure-original-") as tmp:
            for op, state, published, expected, axis, corner in [
                ("meancoincidence", "mcmc.xml", "meancoincidence.csv", probabilities, ids, "coincidence"),
                ("X2", "tree.xml", "mapstate.csv", relative, labels, "relXmat")]:
                result = Path(tmp) / (op + ".csv")
                subprocess.run([engine, "-X", "-Y", "-e", op, str(paths["chunkcounts.out"].resolve()),
                                str(paths[state].resolve()), str(result)], cwd=tmp, check=True)
                heading, order, got = table(result, ",")
                assert heading == corner and order == axis
                accuracy = compare(expected, got, six_significant=True)
                assert accuracy["matching_at_six_significant_digits"] == accuracy["cells"]
                same = paths[published].read_bytes() == result.read_bytes()
                _, _, released = table(paths[published], ",")
                published_agreement = compare(got, released, six_significant=True)
                assert same == (op == "meancoincidence")
                data["standalone_0.0.2"][op] = {
                    "formula": accuracy, "published": published_agreement,
                    "byte_identical_to_published": same, "output_sha256": digest(result)}
    if jar:
        with tempfile.TemporaryDirectory(prefix="finestructure-datacheck-") as tmp:
            for op, flag, source, axis, expect, corner in [
                ("coincidence", "--mcmc", "mcmc.xml", ids, probabilities, "coincidence"),
                ("copying-matrix", "--state", "tree.xml", labels, relative, "relXmat")]:
                dest = Path(tmp) / op
                subprocess.run(["java", "-jar", str(jar.resolve()), "finestructure", op,
                                "--counts", str(paths["chunkcounts.out"].resolve()), flag,
                                str(paths[source].resolve()), "--out", str(dest)], check=True)
                name, ordering, got = table(dest / "results.tsv", "\t")
                assert name == corner and ordering == axis
                data.setdefault("packaged", {})[op] = compare(expect, got)
            data["jar_sha256"] = digest(jar)
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path, help="directory holding the five original extracted files")
    parser.add_argument("--jar", type=Path)
    parser.add_argument("--legacy-bin", type=Path, help="Unmodified original standalone 0.0.2 binary")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    stats = check(args.inputs, args.jar, args.legacy_bin)
    with args.out.open("x", encoding="utf-8") as f:
        f.write(json.dumps(stats, indent=2, sort_keys=True) + "\n")
