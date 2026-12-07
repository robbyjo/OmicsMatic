"""Verify optional ordering and saved-record selection against released East Asian fineSTRUCTURE data."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from xml.etree import ElementTree


def rows(path, sep):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.reader(f, delimiter=sep, skipinitialspace=True))


def partition(element):
    return [p.split(",") for p in re.findall(r"\(([^()]*)\)", element.findtext("Pop"))]


def native(jar, route, counts, flags, output):
    cmd = ["java", "-jar", str(jar), "finestructure", route, "--counts", str(counts),
           *map(str, flags), "--out", str(output)]
    subprocess.run(cmd, check=True, capture_output=True, text=True)
    status = json.loads((output / "analysis-status.json").read_text())
    if status["exit_code"] != 0:
        raise RuntimeError(f"Unreportable {route} result: {status}")
    return rows(output / "results.tsv", "\t")


def verify(jar, data, scratch):
    jar = jar.resolve(strict=True)
    base = "EastAsiaSimple.EMlinked."
    counts = data / (base + "chunkcounts.out")
    mcmc = data / (base + "mcmc.xml")
    tree = data / (base + "tree.xml")
    original = rows(data / (base + "meancoincidence.csv"), ",")
    names = original[0][1:]
    source = {row[0]: dict(zip(names, map(float, row[1:]), strict=True)) for row in original[1:]}
    chain = ElementTree.parse(mcmc).findall(".//Iteration")
    saved_tree = ElementTree.parse(tree).find(".//Iteration")
    if len(names) != 140 or len(chain) != 1000:
        raise ValueError("Unexpected empirical example dimensions")
    with counts.open() as f:
        text = [line.split() for line in f if line.strip() and not line.startswith("#")]
    if text[0][1:] != names or [row[0] for row in text[1:]] != names:
        raise ValueError("Recipient and donor names differ")
    weights = [list(map(float, line[1:])) for line in text[1:]]
    compressed = scratch / "chain.xml.gz"
    with mcmc.open("rb") as original_xml, gzip.open(compressed, "wb") as zipped:
        shutil.copyfileobj(original_xml, zipped)

    order_cases = []
    for name, state, args in (("tree", saved_tree, ["--order-state", tree]),
                               ("draw500", chain[499], ["--order-state", compressed, "--order-record", "500"])):
        ordered = [n for group in partition(state) for n in group]
        table = native(jar, "coincidence", counts, ["--mcmc", compressed, *args], scratch / name)
        if table[0] != ["coincidence", *ordered] or [r[0] for r in table[1:]] != ordered:
            raise ValueError("Incorrect explicit state ordering")
        compared = 0
        for row in table[1:]:
            for donor, value in zip(ordered, row[1:], strict=True):
                if float(value) != source[row[0]][donor]:
                    raise ValueError("Reordering changed a published co-clustering probability")
                compared += 1
        order_cases.append({"order_from": name, "cells_exact": compared})

    selected = []
    for record in (1, 500, 1000):
        groups = partition(chain[record-1])
        members = {n: i for i, group in enumerate(groups) for n in group}
        ordered = list(map(str, range(len(groups))))
        table = native(jar, "copying-matrix", counts, ["--state", compressed, "--record", record],
                       scratch / f"selected-{record}")
        if table[0] != ["relXmat", *ordered] or [r[0] for r in table[1:]] != ordered:
            raise ValueError("Incorrect saved population order")
        max_error = 0.0
        for i, group in enumerate(groups):
            by_donor = [math.fsum(weights[n][d] for n, sample in enumerate(names) if members[sample] == i)
                        for d in range(len(names))]
            total = math.fsum(by_donor)
            for j, donors in enumerate(groups):
                denom = total * (len(donors) - int(i == j))
                expected = math.fsum(x for x, donor in zip(by_donor, names) if members[donor] == j) / denom if denom else 0.0
                got = float(table[i+1][j+1])
                if not math.isfinite(got) or not math.isclose(got, expected, rel_tol=1e-13, abs_tol=1e-15):
                    raise ValueError(f"Incorrect relative copying value at saved record {record}, groups {i},{j}")
                max_error = max(max_error, abs(got - expected))
        selected.append({"record": record, "populations": len(groups), "cells": len(groups)**2, "max_error": max_error})

    with jar.open("rb") as f:
        checksum = hashlib.file_digest(f, "sha256").hexdigest()
    return {"status": "PASS", "jar_sha256": checksum, "individuals": len(names),
            "saved_partitions": len(chain), "reordered_coincidence": order_cases, "selected_relative_copying": selected}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--data", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="native-posterior-", dir=args.out.parent) as tmp:
        result = verify(args.jar, args.data, Path(tmp))
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
