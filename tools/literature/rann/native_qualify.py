"""Compare the packaged native search to two genuine RANN releases and exhaustive distances."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import random
import subprocess
import sys


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_tsv(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        out = csv.writer(stream, delimiter="\t", lineterminator="\n")
        out.writerow(header)
        out.writerows(rows)


def prepare(root):
    rng = random.Random(865541)
    inputs = root / "inputs"
    inputs.mkdir()
    points = {}
    def panel(key, values):
        coords = list(values)
        points[key] = coords
        write_tsv(inputs / (key + ".tsv"), ["id", *("axis" + str(i+1) for i in range(len(coords[0])))],
                  ((f"{key}-{i+1}", *p) for i, p in enumerate(coords)))
    panel("grid", itertools.product(range(-4, 5), range(-3, 4)))
    panel("gridquery", [(0, 0), (1, 1), (0.5, 0.5), (-0.5, 0), (4, 3), (8, 4)])
    centers = [[rng.uniform(-30, 30) for _ in range(5)] for _ in range(6)]
    panel("cluster", [[rng.gauss(x, 2) for x in centers[i % 6]] for i in range(603)])
    panel("clusterquery", [points["cluster"][40], *[[rng.uniform(-30, 30) for _ in range(5)] for _ in range(47)]])
    panel("dup", [(-1, 0), (-1, -0.0), (1, 0), (0, 0), (0, 0), (0, -1)])
    panel("axis", [(x,) for x in (0, 3, 17, 1, 6, 30, 2, 12)])
    panel("axisquery", [(-10,), (0,), (1.5,), (5,), (50,)])
    cases = []
    def add(dataset, query, k, tree, search, eps, radius):
        name = "-".join(map(str, (dataset, query, k, tree, search, eps, radius)))
        cases.append(dict(name=name, data=dataset, query=query, k=k, tree=tree, search=search, eps=eps, radius=radius))
    for tree in ("kd", "bd"):
        for search in ("standard", "priority", "radius"):
            for eps in (0, 1.5):
                add("grid", "gridquery", 15, tree, search, eps, 2 if search == "radius" else 0)
                add("cluster", "clusterquery", 6, tree, search, eps, 25 if search == "radius" else 0)
            add("axis", "axisquery", 8, tree, search, 0, 3 if search == "radius" else 0)
        add("grid", "SELF", 6, tree, "standard", 0, 0)
        add("grid", "gridquery", 5, tree, "radius", 0, 0)
    for method in ("standard", "priority", "radius"):
        add("dup", "SELF", 6, "kd", method, 0, 0)
    write_tsv(root/"cases.tsv", list(cases[0]), (c.values() for c in cases))
    return points, cases


def direct(root, version, library):
    subprocess.run(["Rscript", "--vanilla", str(Path(__file__).with_name("native_reference.R")), version,
                    str(root/"cases.tsv"), str(root/"inputs"), str(root/version)],
                   env={**os.environ, "R_LIBS_USER": str(library)}, check=True)


def command(jar, inputs, case, out):
    args = ["java", "-jar", str(jar), "rann", "nn2", "--data", str(inputs/(case["data"] + ".tsv")),
            "--k", str(case["k"]), "--treetype", case["tree"], "--searchtype", case["search"], "--eps", str(case["eps"])]
    if case["search"] == "radius":
        args.extend(["--radius", str(case["radius"])])
    if case["query"] != "SELF":
        args.extend(["--query", str(inputs/(case["query"] + ".tsv"))])
    return [*args, "--out", str(out)]


def expected(path):
    with path.open() as stream:
        return [(int(i), float(v)) for i, v in csv.reader(stream, delimiter="\t")]


def check_case(points, case, root, jar):
    name = case["name"]
    data_name = case["data"]
    query_name = data_name if case["query"] == "SELF" else case["query"]
    data, query = points[data_name], points[query_name]
    output = root/"java"/name
    subprocess.run(command(jar, root/"inputs", case, output), check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    a = expected(root/"2.6.2"/(name+".tsv"))
    b = expected(root/"2.6.3"/(name+".tsv"))
    assert a == b, name
    with (output/"neighbors.tsv").open() as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        assert reader.fieldnames == ["query_id","rank","index","neighbor_id","distance"], name
        rows = list(reader)
    assert len(rows) == len(a) == len(query) * case["k"]
    unused = math.sqrt(sys.float_info.max)
    radius_mode = case["search"] == "radius"
    radius, eps = case["radius"], case["eps"]
    missing = changed = 0
    max_abs = max_oracle_abs = 0.
    for q, qp in enumerate(query):
        exhaustive = sorted(math.dist(qp, dp) for dp in data)
        inside = sum(x <= radius for x in exhaustive)
        guaranteed = sum(x < radius/(1+eps) for x in exhaustive)
        observed = set()
        for j in range(case["k"]):
            offset = q*case["k"] + j
            row, (expected_id, expected_dist) = rows[offset], a[offset]
            index, distance = int(row["index"]), float(row["distance"])
            label = "NA" if index == 0 else f"{data_name}-{index}"
            assert (index, row["neighbor_id"], row["query_id"], int(row["rank"])) == (
                    expected_id, label, f"{query_name}-{q+1}", j+1), (name, q, j, index, expected_id)
            if index == 0:
                assert radius_mode and distance == unused == expected_dist, (name, row)
                assert j >= (inside if eps == 0 else guaranteed), (name, q, j)
                missing += 1
                continue
            assert index not in observed
            observed.add(index)
            measured = math.dist(qp, data[index-1])
            assert math.isclose(distance, expected_dist, abs_tol=1e-12, rel_tol=2e-14)
            assert math.isclose(distance, measured, abs_tol=1e-12, rel_tol=2e-14)
            if radius_mode:
                assert distance <= radius + 1e-12
            assert distance <= (1 + eps)*exhaustive[j] + 1e-12, (name, q, j)
            if eps == 0:
                assert math.isclose(distance, exhaustive[j], abs_tol=1e-12, rel_tol=2e-14)
            changed += int(distance > exhaustive[j] + 1e-10)
            max_abs = max(max_abs, abs(distance - expected_dist))
            max_oracle_abs = max(max_oracle_abs, abs(distance - measured))
    return dict(ranks=len(rows), missing_ranks=missing, ranks_above_exact_distance=changed,
                max_original_distance_error=max_abs, max_exhaustive_metric_error=max_oracle_abs,
                original_ordered_indices_match=True, releases_identical=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", required=True, type=Path, help="new check directory")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--sha256", required=True)
    parser.add_argument("--lib262", required=True, type=Path)
    parser.add_argument("--lib263", required=True, type=Path)
    args = parser.parse_args()
    assert digest(args.jar) == args.sha256
    root = args.work.resolve()
    root.mkdir()
    (root/"java").mkdir()
    points, cases = prepare(root)
    for version, lib in [("2.6.2", args.lib262), ("2.6.3", args.lib263)]:
        direct(root, version, lib)
    results = {c["name"]: check_case(points, c, root, args.jar) for c in cases}
    changed = sum(case["ranks_above_exact_distance"] for case in results.values())
    assert changed > 0
    for tree in ("kd", "bd"):
        for search in ("standard", "priority"):
            assert any(results[c["name"]]["ranks_above_exact_distance"] > 0 for c in cases
                       if c["tree"] == tree and c["search"] == search and c["eps"] > 0)
    receipt = dict(status="PASS", jar_sha256=args.sha256, checked_versions=["2.6.2", "2.6.3"],
                   data_type="Designed finite Euclidean spatial coordinates",
                   cases=results, case_count=len(cases), total_ranks=sum(c["ranks"] for c in results.values()),
                   missing_ranks=sum(c["missing_ranks"] for c in results.values()),
                   ranks_above_exact_distance=changed,
                   max_original_distance_error=max(c["max_original_distance_error"] for c in results.values()),
                   max_exhaustive_metric_error=max(c["max_exhaustive_metric_error"] for c in results.values()),
                   input_sha256={p.name:digest(p) for p in sorted((root/"inputs").glob("*.tsv"))})
    (root/"NATIVE-QUALIFICATION.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(len(cases), receipt["total_ranks"], changed, receipt["max_original_distance_error"])


if __name__ == "__main__":
    main()
