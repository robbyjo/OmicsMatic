"""Compare the native CLI with the repository's frozen independent Rphenograph control bank."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import zipfile


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_tsv(data):
    return list(csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t", quoting=csv.QUOTE_NONE))


def current_controls(args):
    source = args.current_controls
    matrix = source / "ties.tsv"
    report = {"matrix_sha256": digest(matrix.read_bytes()), "cases": {}}
    for case, k, seed in [("ties", 2, 17), ("compact", 6, 99)]:
        original = source / case
        stats = {r["metric"]: r["value"] for r in read_tsv((original / "summary.tsv").read_bytes())}
        if (stats["Rphenograph"], stats["igraph"], stats["RANN"]) != ("0.99.1", "2.3.1", "2.6.2"):
            raise ValueError(f"Unexpected original versions for {case}")
        dst = args.out / ("igraph231-" + case)
        proc = subprocess.run([args.java, "-jar", str(args.jar), "rphenograph", "cluster", "--input", str(matrix),
                               "--out", str(dst), "--k", str(k), "--seed", str(seed), "--threads", "3",
                               "--no-log", "--no-config"], text=True, capture_output=True)
        if proc.returncode:
            raise ValueError(f"Current native {case} failed: {proc.stderr}")
        expected = read_tsv((original / "membership.tsv").read_bytes())
        if read_tsv((dst / "membership.tsv").read_bytes()) != expected:
            raise ValueError(f"R igraph 2.3.1 membership differs for {case}")
        result = json.loads((dst / "summary.json").read_bytes())
        error = abs(result["modularity"] - float(stats["modularity"]))
        if error > 1e-12 or result["igraph_version"] != "2.3.1":
            raise ValueError(f"R igraph 2.3.1 modularity or source profile differs for {case}")
        record = dict(k=k, seed=seed, memberships=len(expected), omitted_cells=int(stats["omitted_cells"]),
                      original_modularity=float(stats["modularity"]), java_modularity=result["modularity"],
                      modularity_absolute_error=error, original_membership_sha256=digest((original / "membership.tsv").read_bytes()))
        if case == "ties":
            a = read_tsv((original / "neighbors.tsv").read_bytes())
            b = read_tsv((dst / "neighbors.tsv").read_bytes())
            if a != b:
                raise ValueError("Retained neighbor IDs or ranks differ in the igraph 2.3.1 tie control")
            edges = read_tsv((original / "edges.tsv").read_bytes())
            observed = read_tsv((dst / "edges.tsv").read_bytes())
            if len(edges) != len(observed):
                raise ValueError("Edge counts differ in the igraph 2.3.1 tie control")
            for x, y in zip(edges, observed):
                if (x["from"], x["to"]) != (y["from"], y["to"]) or abs(float(x["weight"]) - float(y["weight"])) > 1e-14:
                    raise ValueError("Ordered edge or weight differs in the igraph 2.3.1 tie control")
            record.update(ordered_edges=len(edges), retained_neighbor_ranks=len(a))
        report["cases"][case] = record
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--bank", type=Path, default=Path("docs/literature/rphenograph099-workflow-development/controls.zip"))
    parser.add_argument("--current-controls", type=Path, help="Output directory of rphenograph_original_validate.py (R igraph 2.3.1)")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    report = {"jar_sha256": digest(args.jar.read_bytes()), "bank_sha256": digest(args.bank.read_bytes()), "cases": {}}
    with zipfile.ZipFile(args.bank) as archive:
        inventory = json.loads(archive.read("LAYOUT.json"))["files"]

        def source(case, name):
            ref = inventory[f"bank/{case}/{name}"]
            data = archive.read("objects/" + ref["sha256"])
            if digest(data) != ref["sha256"] or len(data) != ref["bytes"]:
                raise ValueError(f"Original control changed: {case}/{name}")
            return data

        for name in ["duplicate", "iris", "protein40", "square"]:
            original = json.loads(source(name, "worker-result.json"))
            ids = original["cell_ids"]
            k = original["k"]
            matrix = args.out / (name + ".tsv")
            matrix.write_bytes(source(name, "inputs/matrix.tsv"))
            dst = args.out / name
            proc = subprocess.run([args.java, "-jar", str(args.jar), "rphenograph", "cluster", "--input", str(matrix),
                                   "--out", str(dst), "--k", str(k), "--seed", str(original["seed"]), "--igraph-version", "2.0.3", "--no-log", "--no-config"],
                                  text=True, capture_output=True)
            if name == "square":
                if original["reportable_clustering"] or proc.returncode != 2 or (dst / "membership.tsv").exists():
                    raise ValueError("The empty square graph was admitted")
                report["cases"][name] = {"input_cells": len(ids), "k": k, "exit": proc.returncode, "original_reportable": False}
                continue
            if proc.returncode:
                raise ValueError(f"{name} exited {proc.returncode}: {proc.stderr}")
            target_neighbors = read_tsv((dst / "neighbors.tsv").read_bytes())
            reference = read_tsv(source(name, "neighbors-full.tsv"))
            if len(target_neighbors) != len(reference) * k:
                raise ValueError("Neighbor output length differs")
            for i, row in enumerate(reference):
                for j in range(k):
                    actual = target_neighbors[k*i+j]
                    wanted = ids[int(row[f"neighbor_{j+2}"])-1]
                    if (actual["cell"], actual["rank"], actual["neighbor"]) != (row["cell_id"], str(j+1), wanted):
                        raise ValueError(f"Neighbor rank differs at {name} row {i+1}, rank {j+1}")
            vertices = read_tsv(source(name, "graph-vertices.tsv"))
            lookup = {r["vertex_name"]: r["cell_id"] for r in vertices}
            edges = read_tsv((dst / "edges.tsv").read_bytes())
            expected_edges = read_tsv(source(name, "graph-edges.tsv"))
            if len(edges) != len(expected_edges):
                raise ValueError("Edge count differs")
            weight_error = 0.0
            for got, expected in zip(edges, expected_edges):
                if (got["from"], got["to"]) != (lookup[expected["from"]], lookup[expected["to"]]):
                    raise ValueError(f"Ordered graph edge differs in {name}")
                weight_error = max(weight_error, abs(float(got["weight"]) - float(expected["weight"])))
            membership = read_tsv((dst / "membership.tsv").read_bytes())
            expected = [(row["cell_id"], row["membership"]) for row in read_tsv(source(name, "cell-assignments.tsv"))]
            if [(row["cell"], row["cluster"]) for row in membership] != expected:
                raise ValueError(f"Seeded membership differs in {name}")
            summary = json.loads((dst / "summary.json").read_bytes())
            q_error = abs(summary["modularity"] - float(original["modularity"]))
            if weight_error > 2e-16 or q_error > 1e-12:
                raise ValueError(f"Graph weight or modularity difference in {name}")
            threaded = args.out / (name + "-threads")
            proc = subprocess.run([args.java, "-jar", str(args.jar), "rphenograph", "cluster", "--input", str(matrix),
                                   "--out", str(threaded), "--k", str(k), "--seed", str(original["seed"]), "--igraph-version", "2.0.3", "--threads", "3",
                                   "--no-log", "--no-config"], text=True, capture_output=True)
            if proc.returncode:
                raise ValueError(f"{name} threaded run failed: {proc.stderr}")
            for filename in ["edges.tsv", "neighbors.tsv", "membership.tsv"]:
                if (threaded / filename).read_bytes() != (dst / filename).read_bytes():
                    raise ValueError(f"Parallel query output differs: {name}/{filename}")
            parallel = json.loads((threaded / "summary.json").read_bytes())
            if parallel["modularity"] != summary["modularity"] or parallel["requested_threads"] != 3:
                raise ValueError(f"Threaded modularity or requested pool size differs in {name}")
            report["cases"][name] = dict(input_cells=len(ids), k=k, seed=original["seed"], verified_ranks=len(target_neighbors),
                                         parallel_tables_byte_identical=True, effective_parallel_workers=parallel["neighbor_threads"],
                                         ordered_edges=len(edges), identical_memberships=len(membership),
                                         clusters=summary["clusters"], maximum_weight_error=weight_error,
                                         original_modularity=float(original["modularity"]), java_modularity=summary["modularity"],
                                         modularity_absolute_error=q_error)
    if args.current_controls:
        report["igraph_231"] = current_controls(args)
    (args.out / "control-comparison.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
