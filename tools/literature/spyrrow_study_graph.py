"""Audit the candidate spatial graphs against the P167 archived undirected edge keys."""
import argparse
import csv
import gzip
import json
import math
from collections import defaultdict
from pathlib import Path

from scipy.spatial import cKDTree


def read_tsv(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def unique_pair(a, b):
    return tuple(sorted((a, b)))


def describe(graph, observed):
    return {
        "computed": len(graph),
        "shared": len(graph & observed),
        "computed_only": len(graph - observed),
        "paper_only": len(observed - graph),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    metadata = read_tsv(args.inputs / "metadata.tsv.gz")
    records = read_tsv(args.inputs / "published-edges.tsv.gz")
    observed = {unique_pair(r["cell1"], r["cell2"]) for r in records}
    assert len(observed) == len(records)
    cells = {r["cell"] for r in metadata}
    self_pairs = {(cell, cell) for cell in cells}
    unit_rows = defaultdict(list)
    for row in metadata:
        unit_rows[row["unit"]].append(row)
    strict = set()
    inclusive = set()
    boundary = set()
    for rows in unit_rows.values():
        coords = [(float(r["x"]), float(r["y"])) for r in rows]
        for a, b in cKDTree(coords).query_pairs(200.000001):
            distance = math.dist(coords[a], coords[b])
            edge = unique_pair(rows[a]["cell"], rows[b]["cell"])
            if distance < 200:
                strict.add(edge)
            if distance <= 200:
                inclusive.add(edge)
            if distance == 200:
                boundary.add(edge)
    report = {
        "paper_edges": len(observed),
        "paper_self_edges": len(observed & self_pairs),
        "unique_slides_specimens": len(unit_rows),
        "paper_nonself": len(observed - self_pairs),
        "published_boundary_edges": len(observed & boundary),
        "computed_boundary_edges": len(boundary),
        "strict_below_200_without_self": describe(strict, observed),
        "inclusive_200_with_self": describe(inclusive | self_pairs, observed),
        "normalization": "undirected cell IDs; score direction must be swapped when row orientation is reversed",
    }
    args.out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
