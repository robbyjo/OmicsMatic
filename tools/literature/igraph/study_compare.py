"""Verify the native CLI against the original igraph and the independent published figure."""

import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import subprocess

NUMERIC = {"weight", "importance", "logfoldchanges", "pvals_adj"}


def compare_table(original, native, filename):
    with (original / filename).open(encoding="utf-8", newline="") as a, \
            (native / filename).open(encoding="utf-8", newline="") as b:
        left, right = (csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE) for f in (a, b))
        header = next(left)
        if header != next(right):
            raise ValueError(f"{filename}: original and native column names differ")
        count = 0
        maximum_ulps = 0
        for count, (ra, rb) in enumerate(itertools.zip_longest(left, right), 1):
            if ra is None or rb is None or len(ra) != len(header) or len(rb) != len(header):
                raise ValueError(f"{filename}: row or column count differs")
            for col, x, y in zip(header, ra, rb):
                if x == y:
                    continue
                if col not in NUMERIC or r"\N" in (x, y):
                    raise ValueError(f"{filename}: value, order or missingness differs at row {count}, column {col}")
                px, py = float(x), float(y)
                if not math.isfinite(px) or not math.isfinite(py):
                    raise ValueError(f"{filename}: unexpected nonfinite attribute")
                distance = abs(px - py) / max(math.ulp(px), math.ulp(py))
                maximum_ulps = max(maximum_ulps, distance)
                if distance > 1:
                    raise ValueError(f"{filename}: numeric attribute differs by more than one ulp at row {count}, column {col}")
    return {"ordered_rows": count, "columns": header, "maximum_numeric_difference_in_ulps": maximum_ulps}


def core(directory):
    with (directory / "vertices.tsv").open(encoding="utf-8") as f:
        genes = {r["name"] for r in csv.DictReader(f, delimiter="\t") if r["type"] == "FALSE"}
    with (directory / "degree.tsv").open(encoding="utf-8") as f:
        return {r["name"] for r in csv.DictReader(f, delimiter="\t") if r["name"] in genes and int(r["all"]) > 18}


def compare(jar, prepared, original, new, launch):
    new.mkdir()
    with (prepared / "published-red-labels.tsv").open(encoding="utf-8") as f:
        figure = {row["name"] for row in csv.DictReader(f, delimiter="\t")}
    comparisons = {}
    cases = [("inclusive", original / "brain" / "inclusive"),
             ("strict", original / "brain" / "strict"),
             ("directed", original / "liver" / "directed")]
    for case, rdir in cases:
        target = new / case
        if case == "directed":
            args = ["edges", "--edges", prepared / "liver-edges.tsv", "--vertices", prepared / "liver-vertices.tsv",
                    "--directed", "true"]
        else:
            args = ["incidence", "--matrix", prepared / "brain-matrix.tsv", "--mode", "weighted",
                    "--min-weight", "1.3", "--threshold", case, "--directed", "false"]
        subprocess.run([launch, "-jar", jar, "igraph", *args, "--out", target], check=True)
        counts = {name: compare_table(rdir, target, name) for name in ("edges.tsv", "vertices.tsv", "degree.tsv")}
        if case != "directed":
            if core(rdir) != figure or core(target) != figure:
                raise ValueError(f"Core gene membership differs from the independent figure for {case}.")
            counts["core_membership_equals_figure_for_both"] = True
        comparisons[case] = counts
    with jar.open("rb") as binary:
        digest = hashlib.file_digest(binary, "sha256").hexdigest()
    result = {"jar_sha256": digest, "comparisons": comparisons}
    (new / "comparison.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    return result


def public_qualification(result, original, destination):
    """Export software checks, runtime versions and public input dimensions only."""
    reports = {}
    for paper, subdir, version, cases in (("P055", "brain", "1.2.7", ["inclusive", "strict"]),
                                        ("P100", "liver", "2.0.3", ["directed"])):
        session = (original / subdir / "R-session.txt").read_text()
        if f"igraph_{version}" not in session.split():
            raise ValueError(f"The original R session does not identify igraph {version}.")
        checked = {}
        for case in cases:
            tables = result["comparisons"][case]
            checked[case] = {"ordered_edges_and_attributes": "passed", "ordered_vertices_and_attributes": "passed",
                             "all_vertex_degrees": "passed", "missing_value_positions": "passed",
                             "maximum_numeric_difference_in_ulps": max(tables[name]["maximum_numeric_difference_in_ulps"]
                                                                       for name in ("edges.tsv", "vertices.tsv", "degree.tsv"))}
            if paper == "P055":
                checked[case]["published_red_label_membership"] = tables["core_membership_equals_figure_for_both"]
        reports[paper] = dict(igraph=version, r=session.splitlines()[0], cases=checked)
    reports["P055"]["scope"] = ("Published 24 regional excitatory/inhibitory columns and printed correlation precision; "
                                "unrounded decisions for 0.300 are unavailable.")
    reports["P100"]["scope"] = ("Directed Figure 4d worksheet and its supplied edge/vertex attributes. "
                                "Original full-adjacency top-50 selection and layout coordinates are unverified.")
    with destination.open("x", encoding="utf-8") as f:
        json.dump({"native_jar_sha256": result["jar_sha256"], "status": "passed", "studies": reports,
                   "tolerance": "At most one binary64 ulp for finite numeric attributes. Exact text, missingness, order and degrees."},
                  f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jar", type=Path)
    parser.add_argument("prepared", type=Path)
    parser.add_argument("original_graphs", type=Path)
    parser.add_argument("new_directory", type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--public-qualification", type=Path)
    opts = parser.parse_args()
    record = compare(opts.jar, opts.prepared, opts.original_graphs, opts.new_directory, opts.java)
    if opts.public_qualification:
        public_qualification(record, opts.original_graphs, opts.public_qualification)
    print("Verified the three graph comparisons and independently checked the published core membership.")
