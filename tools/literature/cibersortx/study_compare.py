"""Run the public-table commands and check every selected source value and descriptive statistic."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import operator
import statistics
import subprocess
from pathlib import Path


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check_reference(root, mode, run, paths):
    source = root / "refs"
    mapping = {r["source"]: r["phenotype"] for r in read(paths / (mode + "-classes.tsv"))}
    meta = {r["Cell"]: r["WGCNAcluster"] for r in read(source / "P046-meta.tsv")}
    with gzip.open(source/"P046-exprMatrix.tsv.gz", "rb") as raw, (run/"reference.tsv").open("rb") as made:
        ids = raw.readline().decode().rstrip("\r\n").split("\t")[1:]
        cols = [i for i, c in enumerate(ids) if meta[c] in mapping]
        get = operator.itemgetter(*cols)
        labels = [mapping[meta[c]] for c in ids if meta[c] in mapping]
        assert made.readline().decode().rstrip("\r\n").split("\t") == ["GeneSymbol", *labels]
        n = 0
        for a, b in itertools.zip_longest(raw, made):
            assert a and b
            left, fields = a.rstrip(b"\r\n").split(b"\t", 1)
            gene, values = b.rstrip(b"\r\n").split(b"\t", 1)
            assert gene == left.rsplit(b"|", 1)[-1]
            assert values == b"\t".join(get(fields.split(b"\t")))
            n += 1
    cells = read(run/"cells.tsv")
    assert [c["cell"] for c in cells] == ids
    assert all(c["phenotype"] == mapping.get(meta[c["cell"]], "") for c in cells)
    return dict(genes=n, selected=len(cols), original_cells=len(ids),
                ordered_source_expression_tokens_exact=n * len(cols), exact_source_cell_label_order=True)


def check_summary(source, mode, run):
    original = source/(mode + ".tsv")
    rows = read(original)
    fields = list(rows[0])[1:]
    group = {r["mixture"]: r["group"] for r in read(source/"groups.tsv")}
    actual = read(run/"group-summary.tsv")
    maximum = 0.
    assert read(run/"fractions.tsv") == rows
    mixtures = read(run/"mixtures.tsv")
    for source_row, check in zip(rows, mixtures, strict=True):
        assert check["mixture"] == source_row["Mixture"] and check["group"] == group[check["mixture"]]
        assert check["status"] == "retained" and check["p_value_status"] == "not_supplied"
        total = sum(float(source_row[f]) for f in fields)
        assert abs(float(check["reported_sum"]) - total) < 1e-12
    for a in actual:
        v = [float(r[a["cell_type"]]) for r in rows if group[r["Mixture"]] == a["group"]]
        assert int(a["mixtures"]) == int(a["n"]) == len(v)
        for key, fn in (("mean", statistics.mean), ("sd", statistics.stdev),
                        ("median", statistics.median), ("min", min), ("max", max)):
            maximum = max(maximum, abs(float(a[key]) - fn(v)))
    assert len(actual) == len(set(group.values())) * len(fields) and maximum < 1e-12
    return dict(mixtures=len(rows), classes=len(fields), fractions_equal=len(rows)*len(fields),
                group_class_rows=len(actual), descriptive_values_checked=5*len(actual),
                maximum_absolute_descriptive_error=maximum, all_mixture_rows_retained=True,
                mixture_fit_p_supplied=False)


CLAIMS = {
    "Plasma-cells": [("1", .011, .032), ("2", .0012, .0073), ("4", .029, .057)],
    "Mast-cells-resting": [("2", .012, .074)],
    "NK-cells-resting": [("2", .016, .095)],
}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "jar", "output"):
        ap.add_argument(name, type=Path)
    a = ap.parse_args()
    out = a.output
    out.mkdir(parents=True, exist_ok=False)
    def execute(operation, directory, options):
        subprocess.run(["java", "-XX:ActiveProcessorCount=2", "-Xmx3g", "-jar", str(a.jar),
                        "cibersortx", operation, *[str(x) for x in options], "--out", str(directory)], check=True)
    work = a.root/"work"
    cortex, immune = work/"cortex-final", work/"immune-with-markers"
    summaries = {}
    for name, location, mode in (("P046", cortex, "relative"), ("P148_absolute", immune, "absolute"),
                                 ("P148_relative", immune, "relative")):
        dst = out/name
        execute("summarize-fractions", dst, ["--fractions", location/(mode+".tsv"),
               "--mode", mode, "--groups", location/"groups.tsv"])
        summaries[name] = check_summary(location, mode, dst)
    ranks = {}
    for label, focal in CLAIMS.items():
        src = immune/label
        alternative = "less" if label == "NK-cells-resting" else "greater"
        # Six pairs for this lineage. The source specifies direction for its five
        # named tests. Other directions are fixed here only for a BH sensitivity check.
        pairs = list(itertools.combinations(["3", "1", "2", "4"], 2))
        path = out/(label + "-contrasts.tsv")
        path.write_text("first\tsecond\talternative\n" + "".join(
            f"Subtype {a}\tSubtype {b}\t{alternative}\n" for a,b in pairs))
        dst = out/label
        execute("summarize-fractions", dst, ["--fractions", src/"relative.tsv", "--groups", src/"groups.tsv",
               "--mode", "relative", "--contrasts", path, "--adjust-by", "cell-type"])
        r = read(dst/"contrasts.tsv")
        results = []
        for second, printed_p, printed_q in focal:
            row, = (z for z in r if z["first"]=="Subtype 3" and z["second"]=="Subtype "+second)
            results.append(dict(first="3", second=second, alternative=alternative,
                                printed_p=printed_p, printed_q=printed_q, native_test=row))
        ranks[label] = results
    selection = {}
    for mode in ("methods", "figure"):
        dst = out/("reference-"+mode)
        execute("prepare-reference", dst, ["--expression", a.root/"refs/P046-exprMatrix.tsv.gz",
                "--labels", a.root/"refs/P046-meta.tsv", "--cell-column", "Cell", "--label-column",
                "WGCNAcluster", "--classes", cortex/(mode+"-classes.tsv"), "--gene-id", "after-pipe"])
        selection[mode] = check_reference(a.root, mode, dst, cortex)
    result = dict(status="PASS", jar_sha256=hashlib.file_digest(a.jar.open("rb"),"sha256").hexdigest(),
                  P046=json.loads((cortex/"aggregate.json").read_text()),
                  P046_bulk=json.loads((work/"bulk-final/aggregate.json").read_text()),
                  P148=json.loads((immune/"aggregate.json").read_text()), submitted_summaries=summaries,
                  reference_comparisons=selection, P148_published_one_sided_comparisons=ranks,
                  original_licensed_execution="SKIP as requested; public input and output only",
                  historical_signature_matrix_available=False)
    (out/"STUDY-COMPARISON.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
