# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify the packaged multi-object RPCA path and exact replay of Seurat's saved search."""
import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
import subprocess


def require(ok, message):
    if not ok:
        raise ValueError(message)


def table(path):
    with path.open(encoding="utf-8", newline="") as inp:
        rows = csv.DictReader(inp, delimiter="\t")
        require(rows.fieldnames and len(rows.fieldnames) == len(set(rows.fieldnames)), f"Bad header in {path}")
        result = list(rows)
    require(result and all(None not in x and None not in x.values() for x in result), f"Bad rows in {path}")
    return result


def matrix(path):
    rows = table(path)
    keys = list(rows[0])
    require(keys[0] == "cell" and len(keys) > 1, f"Expected expression matrix in {path}")
    values = {row["cell"]: [float(row[k]) for k in keys[1:]] for row in rows}
    require(len(rows) == len(values) and all(math.isfinite(x) for v in values.values() for x in v),
            f"Duplicate cell or invalid expression in {path}")
    return keys, values


def diff(a, b):
    require(list(a) == list(b), "Cell order differs")
    return max(abs(x - y) for cell in a for x, y in zip(a[cell], b[cell], strict=True))


def audit(data, dest, mode, sct=False, fixed=0):
    inputs = table(data / "manifest.tsv")
    ids, base, owner = {}, {}, {}
    keys, observed = matrix(dest / "integrated.tsv")
    for i, sample in enumerate(inputs, 1):
        header, values = matrix(data / sample["file"])
        require(header == keys and not owner.keys() & values.keys(), "Mismatch in cell IDs or order of genes")
        ids[-i] = list(values)
        owner.update(dict.fromkeys(values, sample["dataset"]))
        base.update(values)
    require(list(base) == list(observed), "Output changed original cell order")
    tree = table(data / "tree.tsv")
    require(tree == table(dest / "tree.tsv") and len(tree) == len(ids)-1, "Adjusted merge tree differs")
    expected, vanilla = matrix(data / "expected.tsv"), matrix(data / "original.tsv")
    require(keys == expected[0] == vanilla[0], "Gene order differs")
    exact_err = diff(expected[1], observed)
    vanilla_err = diff(vanilla[1], observed)
    require(exact_err < 1e-8 if mode == "discover" else vanilla_err < 1e-12,
            f"Expression mismatch with matched search in {data.name} {mode}: {exact_err}, {vanilla_err}")

    pairs = table(dest / "anchors.tsv")
    scores = []
    counts = Counter()
    for a, b in zip(pairs, table(data / "anchors.tsv"), strict=True):
        require(a["cell1"] == b["cell1"] and a["cell2"] == b["cell2"], "Ordered anchors differ")
        scores.append(abs(float(a["score"]) - float(b["score"])))
        counts[owner[a["cell1"]], owner[a["cell2"]]] += 1
    require(max(scores) <= 1e-12, "Anchor scores differ")
    sizes = Counter(owner.values())
    for pair in table(dest / "pair-counts.tsv"):
        a, b = pair["dataset1"], pair["dataset2"]
        n = counts.pop((a, b), 0)
        require(int(pair["pairs"]) == n and float(pair["similarity"]) == 2*n/min(sizes[a], sizes[b]),
                "Pair similarity differs")
    require(not counts, "Missing pair counts")

    neighbors = table(dest / "neighbors.tsv")
    candidate = table(data / ("exact-neighbors.tsv" if mode == "discover" else "original-neighbors.tsv"))
    changes = 0
    distance_err = 0
    for row, target, original in zip(neighbors, candidate, table(data / "original-neighbors.tsv"), strict=True):
        require(all(row[k] == target[k] for k in ("step", "cell", "rank", "anchor_query")), "Neighbor rank mismatch")
        changes += row["anchor_query"] != original["anchor_query"]
        distance_err = max(distance_err, abs(float(row["distance"]) - float(target["distance"])))
    require(distance_err < (1e-8 if mode == "discover" else 1e-13), "Incorrect neighbor distances")

    # Independently apply each sparse matrix to the most recent expression.
    # This detects mismatched node IDs even if the final cell order is right.
    sparse = defaultdict(list)
    for w in table(dest / "weights.tsv"):
        sparse[int(w["step"]), w["cell"]].append((w["reference_cell"], w["query_cell"], float(w["weight"])))
    weight_rows, normalized = 0, 0.
    allowed = {(a["cell1"], a["cell2"]) for a in pairs}
    allowed |= {(b, a) for a, b in allowed}
    for step, (row, summary) in enumerate(zip(tree, table(dest / "steps.tsv"), strict=True), 1):
        if fixed:
            require(int(row["left"]) == -fixed, "The reference changed")
            ref = ids[-fixed]
        else:
            ref = ids.pop(int(row["left"]))
        query = ids.pop(int(row["right"]))
        require(int(summary["step"]) == step and int(summary["reference_cells"]) == len(ref)
                and int(summary["query_cells"]) == len(query), "Incorrect branch sizes")
        update = {}
        entries = 0
        for cell in query:
            w = sparse.pop((step, cell))
            require(w and all(a in ref and b in query and (a, b) in allowed and 0 < v <= 1 for a, b, v in w),
                    "Invalid oriented pair or weight")
            normalized = max(normalized, abs(sum(v for _, _, v in w) - 1))
            update[cell] = [base[cell][j] - sum(v * (base[b][j] - base[a][j]) for a, b, v in w)
                            for j in range(len(keys) - 1)]
            entries += len(w)
        require(entries == int(summary["positive_weights"]), "Weight count differs")
        base.update(update)
        if not fixed:
            ids[step] = ref + query
        weight_rows += entries
    reconstructed = diff(observed, base)
    require(len(ids) == 1 and not sparse and normalized < 1e-12 and reconstructed < 1e-12,
            "Inconsistent sparse matrix or unconsumed merges")
    extra = {}
    if sct:
        name = "expected-scale.tsv" if mode == "discover" else "original-scale.tsv"
        scale_keys, scaled = matrix(dest / "scale-data.tsv")
        expected_keys, expected_scale = matrix(data / name)
        require(scale_keys == expected_keys == keys, "SCT scale.data feature mismatch")
        means = [math.fsum(col)/len(observed) for col in zip(*observed.values(), strict=True)]
        centered = {k: [min(x-m, 10) for x, m in zip(row, means, strict=True)]
                    for k, row in observed.items()}
        scale_error = diff(expected_scale, scaled)
        require(scale_error < (1e-8 if mode == "discover" else 1e-12)
                and diff(centered, scaled) < 1e-12, f"SCT centering differs by {scale_error}")
        extra = dict(scale_data_error=scale_error, reference_index=fixed)
    else:
        require(not (dest / "scale-data.tsv").exists(), "Unexpected SCT layer")
    return dict(control=data.name, mode=mode, datasets=len(inputs), steps=len(tree), cells=len(observed), **extra,
                genes=len(keys)-1, anchors=len(pairs), neighbors=len(neighbors), positive_weights=weight_rows,
                rank_differences_vs_original=changes, score_error=max(scores), distance_error=distance_err,
                maximum_weight_sum_error=normalized, reconstructed_error=reconstructed,
                max_vs_exact=exact_err, max_vs_original=vanilla_err)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sct", action="store_true")
    parser.add_argument("--java", default="java")
    for k in ("jar", "controls", "out"):
        parser.add_argument("--" + k, type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir()
    report = []
    cases = ("first", "panel", "limited", "second", "pbmc", "balanced") if args.sct else ("pbmc", "balanced", "unequal")
    for tag in cases:
        data = args.controls / tag
        settings, = table(data / "settings.tsv")
        fixed = int(settings.get("fixed", 0))
        for mode in ("discover", "replay"):
            dest = args.out / f"{tag}-{mode}"
            command = [args.java, "-jar", args.jar, "seurat-groups", "integrate-many",
                       "--datasets", data / "manifest.tsv", "--k-weight", settings["kw"],
                       "--sd-weight", settings["sd"], "--out", dest, "--no-log", "--no-config"]
            if args.sct:
                command += ["--normalization", "sct"]
            if fixed:
                command += ["--reference-index", str(fixed)]
            if mode == "discover":
                if args.sct:
                    command += ["--reduction", settings["reduction"]]
                    if settings["reduction"] == "cca":
                        command += ["--k-filter", settings["kfilter"]]
                        if int(settings["kfilter"]):
                            command += ["--max-features", settings["maxfeatures"]]
                command += ["--features", data / "features.tsv", "--dims", settings["dims"],
                            "--k-anchor", settings["ka"], "--k-score", settings["ks"],
                            "--l2", settings["l2"]]
                if not fixed:
                    command += ["--preserve-order", settings["preserve"]]
                if settings["manual"] == "true":
                    command += ["--tree", data / "requested.tsv"]
            else:
                if not fixed:
                    command += ["--tree", data / "tree.tsv", "--preserve-order", "true"]
                command += ["--anchors", data / "anchors.tsv", "--neighbors", data / "original-neighbors.tsv"]
            subprocess.run(command, check=True, timeout=600)
            row = audit(data, dest, mode, args.sct, fixed)
            print(tag, mode, row["max_vs_exact"], row["max_vs_original"], flush=True)
            report.append(row)
    with (args.out / "checks.json").open("x", encoding="utf-8") as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write("\n")


if __name__ == "__main__":
    main()
