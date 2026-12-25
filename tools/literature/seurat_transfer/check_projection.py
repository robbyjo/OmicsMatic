# SPDX-License-Identifier: GPL-3.0-or-later
"""Check Java projection, exhaustive transfer and saved Annoy replay with project.R (Python 3.10+)."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess


def read(folder, name):
    with (folder / (name + ".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.reader(f, delimiter="\t"))


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def diff(x, y):
    errors = [abs(float(a)-float(b)) for a, b in zip(x, y, strict=True)]
    check(all(map(math.isfinite, errors)), "Nonfinite difference")
    return max(errors)


def projection(dest, original, panel, c):
    basis = read(dest, "loadings")[1:]
    check([r[0] for r in basis] == [r[0] for r in read(panel, "features")[1:]], "Feature order")
    signs = [1 if c["pca"] == "saved" or sum(float(r[j+1])*v[j] for r, v in
             zip(basis, c["loadings"], strict=True)) >= 0 else -1 for j in range(len(c["dims"]))]

    def compare(a, b):
        return max(diff([s*float(x) for s, x in zip(signs, row[1:], strict=True)], ref)
                   for row, ref in zip(a, b, strict=True))

    d = {"loadings": compare(basis, c["loadings"])}
    for name in ("reference", "query"):
        rows = read(dest, name+"-pcs")[1:]
        ref = read(original, name)[1:]
        check([r[0] for r in rows] == [r[0] for r in ref], name+" order")
        d[name] = compare(rows, [r[1:] for r in ref])
    check(max(d.values()) < 1e-7, f"PCA discrepancies {d}")
    return d


def transfer(dest, original, c, replay):
    ref = c["original" if replay else "full"]
    anchors = read(dest, "anchors")[1:]
    expected = read(original, "anchors")[1:]
    check(len(anchors) == c["anchors"] and [r[:2] for r in anchors] == [r[:2] for r in expected],
          "Ordered anchors")
    d = {"anchors": diff([r[2] for r in anchors], [r[2] for r in expected])}
    cells = [r[0] for r in read(original, "query")[1:]]
    ranks = read(dest, "neighbors")[1:]
    check(len(ranks) == len(cells)*c["kw"] and len(cells) == c["query"], "Rank count")
    distances = []
    for p, (row, old) in enumerate(zip(ranks, read(original, "neighbors")[1:], strict=True)):
        i, j = divmod(p, c["kw"])
        ids = old[:3] if replay else [cells[i], str(j+1), ref["neighbors"][i][j]]
        check(row[:3] == ids, f"Neighbor {p} {row[:3]} vs {ids}")
        distances.append(old[3] if replay else ref["distances"][i][j])
    d["distances"] = diff([r[3] for r in ranks], distances)
    sparse = read(dest, "weights")[1:]
    w = {(cell, int(k)): float(v) for cell, k, v in sparse}
    check(len(w) == len(sparse), "Repeated weight")
    d["weights"] = max(diff([w.pop((cell, k), 0) for cell in cells], row)
                       for k, row in enumerate(ref["weights"], 1))
    check(not w and len(ref["weights"]) == len(anchors), "Weight dimensions")
    scores = read(dest, "scores")[1:]
    check([r[:2] for r in scores] == [[cell, label] for cell in cells for label in c["classes"]],
          "Score names")
    d["scores"] = diff([r[2] for r in scores], [x for row in ref["scores"] for x in row])
    v = read(dest, "values")
    check(v[0][1:] == c["values"] and [r[0] for r in v[1:]] == cells, "Transferred value IDs")
    d["values"] = max(diff(a[1:], b) for a, b in zip(v[1:], ref["values"], strict=True))
    pred = read(dest, "predictions")[1:]
    maxima = [max(row) for row in ref["scores"]]
    labels = ref["pred"] if replay else [c["classes"][r.index(max(r))] for r in ref["scores"]]
    check([r[:2] for r in pred] == [[cell, label] for cell, label in zip(cells, labels, strict=True)],
          "Predicted labels")
    d["maximum"] = diff([r[2] for r in pred], maxima)
    d["missing"] = diff([r[3] for r in pred], ref["missing"])
    passed = [(x > c["cut"] if c["cmp"] == "gt" else x >= c["cut"]) for x in maxima]
    check(read(dest, "decisions")[1:] == [[cell, str(p).lower()] for cell, p in zip(cells, passed)],
          "Threshold decisions")
    check(max(d.values()) < (1e-10 if replay else 2e-5), f"Transfer discrepancies {d}")
    return dict(max_abs=d, passed=sum(passed), sparse_entries=len(sparse)), labels, passed


def run(args, file):
    c = json.loads(file.read_text(encoding="utf-8"))
    tag = c["tag"]
    x, y = file.parent, args.controls / (tag + "-input")
    common = {"labels": y/"labels.tsv", "values": y/"values.tsv", "k-weight": c["kw"],
              "sd-weight": c["sd"], "minimum-score": c["cut"], "comparison": c["cmp"]}
    options = dict(common, reference=x/"reference.tsv", query=x/"query.tsv", features=x/"features.tsv",
                   pca=c["pca"], components=",".join(map(str, c["dims"])),
                   projection="log" if c["method"] == "log" else "sct",
                   l2=str(c["l2"]).lower(), **{"k-anchor": c["ka"], "k-score": c["ks"]})
    if c["method"] == "model":
        options.update({"sct-model": x/"model.tsv", "depths": x/"depths.tsv"})
    if c["pca"] == "saved":
        options.update({"loadings": x/"loadings.tsv", "reference-pcs": x/"reference-pcs.tsv"})

    def invoke(key, flags, code=0):
        dest = args.out / key
        command = [args.java, "-jar", args.jar, "seurat-groups", "transfer", "--no-config", "--no-log",
                   "--out", dest, *[a for k, v in flags.items() for a in ("--" + k, str(v))]]
        process = subprocess.run(command, capture_output=True, text=True, errors="replace")
        check(process.returncode == code, f"{key} exit {process.returncode}: {process.stderr} {process.stdout}")
        if code:
            check(not list(dest.rglob("*.tsv")), key + " unexpected result files")
        return dest

    dest = invoke(tag, options)
    result = {k: v for k, v in c.items() if k not in ("loadings", "original", "full", "values", "classes")}
    result["pca_max_abs"] = projection(dest, y, x, c)
    result["exact"], predictions, passed = transfer(dest, y, c, False)
    saved = invoke(tag + "-replay", dict(common, anchors=y/"anchors.tsv", neighbors=y/"neighbors.tsv",
                                         query=y/"query.tsv"))
    result["replay"], labels, decisions = transfer(saved, y, c, True)
    result["exact_vs_annoy"] = dict(
        different_ranks=sum(a[2] != b[2] for a, b in zip(read(dest, "neighbors")[1:],
                                                         read(y, "neighbors")[1:], strict=True)),
        different_predictions=sum(a != b for a, b in zip(predictions, labels, strict=True)),
        different_decisions=sum(a != b for a, b in zip(passed, decisions, strict=True)),
        max_score_difference=max(diff(a, b) for a, b in zip(c["full"]["scores"], c["original"]["scores"],
                                                            strict=True)))
    if tag == "recompute":
        invoke("no-model", {**options, "sct-model": x/"absent.tsv"}, 3)
        invoke("bad-components", dict(options, components="1,1"), 2)
        for name, new in (("query", "0.5"), ("depths", "0")):
            contents = read(x, name)
            contents[1][1] = new
            path = args.out / ("bad-" + name + ".tsv")
            with path.open("x", encoding="utf-8", newline="") as stream:
                csv.writer(stream, delimiter="\t").writerows(contents)
            invoke("bad-" + name, {**options, name: path}, 2)
    if tag == "log-saved":
        invoke("bad-basis", {**options, "reference-pcs": y/"reference.tsv"}, 2)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for name in ("jar", "controls", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir()
    records = {}
    for file in sorted(args.controls.glob("*/control.json")):
        print(file.parent.name, flush=True)
        records[file.parent.name] = run(args, file)
    check(set(records) == {"pbmc", "log", "log-saved", "split", "split-second", "sct-exact",
                           "sct-saved", "recompute", "recompute-exact"}, "Incomplete controls")
    (args.out/"comparisons.json").write_text(json.dumps(records, indent=2)+"\n", encoding="utf-8")
