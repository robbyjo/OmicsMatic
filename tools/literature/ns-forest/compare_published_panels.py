"""Re-evaluate the published P096 panels on reconstructed study cohorts using the packaged CLI and Script 15."""
import argparse
import csv
import gzip
import hashlib
import importlib.util
import io
import json
import math
import subprocess
from collections import Counter
from pathlib import Path
from unittest.mock import patch

import anndata
import numpy as np
import pandas as pd


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            digest.update(block)
    return digest.hexdigest()


def expression(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        header = next(csv.reader(stream, delimiter="\t"))
    assert header[:2] == ["cell_id", "cluster"] and len(header) == len(set(header))
    frame = pd.read_csv(path, sep="\t", keep_default_na=False,
                        dtype={"cell_id":str, "cluster":str}, float_precision="round_trip")
    assert frame.cell_id.is_unique and frame.cluster.ne("").all() and frame.cell_id.ne("").all()
    frame = frame.set_index("cell_id")
    labels = frame.pop("cluster")
    genes = frame.astype(float)
    assert np.isfinite(genes.to_numpy()).all()
    return anndata.AnnData(genes), labels


def evaluate_original(source, adata, truth, cluster, genes):
    # The source enumerates combinations by ascending length. Its final call scores the complete supplied panel.
    # Collect its actual metric returns without retaining vectors or changing the values seen by the caller.
    last = {}
    calls = Counter()

    def observe(name):
        implementation = getattr(source, name)

        def observed(*args, **kwargs):
            value = implementation(*args, **kwargs)
            last[name] = value
            calls[name] += 1
            return value
        return observed

    with patch.multiple(source, **{k:observe(k) for k in ("fbeta_score","precision_score","confusion_matrix")}):
        best, _, best_f = source.myDecisionTreeEvaluation(adata, truth, cluster, genes, 0.5)
    assert set(calls.values()) == {2**len(genes)-1}
    tn, fp, fn, tp = map(int, last["confusion_matrix"].ravel())
    return dict(f_score=float(last["fbeta_score"]), PPV=float(last["precision_score"]),
                TN=tn, FP=fp, FN=fn, TP=tp, source_best_panel="&".join(best),
                source_best_fbeta=float(best_f), tested_subsets=calls["fbeta_score"])


def load_panels(path, age):
    panels = {}
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["age"] != age:
                continue
            cl, gene, score = row["subtype"], row["gene"], float(row["published_fbeta"])
            saved_score, genes = panels.setdefault(cl, (score, []))
            assert saved_score == score and gene not in genes and 0 <= score <= 1
            genes.append(gene)
    assert len(panels) == (74 if age == "pediatric" else 75)
    return panels


def join_labels(matrix, labels, age, destination):
    # Preserve the exact source expression strings. A mislabeled or truncated cell roster is an input error.
    with gzip.open(matrix,"rt",encoding="utf-8",newline="") as m, labels.open(encoding="utf-8",newline="") as roster:
        values=csv.reader(m,delimiter="\t")
        annotation=csv.DictReader(roster,delimiter="\t")
        header=next(values)
        assert header[0]=="cell_id" and "cluster" not in header
        with destination.open("xb") as raw, gzip.GzipFile(filename="",fileobj=raw,mode="wb",compresslevel=3,mtime=0) as packed:
            with io.TextIOWrapper(packed,encoding="utf-8",newline="") as out:
                writer=csv.writer(out,delimiter="\t",lineterminator="\n")
                writer.writerow(["cell_id","cluster",*header[1:]])
                cells=0
                for row,meta in zip(values,annotation,strict=True):
                    assert len(row)==len(header) and row[0]==meta["cell_id"] and meta["subtype"]
                    assert meta["age"].casefold() in ({"pediatric","paediatric","juvenile"} if age=="pediatric" else {"adult"})
                    writer.writerow([row[0],meta["subtype"],*row[1:]])
                    cells+=1
                assert cells==28026


def evaluate(args, source, age, matrix):
    panels = load_panels(args.panels, age)
    directory = args.out / age
    directory.mkdir()
    expr = directory / "labeled-expression.tsv.gz"
    labels_path = getattr(args,age+"_labels")
    join_labels(matrix,labels_path,age,expr)
    panel_input = directory / "panel-input.tsv"
    with panel_input.open("w", encoding="utf-8", newline="") as f:
        tsv = csv.writer(f, delimiter="\t", lineterminator="\n")
        tsv.writerow(["cluster","gene"])
        tsv.writerows((cl,g) for cl,(_,genes) in panels.items() for g in genes)
    adata, labels = expression(expr)
    assert set(panels) <= set(labels)
    missing = {g for _,genes in panels.values() for g in genes if g not in adata.var_names}
    if missing:
        raise ValueError(f"{age} expression is missing {len(missing)} published genes: {sorted(missing)}")
    dummies = pd.get_dummies(labels).astype(int)
    target = directory / "native-score"
    subprocess.run([args.java, "-jar", str(args.jar), "nsforest", "score", "--expression", str(expr),
                    "--panels", str(panel_input), "--beta", "0.5", "--out", str(target),
                    "--no-log","--no-config"], check=True)
    with (target / "results.tsv").open(encoding="utf-8",newline="") as stream:
        native_rows = list(csv.DictReader(stream,delimiter="\t"))
    native = {row["clusterName"]:row for row in native_rows}
    assert len(native_rows) == len(native) and native.keys() == panels.keys()
    comparisons = []
    for cl,(published,genes) in panels.items():
        ref = evaluate_original(source, adata, dummies, cl, genes)
        n = native[cl]
        same = (all(ref[k] == int(n[k]) for k in ("TP","FP","FN","TN"))
                and all(math.isclose(ref[k],float(n[k]),abs_tol=1e-12,rel_tol=0) for k in ("PPV","f_score")))
        assert int(n["clusterSize"]) == int(dummies[cl].sum()) and int(n["marker_count"]) == len(genes)
        comparisons.append(dict(age=age, subtype=cl, nuclei=int(n["clusterSize"]), markers="&".join(genes),
            published_fbeta=published, **ref, native_fbeta=float(n["f_score"]),
            native_confusion_and_scores_match=same, fbeta_change=ref["f_score"]-published))
    result=directory / "published-panel-comparison.tsv"
    with result.open("w",encoding="utf-8",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(comparisons[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(comparisons)
    return dict(cells=len(labels), clusters_in_matrix=int(labels.nunique()), scored_panels=len(comparisons),
        marker_pairs=sum(len(x[1]) for x in panels.values()), input_sha256=sha256(expr),
        source_expression_sha256=sha256(matrix), source_cell_labels_sha256=sha256(labels_path),
        all_source_native_equal=all(r["native_confusion_and_scores_match"] for r in comparisons),
        native_source_mismatches=sum(not r["native_confusion_and_scores_match"] for r in comparisons),
        equal_published_fbeta_within_1e_12=sum(abs(r["fbeta_change"])<1e-12 for r in comparisons),
        mean_absolute_published_difference=float(np.mean([abs(r["fbeta_change"]) for r in comparisons])),
        maximum_absolute_published_difference=max(abs(r["fbeta_change"]) for r in comparisons),
        published_fbeta_median=float(np.median([r["published_fbeta"] for r in comparisons])),
        recomputed_fbeta_median=float(np.median([r["f_score"] for r in comparisons])),
        genuine_source_subsets_evaluated=sum(r["tested_subsets"] for r in comparisons),
        comparison_sha256=sha256(result), native_results_sha256=sha256(target/"results.tsv"),
        panel_input_sha256=sha256(panel_input))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","source","panels","pediatric","adult","pediatric-labels","adult-labels","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--java",default="java")
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    module_spec=importlib.util.spec_from_file_location("p096_original_markers",args.source)
    source=importlib.util.module_from_spec(module_spec)
    module_spec.loader.exec_module(source)
    cases={age:evaluate(args,source,age,getattr(args,age)) for age in ("pediatric","adult")}
    report=dict(status="PASS" if all(x["all_source_native_equal"] for x in cases.values()) else "DIFFERENCES",
        jar_sha256=sha256(args.jar), script_15_sha256=sha256(args.source), panels_sha256=sha256(args.panels),
        evaluator_sha256=sha256(Path(__file__)), cases=cases,
        scope="Scores the complete published marker conjunction for each subtype on the reconstructed cohorts. "
              "Inputs are the published panels. Feature discovery is validated separately.")
    (args.out/"PANEL-VALIDATION.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(report))
    return 0 if report["status"]=="PASS" else 2


if __name__=="__main__":
    raise SystemExit(main())
