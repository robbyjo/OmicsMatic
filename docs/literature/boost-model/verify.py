# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare packaged boost-model against independent fits. Requires both pinned environments."""
import argparse
import csv
import hashlib
import json
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

REPORT = ("https://raw.githubusercontent.com/theislab/archmap_data/"
          "d28e7eaad28d7c52f1cb0bcdb7ba996b175cf05c/mapping/classifiers/models/retina/classifier_")
INPUTS = {
    "p083-classifier_xgb_report.csv": (REPORT+"xgb_report.csv",
        "4ea1cb5eaba82fb8df19ff59ebcd3a7bf2bd7b617fb57836969092ee64c3f42e"),
    "p083-classifier_knn_report.csv": (REPORT+"knn_report.csv",
        "7798f91ad2f5bde926b0f484817d9ff0b176ba8a84ecd094969811870e3a576f"),
    "supp6.xlsx": ("https://pmc-oa-opendata.s3.amazonaws.com/PMC11390475.1/41588_2024_1898_MOESM6_ESM.xlsx",
                   "e389c8f58629639ecab534b0e95a01e93894e6a6c0e4a6b0a5edcfee3df6462e"),
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def invoke(args, d, mode, train, flags=(), expected=0):
    cmd = [args.java, "-jar", args.jar, "boost-model", mode, "--input", train,
           "--out", d, "--no-config", "--no-log", *flags]
    result = subprocess.run(cmd, capture_output=True, timeout=300)
    assert result.returncode == expected, result.stderr.decode(errors="replace")
    status = json.loads((d/"analysis-status.json").read_text())
    assert status["exit_code"] == expected
    if expected:
        assert set(p.name for p in d.iterdir()) == {"analysis-status.json", "WARNINGS.md", "manifest.yaml"}
        assert (b"SKIP3" if expected == 3 else b"FAIL2") in result.stderr
    else:
        assert not (d/"run").exists()


def study(args, tmp):
    import openpyxl
    import statistics
    import math
    evidence, refs = {}, {}
    for name, (url, digest) in INPUTS.items():
        p = args.inputs/name
        assert sha(p) == digest
        refs[name] = dict(url=url, sha256=digest)
        if name.endswith(".csv"):
            d = tmp/name
            invoke(args, d, "report", p)
            assert (d/"WARNINGS.md").is_file()
            summary, = rows(d/"summary.tsv")
            with p.open(encoding="utf-8") as stream:
                data = list(csv.DictReader(stream))
            assert len(data) == 34 and int(summary["classes"]) == 31
            for stat in ("precision", "recall", "f1-score"):
                key = "macro_" + stat.split("-")[0]
                avg = statistics.mean(float(r[stat]) for r in data[:-3])
                assert abs(avg - float(summary[key])) < 1e-12
            evidence[name] = summary
        else:
            book = openpyxl.load_workbook(p, read_only=True, data_only=True)
            for sheet in ("3f_left", "3f_right"):
                values = iter(book[sheet].values)
                head = next(values)
                assert head[0] == "AUC_olink_and_67" and head[-1] == "AUC_diff"
                errors = []
                for combined, code, single, delta in values:
                    assert code and 0 <= float(single) <= 1 and 0 <= float(combined) <= 1
                    errors.append(abs(float(combined)-float(single)-float(delta)))
                assert len(errors) == 1299 and all(math.isfinite(v) for v in errors)
                evidence[sheet] = dict(comparisons=len(errors), max_difference=max(errors),
                                       discrepancies=sum(x > 1e-12 for x in errors))
            book.close()
    return evidence, refs


def exercise(args, tmp, case):
    import numpy as np
    import sklearn
    from sklearn import metrics as m
    from sklearn.model_selection import train_test_split
    import xgboost
    rng = np.random.RandomState(188)
    mode = "fit" if case in ("holdout", "native") else case
    assert (xgboost.__version__, sklearn.__version__) == (
        ("1.7.4", "1.5.2") if mode == "fit" else ("1.7.3", "1.3.0"))
    names = ["a", "b", "z"] if case == "holdout" else ["neg", "pos"]
    k = len(names)
    y = np.array([2, 0, 1]*47 if k == 3 else [1, 0]*41 + ([0]*135 if mode == "balanced" else []))
    x = rng.normal(size=(len(y), 5))
    x[:, 0] += y * .75
    ext = rng.normal(size=(4, 5))
    train, pred, out = tmp/"train.tsv", tmp/"predict.tsv", tmp/"fit"
    with train.open("w") as stream:
        print("id\tresponse\tv\tw\tx\ty\tz", file=stream)
        for i, label in enumerate(y):
            print("s"+str(i), names[label], *x[i], sep="\t", file=stream)
    with pred.open("w") as stream:
        print("id\tz\ty\tx\tw\tv", file=stream)
        for i, r in enumerate(ext):
            print("e"+str(i), *r[::-1], sep="\t", file=stream)
    flags = ["--python", sys.executable]
    if k == 2:
        flags += ["--positive", "pos"]
    if mode != "tune":
        flags += ["--predict", pred]
    if case == "native":
        flags += ["--split", "native"]
    if mode == "balanced":
        flags += ["--ratio", "4"]
    invoke(args, out, mode, train, flags)
    assert [r["response"] for r in rows(out/"labels.tsv")] == names
    assert rows(out/"versions.tsv")[0]["xgboost"] == xgboost.__version__
    plan, probs, gains, report = (defaultdict(list) for _ in range(4))
    for r in rows(out/"split.tsv"):
        plan[r["run"], r["role"]].append(int(r["id"][1:]))
    for r in rows(out/"gain.tsv"):
        gains[r["run"]].append(float(r["gain"]))
    if mode != "tune":
        for r in rows(out/"probabilities.tsv"):
            probs[r["run"], r["id"]].append(float(r["probability"]))
        for r in rows(out/"report.tsv"):
            report[r["run"]].append([float(r[c]) for c in ("precision", "recall", "f1", "support")])
    errors = []
    def compare(actual, expected):
        a, b = np.asarray(actual), np.asarray(expected)
        assert a.shape == b.shape
        np.testing.assert_allclose(a, b, atol=1e-12, rtol=1e-12)
        errors.extend(np.abs(a-b).ravel().tolist())

    refits, feature, results, grid = [], [], {}, {}
    models = rows(out/"models.tsv")
    assert len(models) == {"balanced": 210, "fit": 1, "tune": 4}[mode]
    for model in models:
        run = model["run"]
        rep, fold, mem, trees = map(int, (model[c] for c in ("repeat", "fold", "member", "trees")))
        tr, te = plan[run, "train"], plan[run, "test"]
        assert not set(tr).intersection(te)
        if case == "holdout":
            left, right = train_test_split(np.arange(len(y)), test_size=.2, stratify=y, random_state=42)
            assert tr == list(left) and te == list(right)
        if mode == "balanced" and fold:
            assert np.sum(y[tr]) * 2 == len(tr) and np.sum(y[te]) * 5 == len(te)
        if mode == "fit":
            clf = xgboost.XGBClassifier(tree_method="hist", n_jobs=1, random_state=42)
        else:
            clf = xgboost.XGBClassifier(n_estimators=trees, reg_alpha=.5, min_child_weight=1,
                                        max_depth=5, learning_rate=.05, gamma=.7, eval_metric="logloss",
                                        n_jobs=1, random_state=42)
        clf.fit(x[tr], y[tr])
        compare(gains[run], clf.feature_importances_)
        if mode == "tune":
            assert not te and len(tr) == len(y)
            grid[trees] = m.roc_auc_score(y, clf.predict_proba(x)[:, 1])
            continue
        if not fold or mode == "fit":
            p = clf.predict_proba(ext).astype(float)
            p /= p.sum(axis=1, keepdims=True)
            compare([probs[run, "e"+str(j)] for j in range(len(ext))], p)
            refits.append(p)
        if not fold:
            continue
        feature.append(clf.feature_importances_.astype(float))
        p = clf.predict_proba(x[te]).astype(float)
        p /= p.sum(axis=1, keepdims=True)
        compare([probs[run, "s"+str(j)] for j in te], p)
        pred_y = clf.predict(x[te])
        truth = y[te]
        values = m.classification_report(truth, pred_y, output_dict=True, zero_division=0)
        compare(report[run], [[values[c][key] for key in ("precision", "recall", "f1-score", "support")]
                              for c in list(map(str, range(k)))+["macro avg", "weighted avg"]])
        metrics = dict(accuracy=values["accuracy"], macro_f1=values["macro avg"]["f1-score"],
                       weighted_f1=values["weighted avg"]["f1-score"])
        if k == 2:
            metrics.update(roc_auc=m.roc_auc_score(truth, p[:, 1]),
                           average_precision=m.average_precision_score(truth, p[:, 1]),
                           precision=values["1"]["precision"], recall=values["1"]["recall"],
                           f1=values["1"]["f1-score"], specificity=values["0"]["recall"],
                           balanced_accuracy=m.balanced_accuracy_score(truth, pred_y))
        results["member", rep, fold, mem] = metrics
    if mode == "tune":
        table = rows(out/"tuning.tsv")
        assert [int(r["trees"]) for r in table] == [50, 100, 200, 300]
        for r in table:
            compare(float(r["training_roc_auc"]), grid[int(r["trees"])])
        selected, = [int(r["trees"]) for r in table if r["selected"] == "true"]
        assert selected == min(grid, key=lambda c: (-grid[c], c))
        assert not (out/"metrics.tsv").exists()
    else:
        if mode == "balanced":
            compare(gains["validation_mean"], np.mean(feature, axis=0))
            compare([probs["refit_mean", "e"+str(j)] for j in range(len(ext))], np.mean(refits, axis=0))
            def aggregate(values, f=np.mean):
                return {key: f([r[key] for r in values]) for key in values[0]}
            for i in range(1, 11):
                held = []
                for j in range(1, 6):
                    start = 21*(i-1) + 4*(j-1) + 1
                    block = [str(start+l) for l in range(4)]
                    validation = plan[block[0], "test"]
                    assert all(plan[b, "test"] == validation for b in block)
                    held.extend(validation)
                    negatives = [z for b in block for z in plan[b, "train"] if y[z] == 0]
                    assert len(negatives) == len(set(negatives))
                    results["fold_mean", i, j, 0] = aggregate(
                        [results["member", i, j, l] for l in range(1, 5)])
                assert len(set(held)) == len(held) == 205
                assert sorted(held) == sorted(plan[str(21*i), "train"])
                results["repeat_mean", i, 0, 0] = aggregate(
                    [results["fold_mean", i, j, 0] for j in range(1, 6)])
            results["median", 0, 0, 0] = aggregate([results["repeat_mean", i, 0, 0]
                                                       for i in range(1, 11)], np.median)
        scores = rows(out/"metrics.tsv")
        assert len(scores) == sum(map(len, results.values()))
        for r in scores:
            key = r["scope"], int(r["repeat"]), int(r["fold"]), int(r["member"])
            compare(float(r["value"]), results[key].pop(r["metric"]))
        assert not any(results.values())
    if case == "native":
        invoke(args, tmp/"skip", "fit", train, ["--python", tmp/"absent", "--positive", "pos"], 3)
        invoke(args, tmp/"fail", "balanced", train,
               ["--python", sys.executable, "--ratio", "9", "--positive", "pos"], 2)
    return dict(models=len(models), numeric_values=len(errors), max_error=max(errors),
                versions=rows(out/"versions.tsv")[0])


def main():
    assert __debug__, "Run without -O"
    parser = argparse.ArgumentParser()
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--holdout-python")
    parser.add_argument("--balanced-python")
    parser.add_argument("--inputs", type=Path)
    parser.add_argument("--case", choices=["holdout", "native", "balanced", "tune"])
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as root:
        tmp = Path(root)
        if args.case:
            result = exercise(args, tmp, args.case)
        else:
            if not (args.holdout_python and args.balanced_python and args.inputs):
                parser.error("Supply both Python environments and the three pinned public inputs")
            evidence, refs = study(args, tmp)
            checks = {}
            for case in ["holdout", "native", "balanced", "tune"]:
                python = args.holdout_python if case in ("holdout", "native") else args.balanced_python
                file = tmp/(case+".json")
                subprocess.run([python, "-I", "-B", __file__, "--java", args.java,
                                "--jar", args.jar, "--out", file, "--case", case], check=True)
                checks[case] = json.loads(file.read_text())
            result = dict(jar_sha256=sha(args.jar), checks=checks, inputs=refs, publication=evidence,
                          negative_tests={"unavailable": 3, "invalid": 2})
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
