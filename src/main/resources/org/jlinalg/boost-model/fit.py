# SPDX-License-Identifier: GPL-3.0-or-later
"""Isolated worker. Accept only staged tables with synthetic column names."""
import csv
import json
import sys
import platform
from pathlib import Path

try:
    import numpy as np
    import scipy
    import sklearn
    from sklearn.model_selection import train_test_split
    import xgboost as xgb
except (ImportError, OSError, AttributeError, ValueError) as exc:
    print(f"Install compatible XGBoost, scikit-learn, NumPy and SciPy wheels in --python. {exc}", file=sys.stderr)
    sys.exit(3)


def read_labels(codes):
    with open("train.tsv", encoding="ascii") as stream:
        rows = csv.reader(stream, delimiter="\t")
        next(rows)
        return np.array([codes[int(r[1][1:])-1] for r in rows], dtype=np.int64)


def predictors(name, start):
    with open(name, encoding="ascii") as stream:
        rows = csv.reader(stream, delimiter="\t")
        next(rows)
        values = np.asarray([r[start:] for r in rows], dtype=np.float64)
    with np.errstate(over="ignore"):
        rounded = values.astype(np.float32)
    if not np.isfinite(rounded).all() or ((rounded == 0) & (values != 0)).any():
        raise ValueError(f"Rescale predictors outside XGBoost float32 range in {name}")
    return rounded


def probabilities(out, index, model, x, indices, prefix):
    probs = model.predict_proba(x)
    if probs.shape != (len(indices), model.n_classes_):
        raise ValueError("Incorrect probability dimensions")
    for i, row in zip(indices, probs):
        out.writerow([index, prefix + str(i+1), *map(float, row)])


def run():
    if len(sys.argv) > 1:
        _, _, seed, fraction, codes = sys.argv
        y = read_labels(list(map(int, codes.split(","))))
        parts = train_test_split(np.arange(len(y)), random_state=int(seed),
                                 test_size=float(fraction), stratify=y)
        with open("indices.txt", "x", encoding="ascii") as out:
            for rows in parts:
                print(",".join(map(str, rows)), file=out)
        return
    req = json.loads(Path("request.json").read_text(encoding="utf-8"))
    y = read_labels(req["codes"])
    x = predictors("train.tsv", 2)
    ext = predictors("predict.tsv", 1) if Path("predict.tsv").is_file() else None
    settings = dict(n_jobs=1, random_state=req["seed"], importance_type="gain")
    if req["mode"] == "fit":
        settings.update(tree_method="hist")
        if len(req["codes"]) > 2:
            settings.update(objective="multi:softprob")
    else:
        settings.update(reg_alpha=.5, min_child_weight=1, max_depth=5,
                        learning_rate=.05, gamma=.7, eval_metric="logloss")
    versions = (platform.python_version(), xgb.__version__, sklearn.__version__,
                np.__version__, scipy.__version__)
    Path("versions.txt").write_text("\t".join(versions), encoding="ascii")
    with open("scores.txt", "x", encoding="ascii", newline="") as stream:
        out = csv.writer(stream, delimiter="\t", lineterminator="\n")
        for index, job in enumerate(req["jobs"], 1):
            train, test = job["train"], job["test"]
            model = xgb.XGBClassifier(n_estimators=job["trees"], **settings)
            model.fit(x[train], y[train])
            if not np.array_equal(model.classes_, np.arange(len(req["codes"]))):
                raise ValueError("Incomplete class coverage in training split")
            out.writerow([index, len(train), model.get_booster().num_boosted_rounds(),
                          *map(float, model.feature_importances_)])
            if test:
                probabilities(out, index, model, x[test], test, "R")
            if job["external"]:
                probabilities(out, index, model, ext, range(len(ext)), "E")


if __name__ == "__main__":
    run()
