# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline, hash-bound checks on P046 scores and independent numerical controls."""

import argparse
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import sklearn
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.svm import SVC

GKM = "https://raw.githubusercontent.com/Dongwon-Lee/lsgkm/d7ef90f7cb326b190619c51a13843da48c99e239/src/"
PRROC = "https://raw.githubusercontent.com/cran/PRROC/cf6b4b4324e50e35b0735852b2690a6715d24070/"
AUTHORS = ("https://raw.githubusercontent.com/enrach21/3D-Epigenome-of-Glial-Cell-Types-in-Developing-Human-Cortex-Scripts/"
           "353b9a93ec420b20c7cf2e2f3949e36759a3af04/Fig4/Model_Test/MG/AUC_Test.R")
BOOK = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13668669.1/41586_2026_10987_MOESM4_ESM.zip#Table8.xlsx"
PINS = {
    "gkmtrain.c": (GKM+"gkmtrain.c", "45794701587d4f759ca976f98e8b2f3c639420f79f7b4706fbb030b69df7f50e"),
    "gkmpredict.c": (GKM+"gkmpredict.c", "a98627bbd12cb2a2c161082903a6a0607583a8df5d4f5f68e04ca1ef46a9792e"),
    "libsvm.h": (GKM+"libsvm.h", "281add7e55abdce96427629165bd81bb952c7a95c2ec2b8829270ecacbcb2ccc"),
    "libsvm.cpp": (GKM+"libsvm.cpp", "21327ab4d9c4a737084b9e16e9a0146ffb4228b6b8668930c44fab3239e6b5cd"),
    "PRROC.R": (PRROC+"R/PRROC.R", "bc215ee12f5ca4ffbe7fcb5a585319d59f85f9a4b53f9fc47bf02251861e2dcf"),
    "DESCRIPTION": (PRROC+"DESCRIPTION", "45ca46fee45721c0a66a66f1d806deb011d5d6b804db1a282de518d349d96f10"),
    "AUC_Test.R": (AUTHORS, "bd2d9fa7a98e9bc947fc9787dd38cd7b7b3c14a1d36dca4382fb29f891fd2bca"),
    "Table8.xlsx": (BOOK, "da9b2650c829b7646cb18732f33ce77ae36b4441661c28b381ed4c5e447c3173"),
}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check_fit(root, run, rng):
    worst = 0.
    counts = []
    for size, width in [(19, 6), (127, 25), (80, 124)]:
        # Share only the normalized numerical matrix with Java.
        x = rng.normal(size=(size, width))
        x /= np.linalg.norm(x, axis=1, keepdims=True)
        k = x @ x.T
        k = (k + k.T) / 2
        np.fill_diagonal(k, 1.)
        order = rng.permutation(size)
        train = order % 4 != 0
        y = np.where(order % 3 == 1, 1, -1)
        ids = [f"i{i}" for i in range(size)]
        path = root / f"{size}.tsv"
        with path.open("x", newline="", encoding="utf8") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(["id", "label", "partition", *ids])
            for i in rng.permutation(size):
                writer.writerow([ids[i], y[i], "train" if train[i] else "test", *k[i]])
        result = run("fit", path, "--refit", "true")
        models = rows(result / "models.tsv")
        support = rows(result / "support.tsv")
        scores = rows(result / "scores.tsv")
        require([v["model"] for v in models] == ["train", "refit"], "Model order")
        for model, mask in zip(models, [train, np.ones(size, dtype=bool)], strict=True):
            selected = np.r_[np.flatnonzero(mask & (y == 1)), np.flatnonzero(mask & (y == -1))]
            # sklearn orients the binary decision toward class 1. Use class 0
            # for positives to match LIBSVM training order, then reverse sign.
            ref = SVC(kernel="precomputed", C=1., shrinking=False, cache_size=100, tol=.001)
            ref.fit(k[np.ix_(selected, selected)], y[selected] < 0)
            subset = [v for v in support if v["model"] == model["model"]]
            expected = selected[ref.support_]
            require([v["id"] for v in subset] == [ids[i] for i in expected], "Support cases")
            require([int(v["label"]) for v in subset] == list(y[expected]), "Support class")
            require(int(model["cases"]) == len(selected) and
                    int(model["support_vectors"]) == len(expected), "Model size")
            coef = np.array([float(v["coefficient"]) for v in subset])
            worst = max(worst, np.max(abs(coef + ref.dual_coef_[0])),
                        abs(float(model["intercept"]) + ref.intercept_[0]),
                        abs(float(model["rho"]) - ref.intercept_[0]))
            if model["model"] == "train":
                test = np.flatnonzero(~train)
                require([r["id"] for r in scores] == [ids[i] for i in test], "Held-out cases")
                decision = -ref.decision_function(k[np.ix_(test, selected)])
                raw = np.array([float(v["raw"]) for v in scores])
                worst = max(worst, np.max(abs(raw - decision)))
                require([float(v["six_digits"]) for v in scores] ==
                        [float(format(d, ".6g")) for d in decision], "Six digit scores")
        counts.append({"cases": size, "held_out": len(scores), "supports": len(support)})
    require(worst < 1e-10, f"Unexpected LIBSVM discrepancy {worst}")
    return {"matrices": counts, "max_error": float(worst)}


REFERENCE = """
args <- commandArgs(TRUE)
source(args[1])
s <- read.delim(args[2])
results <- do.call(rbind, lapply(unique(s$group), function(g) {
    a <- subset(s, group == g)
    p <- a$score[a$label == 1]
    n <- a$score[a$label == -1]
    data.frame(group=g, roc=roc.curve(scores.class0=p,scores.class1=n)$auc,
               pr=pr.curve(scores.class0=p,scores.class1=n,dg.compute=FALSE)$auc.integral)
}))
write.table(results, file=args[3], sep="\\t", quote=FALSE, row.names=FALSE)
"""


def check_curves(root, run, args, rng):
    path, rfile, dest = root/"ties.tsv", root/"compare.R", root/"r.tsv"
    rfile.write_text(REFERENCE, encoding="utf8")
    expected = {}
    with path.open("x", encoding="utf8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["group", "id", "label", "score"])
        for size in [25, 151, 2001]:
            for bins in [2, 13, 100000]:
                group = f"g{size}_{bins}"
                y = (np.arange(size) % 5 == 0)
                scores = rng.integers(-bins, bins, size)
                expected[group] = [roc_auc_score(y, scores), average_precision_score(y, scores)]
                for i, val in enumerate(scores):
                    writer.writerow([group, f"s{i}", 1 if y[i] else -1, val])
    subprocess.run([args.rscript, "--vanilla", rfile, args.source/"PRROC.R", path, dest],
                   check=True, timeout=120)
    r = {v["group"]: v for v in rows(dest)}
    metrics = rows(run("evaluate", path)/"performance.tsv")
    require([v["group"] for v in metrics] == list(expected) == list(r), "Score groups")
    worst = 0.
    for v in metrics:
        g = v["group"]
        worst = max(worst, abs(float(v["roc_auc"])-float(r[g]["roc"])),
                    abs(float(v["pr_integral"])-float(r[g]["pr"])),
                    abs(float(v["roc_auc"])-expected[g][0]),
                    abs(float(v["average_precision"])-expected[g][1]))
    require(worst < 1e-11, f"Unexpected AUC discrepancy {worst}")
    return {"groups": len(metrics), "max_error": float(worst)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "java", "jar", "rscript", "out"):
        parser.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    pins = {}
    for name, (url, checksum) in PINS.items():
        require(sha(args.source/name) == checksum, f"Restore pinned input {name}")
        pins[name] = dict(url=url, sha256=checksum)
    spec = importlib.util.spec_from_file_location("audit", Path(__file__).with_name("study.py"))
    audit = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(audit)
    rng = np.random.default_rng(4602)
    result = {"upstream": pins, "jar_sha256": sha(args.jar), "sklearn": sklearn.__version__,
              "numpy": np.__version__}
    with TemporaryDirectory() as directory:
        d = Path(directory)

        def run(op, path, *flags):
            target = d / ("out-"+path.stem)
            subprocess.run([args.java, "-jar", args.jar, "ls-gkm", op, "--input", path, "--out",
                            target, *flags, "--no-config", "--no-log"], check=True, timeout=120)
            return target

        result["fit"] = check_fit(d, run, rng)
        result["curves"] = check_curves(d, run, args, rng)
        result["study"] = audit.study((args.source/"Table8.xlsx").read_bytes(), d, run)
    require(sha(args.jar) == result["jar_sha256"], "JAR changed")
    with args.out.open("x", encoding="utf8") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
