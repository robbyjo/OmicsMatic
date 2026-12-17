"""Compare packaged ArchMap statistics with the pinned upstream methods on generated arrays."""
import argparse
import ast
import hashlib
import json
import os
import pickle
import platform
import subprocess
import tempfile
from pathlib import Path
from types import SimpleNamespace

for env in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "LOKY_MAX_CPU_COUNT"):
    os.environ[env] = "1"

import numpy as np
import pandas as pd
import scipy
import sklearn
from sklearn.mixture import GaussianMixture
from sklearn.neighbors import KNeighborsTransformer, KNeighborsClassifier
from sklearn.preprocessing import LabelEncoder

BASE = "https://raw.githubusercontent.com/theislab/archmap_data/b65505f95d8dc8249b2d02483bf7c0540fd51017/mapping/"
PINS = {
    BASE+"scarches_api/uncert/uncert_metric.py": "5d662a0f66f1ccb1347155949f580fa16d1e75e76ba76c36a3be2fd0bce534e0",
    BASE+"scarches_api/utils/metrics.py": "ed0a0e78a22b980480a45764ba004a26e72afcad4198ceb947dec3a433ed025d",
    BASE+"classifiers/classifiers.py": "5bdbcc37ce4ccdd1a524dc39c7e52c50c25edccfa0642edc19802c64f8046898",
    "https://raw.githubusercontent.com/theislab/scarches/66deab332e60407ac70f84375ab849b08a5dfab9/scarches/utils/knn.py":
        "e8e13ace74a913179f30e6afc8bb2a722bfe9f52af44aa30e9fe0143513c5d2c",
}
METHODS = {
    "uncert_metric.py": ["mahalanobis", "train_mahalanobis", "train_euclidian",
                         "classification_uncert_mahalanobis", "classification_uncert_euclidean"],
    "metrics.py": ["percentage_unknown"],
    "classifiers.py": ["__train_classifier"],
    "knn.py": ["weighted_knn_trainer", "weighted_knn_transfer"],
}


def sha(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def methods(source):
    scope = dict(np=np, pd=pd, pickle=pickle, GaussianMixture=GaussianMixture, KNeighborsClassifier=KNeighborsClassifier,
                 KNeighborsTransformer=KNeighborsTransformer)
    for url, digest in PINS.items():
        filename = url.split("/")[-1]
        code = (source/filename).read_bytes()
        if hashlib.sha256(code).hexdigest() != digest:
            raise ValueError(f"Restore {filename} from {url} with the pinned SHA-256")
        nodes = [node for node in ast.walk(ast.parse(code))
                 if isinstance(node, ast.FunctionDef) and node.name in METHODS[filename]]
        if len(nodes) != len(METHODS[filename]):
            raise ValueError(filename)
        # Use the named functions only, without importing the service or loading its pickles.
        exec(compile(ast.Module(nodes, type_ignores=[]), filename, "exec"), scope)
    scope["sca"] = SimpleNamespace(utils=SimpleNamespace(**scope))
    return SimpleNamespace(**scope)


class Cells:
    """Only the AnnData attributes read by the original functions."""

    def __init__(self, rows, prefix):
        self.X = rows
        self.n_obs = len(rows)
        self.obs_names = [prefix + str(i) for i in range(len(rows))]
        self.obs = pd.DataFrame(index=self.obs_names)

    def __len__(self):
        return self.n_obs


def verify(a, root):
    api = methods(a.source)
    rng = np.random.default_rng(7083)
    np.random.seed(7083)
    axes = ["x", "y", "z"]
    labels = np.repeat(["T", "B", "NK", "Mono", "DC"], 30)
    centers = np.array([[0, 0, 0], [2, 0, 0], [0, 1.5, 0], [0, 0, 2], [2, 2, 2]])
    ref = Cells(rng.normal(centers.repeat(30, axis=0), 0.74), "r")
    ref.obs["label"] = labels
    mask = np.arange(len(ref)) % 5 != 0
    q = Cells(rng.normal(centers.repeat(11, axis=0), 0.85), "q")
    data = pd.DataFrame(ref.X, index=ref.obs_names, columns=axes)
    data.insert(0, "train", mask.astype(int))
    data.insert(0, "label", labels)

    def write(frame, name, key="cell"):
        frame.to_csv(root/name, sep="\t", index_label=key, lineterminator="\n", float_format="%.17g")

    write(data, "ref.tsv")
    write(pd.DataFrame(q.X, index=q.obs_names, columns=axes), "query.tsv")
    le = LabelEncoder()
    _, knn = api.__train_classifier(None, ref.X[mask], le.fit_transform(labels[mask]),
                                    xgb=False, classifier_directory=str(root))
    q.obs["pred"] = le.inverse_transform(knn.predict(q.X))
    trainer = api.classification_uncert_euclidean(None, ref, q, q, "X", ["label"], pretrained=False)
    weighted, _, _ = api.weighted_knn_transfer(q, "X", ref.obs, "label", trainer)
    unknown = api.percentage_unknown(q, "label", "pred")
    relative = q.obs["label_uncertainty_euclidean"].values
    flagged = relative > 0.5

    def invoke(name, cmd, expected=0):
        dest = root/name
        proc = subprocess.run([a.java,"-jar",a.jar,"archmap",*cmd,"--out",dest,"--no-config","--no-log"],
                              cwd=root, capture_output=True, text=True, timeout=90)
        if proc.returncode != expected:
            raise RuntimeError(proc.stdout + proc.stderr)
        if expected:
            token = "SKIP3" if expected == 3 else "FAIL2"
            if token not in proc.stderr or token not in (dest/"WARNINGS.md").read_text() or list(dest.glob("*.tsv")):
                raise ValueError("Skipped or failed run should warn and emit no result")
        return dest

    transfer = ["transfer", "--reference", "ref.tsv", "--query", "query.tsv"]
    out = invoke("transfer", transfer)
    result = pd.read_csv(out/"predictions.tsv", sep="\t")
    np.testing.assert_array_equal(result.cell, q.obs_names)
    np.testing.assert_array_equal(result.knn5, q.obs.pred)
    np.testing.assert_array_equal(result.weighted15, weighted.label)
    np.testing.assert_array_equal(result.masked, flagged)
    np.testing.assert_array_equal(result.knn5_filtered, q.obs["pred_filtered_by_uncert>0.5"])
    np.testing.assert_array_equal(result.weighted15_filtered, np.where(flagged, "Unknown", weighted.label))
    np.testing.assert_allclose(result.uncertainty_euclidean, relative, atol=1e-7, rtol=0)
    if not (0 < unknown < 100 and np.any(result.knn5 != result.weighted15)):
        raise ValueError("Fixture failed to distinguish classifier votes and rejection")

    state = np.random.get_state()
    gmm = api.train_mahalanobis(None, ref, "label", False)
    prob = gmm.predict_proba(q.X)
    raw = np.array([np.mean(row * api.mahalanobis(x, gmm.means_)) for row, x in zip(prob, q.X)])
    np.random.set_state(state)
    api.classification_uncert_mahalanobis(None, ref, q, q, ["label"], pretrained=False)
    keys = ["g"+str(i) for i in range(len(gmm.means_))]
    write(pd.DataFrame(gmm.means_, index=keys, columns=axes), "means.tsv", "component")
    frame = pd.DataFrame(prob, index=q.obs_names, columns=keys)
    write(frame.iloc[::-1], "posterior.tsv")
    score = ["mahalanobis", "--query", "query.tsv", "--centroids", "means.tsv", "--posterior", "posterior.tsv"]
    output = invoke("scores", score)
    observed = pd.read_csv(output/"mahalanobis.tsv", sep="\t")
    np.testing.assert_array_equal(observed.cell, q.obs_names)
    np.testing.assert_allclose(observed.raw_mean, raw, atol=1e-10, rtol=0)
    scaled = q.obs["label_uncertainty_mahalanobis"].values
    np.testing.assert_allclose(observed.uncertainty_mahalanobis, scaled, atol=1e-7, rtol=0)
    invoke("absent", transfer[:-1]+["absent.tsv"], 3)
    write(frame.iloc[1:], "posterior.tsv")
    invoke("invalid", score, 2)
    return {
        "jar_sha256": sha(a.jar), "source_sha256": PINS, "verifier_sha256": sha(Path(__file__)),
        "versions": {"python": platform.python_version(), "pandas": pd.__version__, "numpy": np.__version__,
                     "scipy": scipy.__version__, "sklearn": sklearn.__version__},
        "data": "synthetic latent coordinates", "seed": 7083, "reference_cells": len(ref),
        "training_cells": int(mask.sum()), "query_cells": len(q), "components": len(keys),
        "labels_and_order_match": True, "filtered_labels_match": True, "masked_cells": int(flagged.sum()),
        "percent_unknown": float(unknown), "distinct_votes": int(sum(result.knn5 != result.weighted15)),
        "max_abs_error": {
            "euclidean": float(max(abs(result.uncertainty_euclidean - relative))),
            "raw_mean": float(max(abs(observed.raw_mean - raw))),
            "mahalanobis": float(max(abs(observed.uncertainty_mahalanobis - scaled))),
        },
        "missing_query_exit": 3, "missing_posterior_row_exit": 2,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--java", required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.jar = args.jar.resolve(strict=True)
    with tempfile.TemporaryDirectory() as tmp:
        stats = verify(args, Path(tmp))
    args.out.write_text(json.dumps(stats, sort_keys=True, indent=2, allow_nan=False)+"\n", encoding="utf-8", newline="\n")
