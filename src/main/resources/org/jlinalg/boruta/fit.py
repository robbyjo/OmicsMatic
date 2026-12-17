# SPDX-License-Identifier: GPL-3.0-or-later
"""Execute the original BorutaPy on externally planned, balanced rows."""
import csv
import hashlib
import importlib.metadata
import json
import platform
from pathlib import Path
import sys

try:
    import numpy as np
    import sklearn
    import scipy
    from sklearn.ensemble import RandomForestClassifier
    from boruta import BorutaPy, boruta_py
    version = importlib.metadata.version("Boruta")
except (ImportError, OSError, AttributeError, ValueError) as exc:
    print("Install the pinned Boruta, NumPy, SciPy and scikit-learn dependencies in --python.",
          exc, file=sys.stderr)
    sys.exit(3)

source = hashlib.sha256(Path(boruta_py.__file__).read_bytes()).hexdigest()
versions = (platform.python_version(), version, sklearn.__version__,
            np.__version__, scipy.__version__, source)
Path("versions.txt").write_text("\t".join(versions), encoding="ascii")
request = json.loads(Path("plan.json").read_text(encoding="utf-8"))
with open("train.tsv", encoding="ascii") as stream:
    data = csv.reader(stream, delimiter="\t")
    features = next(data)[2:]
    records = list(data)
x = np.asarray([r[2:] for r in records], dtype=np.float64)
y = np.array([int(r[1] == request["positive"]) for r in records], dtype=np.int64)
with np.errstate(over="ignore"):
    rounded = x.astype(np.float32)
if not np.isfinite(rounded).all() or ((rounded == 0) & (x != 0)).any():
    raise ValueError("Rescale predictors outside the random forest's float32 range")
with open("ranks.tsv", "x", encoding="ascii", newline="") as stream:
    out = csv.writer(stream, delimiter="\t", lineterminator="\n")
    out.writerow(["iteration", "feature", "rank", "support", "weak"])
    for iteration, fit in enumerate(request["fits"], 1):
        indices = fit["rows"]
        if y[indices].sum() * 2 != len(indices) or len(set(indices)) != len(indices):
            raise ValueError("Require distinct balanced rows")
        forest = RandomForestClassifier(max_depth=5, class_weight="balanced", n_jobs=1,
                                        random_state=fit["forestSeed"])
        selector = BorutaPy(forest, n_estimators="auto", random_state=fit["selectorSeed"],
                            max_iter=request["maxIter"])
        selector.fit(x[indices], y[indices])
        for name, rank, strong, weak in zip(features, selector.ranking_, selector.support_,
                                            selector.support_weak_, strict=True):
            out.writerow([iteration, name, int(rank), str(strong).lower(), str(weak).lower()])
