# SPDX-License-Identifier: GPL-3.0-or-later
"""Refit with original column names and rebuild the union from rank one."""
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path
import numpy as np
from boruta import BorutaPy
from sklearn.ensemble import RandomForestClassifier


def rows(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


train = rows(Path(sys.argv[1]))
dest = Path(sys.argv[2])
features = list(train[0])[2:]
data = {r["id"]: [float(r[f]) for f in features] for r in train}
labels = {r["id"]: int(r["response"] == "yes") for r in train}
members = defaultdict(list)
for r in rows(dest/"memberships.tsv"):
    members[int(r["iteration"])].append(r["id"])
ranks, strong = [], set()
for config in rows(dest/"seeds.tsv"):
    i = int(config["iteration"])
    ids = members[i]
    clf = RandomForestClassifier(class_weight="balanced", n_jobs=1, max_depth=5,
                                 random_state=int(config["forest"]))
    bor = BorutaPy(clf, n_estimators="auto", random_state=int(config["selector"]))
    bor.fit(np.array([data[k] for k in ids]), np.array([labels[k] for k in ids]))
    for j, f in enumerate(features):
        rank = int(bor.ranking_[j])
        if rank == 1:
            strong.add(f)
        ranks.append([str(i), f, str(rank), str(bool(bor.support_[j])).lower(),
                      str(bool(bor.support_weak_[j])).lower()])
Path(sys.argv[3]).write_text(json.dumps(dict(ranks=ranks, union=sorted(strong))), encoding="utf-8")
