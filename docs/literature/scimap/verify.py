"""Original scimap interaction calculation on a paired permutation schedule."""
import argparse
import csv
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import subprocess
from unittest.mock import patch

import h5py
import joblib
import numpy as np
import pandas as pd
import scipy
import sklearn
from sklearn.neighbors import BallTree

SOURCE = "f832e71102f0fa5c5988ce873f71eaea9f785056953fdd37d4ef6b24f5e09808"
EXAMPLE = "f52045b8be8301c65df9b47a599cebebfced8fabc15d62c241f4c19f03341fd6"


def sha(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


class Sample:
    def __init__(self, obs):
        self.obs = obs
        self.uns = {}

    def __getitem__(self, rows):
        return Sample(self.obs.loc[rows])


class Shuffle:
    """Replay java.util.Random(42) from a canonical list of receiver labels."""
    def __init__(self):
        self.state = 42 ^ 0x5deece66d
        self.calls = 0

    def randbelow(self, bound):
        while True:
            self.state = (self.state*0x5deece66d + 11) & ((1 << 48)-1)
            v = self.state >> 17
            if bound & (bound-1) == 0:
                return (bound*v) >> 31
            if v - v % bound + bound - 1 < 1 << 31:
                return v % bound

    def __call__(self, series):
        self.calls += 1
        assert series.name == "neighbour_phenotype"
        values = sorted(series)
        for i in range(len(values)-1, 0, -1):
            j = self.randbelow(i+1)
            values[i], values[j] = values[j], values[i]
        return np.asarray(values, dtype=object)


def check(args, upstream, obs, repeats, key):
    frame = obs.sort_values(["image", "phenotype"], kind="stable").reset_index(drop=True)
    frame["cell"] = frame.index
    f = args.work / (key + ".tsv")
    frame.to_csv(f, sep="\t", index=False)
    out = args.work / key
    subprocess.run([args.java, "-jar", args.jar, "scimap", "interactions", "--cells", f,
                    "--permutations", str(repeats), "--out", out, "--no-config", "--no-log"], check=True)
    a, shuffle = Sample(frame), Shuffle()
    with joblib.parallel_config(backend="sequential"), patch.object(np.random, "permutation", shuffle):
        upstream(a, x_coordinate="x", y_coordinate="y", imageid="image",
                 method="radius", radius=30, permutation=repeats, verbose=False)
    ref = a.uns["spatial_interaction"].set_index(["phenotype", "neighbour_phenotype"])
    assert shuffle.calls == frame.image.nunique()*repeats
    expected, ordered = {}, {}
    for image, part in frame.groupby("image"):
        xy = part[["x", "y"]].values
        adj = BallTree(xy).query_radius(xy, 30)
        labels = part.phenotype.to_numpy()
        for i, edges in enumerate(adj):
            for j in edges:
                if i != j:
                    pair = (image, labels[i], labels[j])
                    ordered[pair] = ordered.get(pair, 0)+1
        for pair, row in ref.iterrows():
            if math.isfinite(row[image]):
                expected[(image, *pair)] = (row[image], row["pvalue_"+image])
    errors = []
    with (out / "interactions.tsv").open(encoding="utf8", newline="") as s:
        for row in csv.DictReader(s, delimiter="\t"):
            pair = tuple(row[k] for k in ("image", "phenotype", "neighbour_phenotype"))
            assert int(row["observed"]) == ordered.get(pair, 0)
            score, p = expected.pop(pair)
            errors.append((abs(score-float(row["count"])), abs(p-float(row["pvalue"]))))
    assert not expected and errors and np.max(errors) < 1e-10, np.max(errors, axis=0)
    return dict(cells=len(obs), images=int(obs.image.nunique()), pairs=len(errors),
                directed_edges=sum(ordered.values()), repeats=repeats,
                max_count_error=float(np.max(errors, axis=0)[0]),
                max_p_error=float(np.max(errors, axis=0)[1]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("java", "jar", "source", "work", "receipt"):
        parser.add_argument("--"+flag, type=Path, required=True)
    args = parser.parse_args()
    src, data = args.source / "si.py", args.source / "example.h5ad"
    if sha(src) != SOURCE or sha(data) != EXAMPLE:
        raise ValueError("Restore the source and example specified in scimap.md")
    args.work.mkdir()
    spec = importlib.util.spec_from_file_location("scimap_source", src)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    upstream = module.spatial_interaction
    with h5py.File(data) as f:
        d = f["obs"]
        names = d["__categories/phenotype"].asstr()[:]
        obs = pd.DataFrame(dict(x=d["X_position"][:], y=d["Y_position"][:],
                                image="example", phenotype=names[d["phenotype"][:]]))
    cases = pd.DataFrame(dict(x=[0, 30, 0, 90, 0, 0, 8, 9, 25],
                              y=[0, 0, 0, 90, 1, 0, 2, 3, 20], image=list("aaaabbbbb"),
                              phenotype=list("ABBACCDDE")))
    receipt = dict(jar_sha256=sha(args.jar), source_sha256=SOURCE, example_sha256=EXAMPLE,
                   synthetic=check(args, upstream, cases, 1000, "synthetic"),
                   example=check(args, upstream, obs, 50, "example"),
                   versions=[lib.__version__ for lib in (pd, scipy, np, sklearn, joblib, h5py)])
    with args.receipt.open("x", encoding="utf8") as f:
        json.dump(receipt, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    main()
