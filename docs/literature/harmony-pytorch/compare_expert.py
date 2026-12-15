# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare an optional P093 classifier against its original two-transform CPU pipeline."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
import pandas as pd
from harmony import harmonize
from pynndescent import PyNNDescentTransformer
from sklearn.neighbors import KNeighborsClassifier
from sklearn.pipeline import make_pipeline
from make_fixture import inputs


def compare(args):
    frame, obs = inputs()
    args.out.mkdir(parents=True, exist_ok=False)
    train = np.arange(len(obs)) % 3 != 2
    levels = pd.Index(["beta", "unused", "alpha", "delta"])
    codes = np.array([0, 2, 3])[(np.arange(len(obs))//3+np.arange(len(obs))%2) % 3]
    reference = pd.DataFrame({"cell":obs.index[train],"label":levels.to_numpy()[codes[train]]}).sample(frac=1,random_state=11)
    reference.to_csv(args.out/"reference.tsv",sep="\t",index=False)
    pd.DataFrame({"label":levels}).to_csv(args.out/"levels.tsv",sep="\t",index=False)
    # Fit on cells in the object axis order. Model categories retain their given integer codes.
    z = harmonize(frame.to_numpy(), obs, batch_key="donor", n_jobs=1)
    model = make_pipeline(PyNNDescentTransformer(n_neighbors=15,parallel_batch_queries=True),
                          KNeighborsClassifier(metric="precomputed",weights=args.weights))
    model.fit(z[train], codes[train])
    predicted = levels.to_numpy()[model.predict(z)]
    probability = model.predict_proba(z).max(axis=1)
    target = args.out/"packaged"
    cmd = [args.java,"-jar",str(args.jar),"harmony-pytorch","original","--edition",args.edition,
           "--h5ad",str(args.fixture/"embedding.h5ad"),"--python",sys.executable,"--batch-cols","donor","--n-jobs","1",
           "--reference",str(args.out/"reference.tsv"),"--levels",str(args.out/"levels.tsv"),"--weights",args.weights,
           "--out",str(target),"--no-config","--no-log"]
    subprocess.run(cmd,check=True)
    data = pd.read_csv(target/"predictions.tsv",sep="\t",dtype={"cell":str,"prediction":str},float_precision="round_trip")
    assert list(data.columns)==["cell","prediction","probability"] and data["cell"].tolist()==obs.index.tolist()
    np.testing.assert_array_equal(data["prediction"].to_numpy(),predicted)
    np.testing.assert_allclose(data["probability"].to_numpy(),probability,rtol=1e-12,atol=1e-12)
    neighbors = pd.read_csv(target/"neighbors.tsv",sep="\t")
    assert len(neighbors)==5*len(obs) and neighbors.cell.tolist()==np.repeat(obs.index.to_numpy(),5).tolist()
    assert neighbors.reference_cell.isin(reference.cell).all()
    info=json.loads((target/"runtime.json").read_text())["expert"]
    print(json.dumps({"cells":len(obs),"labels_mismatching":0,"max_probability_difference":float(np.max(abs(probability-data.probability))),
                      "reference_neighbors":len(neighbors),"weights":args.weights,"graphs_identical":info["prediction_probability_neighbors_identical"]}))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("fixture","jar","out"):parser.add_argument("--"+name,required=True,type=Path)
    parser.add_argument("--edition",required=True,choices=["0.1.7","0.1.8"])
    parser.add_argument("--weights",choices=["uniform","distance"],required=True)
    parser.add_argument("--java",default="java")
    compare(parser.parse_args())
