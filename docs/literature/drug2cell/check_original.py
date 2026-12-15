# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the packaged adapter to the installed release on artificial expression matrices."""
import argparse
import copy
import csv
import json
from pathlib import Path
import subprocess
import sys

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


def make_inputs(out):
    out.mkdir(parents=True,exist_ok=False)
    rng=np.random.RandomState(34)
    cells=["cell%02d" % k for k in range(23)]
    genes=["G%02d" % k for k in range(78)]
    x=rng.poisson(np.linspace(.1,8,len(genes)),size=(len(cells),len(genes))).astype(np.float64)
    frame=pd.DataFrame(x,index=cells,columns=genes)
    frame.to_csv(out/"expression.tsv",sep="\t",index_label="cell")
    a=ad.AnnData(X=sparse.csr_matrix(x),obs=pd.DataFrame(index=cells),var=pd.DataFrame(index=genes),dtype=x.dtype)
    a.layers["shifted"]=sparse.csr_matrix(x*.375+1)
    raw=ad.AnnData(X=sparse.csr_matrix(np.column_stack((x*3,x[:,0]+5))),obs=a.obs.copy(),
                   var=pd.DataFrame(index=genes+["RAW"]),dtype=np.float64)
    a.write_h5ad(out/"no-raw.h5ad")
    a.raw=raw
    a.write_h5ad(out/"layers.h5ad")
    flat={"Repeated":["G27","G03","G03","MISSING"],"Alternate":["G41","G05","G01"],"Absent":["no-such-gene"],"RawOnly":["RAW"]}
    nested={"B":{"Shared":["G01"],"B-only":["G42","G07"]},"A":{"A-only":["G12"],"Shared":["G03","G04"]}}
    def write(name,fields,rows):
        with (out/name).open("w",encoding="utf-8",newline="") as handle:
            writer=csv.writer(handle,delimiter="\t",lineterminator="\n")
            writer.writerow(fields)
            writer.writerows(rows)
    write("flat.tsv",["set","gene"],[(key,g) for key,group in flat.items() for g in group])
    write("nested.tsv",["category","set","gene"],[(c,k,g) for c,sets in nested.items() for k,group in sets.items() for g in group])
    write("absent.tsv",["set","gene"],[("AllAbsent","MISSING")])
    return a,flat,nested


def read_targets(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.reader(f,delimiter="\t"))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--jar",type=Path)
    parser.add_argument("--edition",default="0.1.0")
    parser.add_argument("--python",default=sys.executable,help="Interpreter with the same license and packages as the current one")
    parser.add_argument("--prepare-only",action="store_true")
    opts=parser.parse_args()
    folder=opts.out.resolve()
    adata,flat,nested=make_inputs(folder)
    if opts.prepare_only:
        print("Prepared artificial 23-cell, 78-gene inputs");return
    if opts.jar is None:
        parser.error("--jar is required for the packaged comparison")
    import drug2cell as d2c
    from importlib.metadata import version
    assert version("drug2cell")==opts.edition
    checks=[
        ("tsv-flat","expression.tsv","flat.tsv",{},None),
        ("sparse-flat","layers.h5ad","flat.tsv",{},None),
        ("named-layer","layers.h5ad","flat.tsv",{"layer":"shifted"},None),
        ("raw-extra-gene","layers.h5ad","flat.tsv",{"use_raw":True},None),
        ("raw-fallback","no-raw.h5ad","flat.tsv",{"use_raw":True},None),
        ("nested-A-first","layers.h5ad","nested.tsv",{"nested":True,"categories":["A","B"]},None),
        ("nested-B-first","layers.h5ad","nested.tsv",{"nested":True},None),
        ("flat-subset","expression.tsv","flat.tsv",{"categories":["Alternate"]},None),
        ("no-overlap","expression.tsv","absent.tsv",{},None),
        ("background-seeded","layers.h5ad","flat.tsv",{"method":"seurat","n_bins":6,"ctrl_size":4},21),
        ("background-no-controls","layers.h5ad","flat.tsv",{"method":"seurat","n_bins":6,"ctrl_size":0},21),
    ]
    summary=[]
    for name,matrix,sets,kw,seed in checks:
        params={"method":"mean","nested":False,"use_raw":False,"n_bins":25,"ctrl_size":50, **kw}
        definitions=nested if sets=="nested.tsv" else flat if sets=="flat.tsv" else {"AllAbsent":["MISSING"]}
        data=(ad.read_h5ad(folder/matrix) if matrix.endswith("h5ad") else
              ad.AnnData(adata.X.toarray(),obs=adata.obs.copy(),var=adata.var.copy(),dtype=np.float64))
        if seed is not None: np.random.seed(seed)
        d2c.score(data,targets=copy.deepcopy(definitions),**params)
        expected=data.uns["drug2cell"]
        dest=folder/name
        command=["java","-jar",str(opts.jar.resolve()),"drug2cell","original","--edition",opts.edition,
                 "--python",opts.python,"--h5ad" if matrix.endswith("h5ad") else "--expression",str(folder/matrix),
                 "--sets",str(folder/sets),"--export-sets","true","--out",str(dest)]
        for key,value in params.items():
            if key=="nested":continue
            if key=="use_raw" and not value:continue
            value=",".join(value) if isinstance(value,list) else str(value).lower() if isinstance(value,bool) else str(value)
            command.extend(("--"+key.replace("_","-"),value))
        if seed is not None: command.extend(("--seed",str(seed)))
        subprocess.run(command,check=True,stdout=subprocess.PIPE)
        got=pd.read_csv(dest/"scores.tsv",sep="\t",index_col=0,float_precision="round_trip")
        assert list(got.index)==list(expected.obs_names) and list(got.columns)==list(expected.var_names),name
        np.testing.assert_allclose(got.to_numpy(),expected.X,rtol=0,atol=0,equal_nan=True)
        matched = [["set","gene"]]+[[k,g] for k in expected.var_names for g in expected.var.loc[k,"genes"].split(",")]
        assert read_targets(dest/"targets.tsv")==matched,name
        rows=read_targets(folder/sets)
        if "categories" in params:
            rows=[rows[0]]+[r for cat in params["categories"] for r in rows[1:] if r[0]==cat]
        assert read_targets(dest/"target-library.tsv")==rows,name
        summary.append({"case":name,"cells":len(got),"sets":got.shape[1],"scores":got.size})
    print(json.dumps(summary,indent=2))


if __name__=="__main__":
    main()
