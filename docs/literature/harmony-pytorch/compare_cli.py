# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the corrected coordinates and source batch labels for every synthetic cell."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
import pandas as pd
from make_fixture import CASES


def check(args):
    results=[]
    args.out.mkdir(parents=True,exist_ok=False)
    for case,(batches,options) in CASES.items():
        expected=pd.read_csv(args.reference/case/"direct.tsv",sep="\t",index_col="cell",float_precision="round_trip")
        for fmt in ("tsv","h5ad"):
            target=args.out/(case+"-"+fmt)
            cmd=[args.java,"-jar",str(args.jar),"harmony-pytorch","original","--edition",args.edition,
                 "--python",sys.executable,"--n-jobs","1","--batch-cols",",".join(batches),"--out",str(target),"--no-log","--no-config"]
            if fmt=="tsv":
                cmd.extend(["--embedding",str(args.fixture/"embedding.tsv"),"--metadata",str(args.fixture/"metadata.tsv")])
            else:
                cmd.extend(["--h5ad",str(args.fixture/"embedding.h5ad"),"--use-rep","X_pca"])
            for key,value in options.items():
                cmd.extend(["--"+key.replace("_","-"),str(value)])
            subprocess.run(cmd,check=True)
            actual=pd.read_csv(target/"corrected.tsv",sep="\t",index_col="cell",float_precision="round_trip")
            assert actual.index.equals(expected.index) and actual.columns.equals(expected.columns)
            np.testing.assert_array_equal(actual.to_numpy(dtype="float32"),expected.to_numpy(dtype="float32"))
            obs=pd.read_csv(target/"cells.tsv",sep="\t",index_col="cell")
            ref=pd.read_csv(args.fixture/"metadata.tsv",sep="\t",index_col="cell").loc[expected.index,batches]
            pd.testing.assert_frame_equal(obs,ref)
            info=json.loads((target/"runtime.json").read_text())
            assert info["edition"]==args.edition and info["device"]=="cpu"
            results.append({"case":case,"input":fmt,"cells":len(actual),"components":len(actual.columns),
                            "binary32_mismatches":0,"maximum_absolute_error":float(np.max(abs(actual.to_numpy()-expected.to_numpy())))})
    (args.out/"comparison.json").write_text(json.dumps(results,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("fixture","reference","jar","out"):
        parser.add_argument("--"+name,required=True,type=Path)
    parser.add_argument("--edition",required=True,choices=["0.1.7","0.1.8"])
    parser.add_argument("--java",default="java")
    check(parser.parse_args())
