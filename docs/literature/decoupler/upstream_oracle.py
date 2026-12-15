"""Run original decoupler releases on shared constructed pseudobulk fixtures."""
import json
import sys
import warnings
from pathlib import Path

import anndata as ad
import decoupler as dc
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, csc_matrix

GENES = ["ZETA", "DROP", "ALPHA", "EDGE", "BETA", "RARE"]
MATRIX = [[2,0,0,0,0,0],[0,0,1,0,4,0],[0,0,3,1,0,0],[2,0,1,0,0,0],
          [2,0,0,0,0,0],[1,0,0,0,1,0],[1,0,0,1,0,0],[0,0,0,0,0,2],
          [2,0,0,0,1,0],[0,0,0,0,0,0],[0,0,5,0,0,0]]
SAMPLES = list("CABABABCABD")
GROUPS = list("TETETTEETTR")
CASES = {
    "base": {}, "sparse":{"storage":"csr"}, "csc":{"storage":"csc"},
    "sample-only":{"groups_col":None},"same-group-as-sample":{"groups_col":"sample"},
    "threshold-equal":{"min_cells":2,"min_counts":5}, "empty-removed":{"min_cells":5},
    "clip-to-one":{"min_cells":0,"min_counts":-2}, "proportions":{"min_prop":.5,"min_smpls":2},
    "clip-group":{"min_prop":1.,"min_smpls":9},
    "absent-group-filter":{"min_cells":2,"min_prop":1.,"min_smpls":9},
    "all-groups-filter":{"min_cells":12,"min_prop":1.,"min_smpls":9},
    "proportion-equality":{"min_prop":1/3,"min_smpls":1}, "proportion-clipped":{"min_prop":2,"min_smpls":-1},
    "group-list":{"groups_col":["group","site"]}, "float64":{"dtype":"float64"},
    "round32":{"mutation":"round32"},"round64":{"mutation":"round32","dtype":"float64"},
    "fraction-sum-integer":{"mutation":"fraction-pair"}, "fraction-total":{"mutation":"fraction"},
    "negative-rejected":{"mutation":"negative"}, "negative-skip":{"mutation":"negative","skip_checks":True},
    "nonfinite-skip":{"mutation":"nonfinite","skip_checks":True},
    "negative-total":{"mutation":"negative","skip_checks":True,"min_counts":8},
    "mean":{"mode":"mean"}, "median":{"mode":"median"}, "layer":{"layer":"counts"},
    "raw":{"use_raw":True}, "layer-over-raw":{"layer":"counts","use_raw":True},
    "shuffled-frame":{"storage":"df"},
    "all-sample-only-filter":{"min_cells":12,"groups_col":None,"min_prop":1.0,"min_smpls":9},
    "no-genes-grouped":{"mutation":"no-shared","min_prop":1.0,"min_smpls":9},
    "no-genes-sample-only":{"mutation":"no-shared","groups_col":None,"min_prop":1.0,"min_smpls":9},
}

def table(frame,path):
    frame.to_csv(path,sep="\t",index=True,float_format="%.17g",lineterminator="\n")

def run(name,overrides,root):
    folder=root/name
    folder.mkdir()
    options=dict(min_cells=1,min_counts=1,dtype="float32",groups_col="group")
    options.update(overrides)
    mutation=options.pop("mutation",None)
    storage=options.pop("storage","dense")
    a=np.array(MATRIX,dtype=float)
    if mutation=="round32": a[1,2]=16777217
    if mutation=="fraction-pair": a[0,0],a[1,2]=1.25,1.75
    if mutation=="fraction": a[0,0]=1.25
    if mutation=="negative": a[10,2]=-9
    if mutation=="nonfinite": a[10,2]=np.nan
    cells=[f"cell_{i:02d}" for i in range(len(a))]
    meta=pd.DataFrame({"sample":SAMPLES,"group":GROUPS,"site":["y" if g=="T" else "x" for g in GROUPS],
                       "constant":"control","cell_metadata":cells},index=pd.Index(cells,name="cell"))
    if mutation=="no-shared":
        a[:]=0
        for i,sample in enumerate(SAMPLES):
            a[i,{"A":0,"B":2,"C":4,"D":5}[sample]]=1
        meta["group"]="E"
    frame=pd.DataFrame(a,index=meta.index,columns=GENES)
    raw,layer=frame*2,frame*3
    selected=layer if options.get("layer") else raw if options.get("use_raw") else frame
    table(selected,folder/"input.tsv")
    table(meta,folder/"metadata.tsv")
    if storage=="df":
        inputs=frame
        options["obs"]=meta.iloc[::-1]
    else:
        convert={"csr":csr_matrix,"csc":csc_matrix,"dense":np.array}[storage]
        var=pd.DataFrame(index=GENES)
        inputs=ad.AnnData(convert(frame),obs=meta,var=var)
        inputs.raw=ad.AnnData(convert(raw),obs=meta,var=var)
        inputs.layers["counts"]=convert(layer)
    try:
        result=dc.get_pseudobulk(inputs,sample_col="sample",**options)
    except Exception as e:
        return {"error":type(e).__name__,"message":str(e).strip().split("\n")[0]}
    index=result.obs_names.rename("profile")
    table(pd.DataFrame(result.X,index=index,columns=result.var_names),folder/"counts.tsv")
    table(pd.DataFrame(result.layers["psbulk_props"],index=index,columns=result.var_names),folder/"proportions.tsv")
    obs=result.obs.copy();obs.index=index
    table(obs,folder/"obs.tsv")
    return {"shape":list(result.shape),"profiles":list(index),"features":list(result.var_names),
            "obs_columns":list(obs.columns),"x_dtype":str(result.X.dtype),
            "props_dtype":str(result.layers["psbulk_props"].dtype)}

if __name__=="__main__":
    root=Path(sys.argv[1]);root.mkdir()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cases={}
        for name, settings in CASES.items():
            try:
                cases[name]=run(name,settings,root)
            except Exception as error:
                cases[name]={"error":type(error).__name__,"phase":"materialize","message":str(error).split("\n")[0]}
    (root/"results.json").write_text(json.dumps({"edition":dc.__version__,"cases":cases},indent=2)+"\n")
