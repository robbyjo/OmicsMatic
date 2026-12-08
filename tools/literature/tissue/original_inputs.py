"""Run the published TISSUE tutorial's real mouse loading, normalization and 10-fold SpaGE prediction."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys
from tissue import main as tm

def main(d):
    files=d/"source/tests/data";out=d/"tutorial-seeded";out.mkdir(exist_ok=True)
    spatial,rna=tm.load_paired_datasets(str(files/"Spatial_count.txt"),str(files/"Locations.txt"),str(files/"scRNA_count.txt"))
    spatial.var_names=[x.lower() for x in spatial.var_names];rna.var_names=[x.lower() for x in rna.var_names]
    tm.preprocess_data(rna,standardize=False,normalize=True)
    common=np.intersect1d(spatial.var_names,rna.var_names)
    full=spatial[:,common].copy();cal=[g for g in common if g!="plp1"];s=full[:,cal].copy()
    pre=out/"predict-input";pre.mkdir(exist_ok=True)
    for name,adata in [("reference",rna),("spatial",s)]:
        vals=adata.X if isinstance(adata.X,np.ndarray) else adata.X.toarray()
        pd.DataFrame(vals,index=adata.obs_names,columns=adata.var_names).to_csv(pre/(name+".tsv"),sep="\t",index_label="cell_id",float_format="%.17g")
    (pre/"pre-shuffle.txt").write_text("\n".join(cal)+"\n");(pre/"targets.txt").write_text("plp1\n")
    np.random.seed(0)
    tm.predict_gene_expression(s,rna,["plp1"],method="spage",n_folds=10,n_pv=10,random_seed=444)
    pred=s.obsm["spage_predicted_expression"].copy()
    ids=pd.Index(full.obs_names.astype(str),name="cell_id")
    observed=pd.DataFrame(np.asarray(full.X),index=ids,columns=full.var_names)
    pred.index=ids;coords=pd.DataFrame(full.obsm["spatial"],index=ids,columns=["x","y"])
    conditions=pd.DataFrame({"condition":["A" if i<round(len(ids)/2) else "B" for i in range(len(ids))]},index=ids)
    for size,ii in [("full",np.arange(len(ids))),("small",np.linspace(0,len(ids)-1,320).astype(int))]:
        p=out/size;p.mkdir(exist_ok=True)
        for n,data in [("observed",observed),("predicted",pred),("coordinates",coords),("conditions",conditions)]:
            data.iloc[ii].to_csv(p/(n+".tsv"),sep="\t",index_label="cell_id")
        (p/"calibration.txt").write_text("\n".join(cal)+"\n")
    print("Mouse spatial cells",len(ids),"reference cells",rna.shape[0],"shared genes",len(common),"calibration genes",len(cal),"predicted target plp1")
if __name__=="__main__":main(Path(sys.argv[1]))
