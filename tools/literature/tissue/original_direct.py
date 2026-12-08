"""Independent calls to the authentic scientific functions on normalized mouse tutorial data."""
import sys
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from anndata import AnnData
from tissue import main as tm,downstream as td

def main(stage,profile,destination="direct-seeded"):
    d=stage/destination/profile;d.mkdir(parents=True,exist_ok=True)
    size="full" if profile.endswith("full") else "small"
    source=stage/"tutorial-seeded"/size
    def table(n):return pd.read_csv(source/(n+".tsv"),sep="\t",index_col=0,dtype={"cell_id":str})
    y=table("observed");p=table("predicted");xy=table("coordinates");c=table("conditions");genes=(source/"calibration.txt").read_text().split()
    a=AnnData(y.to_numpy(),obs=pd.DataFrame(index=y.index),var=pd.DataFrame(index=y.columns),dtype=np.float64)
    key="input_predicted_expression";a.obsm[key]=p;a.obsm["spatial"]=xy.loc[y.index].to_numpy()
    np.random.seed(0);tm.build_spatial_graph(a,method="fixed_radius",n_neighbors=15)
    mat=a.obsp["spatial_connectivities"].tocsr();mat.eliminate_zeros();mat.sort_indices();a.obsp["spatial_connectivities"]=mat
    edges=mat.tocoo();e=pd.DataFrame(dict(cell_id=y.index[edges.row],neighbor=y.index[edges.col],weight=edges.data))
    weights="exp_cos";alpha=.33;symmetric=False;gp=dict(k=4,k2=2);kw={};imputations=7
    if profile=="p009-full":gp.update(k2=1,n_pc=15,n_pc2=1);imputations=100
    if profile=="release-full":alpha=.23;symmetric=True;imputations=10
    if profile=="p009-uniform":gp=dict(k=1,k2=1);weights="uniform";kw["mean_normalized"]=True;symmetric=True;imputations=0
    if profile=="release-weighted-graph":
        dist=np.linalg.norm(xy.to_numpy()[edges.row]-xy.to_numpy()[edges.col],axis=1)
        values=1/(1+dist);mat=sparse.csr_matrix((values,(edges.row,edges.col)),shape=mat.shape)
        a.obsp["spatial_connectivities"]=mat;e["weight"]=values
        weights="spatial_connectivities";imputations=0
    e.to_csv(d/"graph.tsv",sep="\t",index=False)
    tm.conformalize_spatial_uncertainty(a,key,genes,weight=weights,grouping_method="kmeans_gene_cell",**gp,**kw)
    if profile=="release-weighted-graph":
        # Prespecified expression groups from the independent P009 small fit.
        a.obsm[key+"_groups"]=pd.read_csv(stage/"direct-seeded/p009-small/groups.tsv",sep="\t",index_col=0)[p.columns].to_numpy(dtype=float)
    score_sets=tm.conformalize_prediction_interval(a,key,genes,alpha_level=alpha,symmetric=symmetric,return_scores_dict=True)
    for name,suf in [("variability","_uncertainty"),("scores","_score"),("residuals","_error"),("groups","_groups"),("lower","_lo"),("upper","_hi")]:
        pd.DataFrame(np.asarray(a.obsm[key+suf]),index=y.index,columns=genes if name in ("scores","residuals") else p.columns).to_csv(d/(name+".tsv"),sep="\t",index_label="cell_id",na_rep="NA")
    if imputations:
        a.obs["condition"]=c.loc[y.index,"condition"]
        gen,keys,pos,has,cache=np.random.get_state()
        (d/"pre-mi.json").write_text(json.dumps(dict(bit_generator=gen,keys=keys.tolist(),pos=pos,has_gauss=has,cached_gaussian=cache))+"\n")
        keys=td.multiple_imputation_testing(a,key,genes,"condition",test="ttest",n_imputations=imputations,group1="A",group2="B",symmetric=False,return_keys=True)
        pd.DataFrame({k:np.asarray(a.uns[k])[0] for k in keys},index=p.columns).to_csv(d/"mi.tsv",sep="\t",index_label="gene",na_rep="NA")

if __name__=="__main__":main(Path(sys.argv[1]),*sys.argv[2:])
