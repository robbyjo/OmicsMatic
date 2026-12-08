"""Evaluate original study TISSUE on prospectively held-out genes of an observed mouse ventricle."""
import argparse
import json
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
import anndata as ad
from tissue.main import (build_spatial_graph, predict_gene_expression, conformalize_spatial_uncertainty,
                         conformalize_prediction_interval)


def save(df,path):
    df.index.name="cell_id"
    df.to_csv(path,sep="\t",float_format="%.17g")


def load(path):
    return pd.read_csv(path,sep="\t",index_col=0,float_precision="round_trip")


def subset(stage,coarse=False):
    target=stage/"analysis/ventricle"
    target.mkdir(exist_ok=True)
    ref=load(stage/"analysis/buckley-data.tsv.gz")
    src="P009-coronal-coarse-sensitivity.h5" if coarse else "P009-coronal-proximity.h5"
    with h5py.File(stage/"refs"/src) as h:
        def col(k):return h[k].asstr()[:] if h[k].dtype.kind in "OSU" else h[k][:]
        pick=(col("mouse_id")=="93") & (col("region")=="VEN")
        ids=["cell"+str(i) for i in col("source_row")[pick]]
        measured=pd.DataFrame(col("counts")[pick]/col("volume")[pick,None],index=ids,columns=[g.lower() for g in col("genes")])
        obs=pd.DataFrame(dict(condition=col("proximity_NSC")[pick],celltype=col("celltype")[pick]),index=ids)
        xy=pd.DataFrame(dict(x=col("x")[pick],y=col("y")[pick]),index=ids)
    common=sorted(set(measured)&set(ref))
    kept=[g for g in common if measured[g].nunique()>1 and ref[g].nunique()>1]
    if (target/"measured.tsv.gz").exists():
        assert load(target/"measured.tsv.gz").equals(measured[kept])
        assert load(target/"coords.tsv").equals(xy) and load(target/"meta.tsv").equals(obs)
        return
    save(measured[kept],target/"measured.tsv.gz");save(xy,target/"coords.tsv");save(obs,target/"meta.tsv");save(ref[kept],target/"reference.tsv.gz")
    # Match NumPy array splitting after seed 444 in the source, with explicit names saved.
    shuffled=np.array(kept);np.random.seed(444);np.random.shuffle(shuffled)
    folds=[v.tolist() for v in np.array_split(shuffled,10)]
    (target/"folds.json").write_text(json.dumps(folds,indent=2)+"\n")
    result=dict(region="VEN",mouse_id="93",age_months=28.5,
                selection="Complete ventricle population in the reconstructed proximity selection for a 28.5-month-old mouse, including both Near and Far groups. All cells from this stratum were retained, in original atlas order.",
                query_cells=len(obs),reference_cells=len(ref),reference_representation="All 21,458 Buckley SVZ RNA data-slot cells. Apply the source's >1% gene prevalence and median-library normalization+log1p across the entire retained transcriptome before slicing.",
                shared_genes=len(common),used_genes=len(kept),locally_constant_excluded=sorted(set(common)-set(kept)),
                conditions=obs.condition.value_counts().to_dict(),held_genes_by_fold=folds)
    (target/"selection.json").write_text(json.dumps(result,indent=2)+"\n")


def fit(stage,i,profile="primary",cell_pcs=15):
    base=stage/"analysis/ventricle";folder=base/(profile+"-"+str(i)+("" if cell_pcs==15 else "-pc"+str(cell_pcs)));folder.mkdir()
    measured=load(base/"measured.tsv.gz");xy=load(base/"coords.tsv");folds=json.loads((base/"folds.json").read_bytes());targets=folds[i]
    reference=load(base/"reference.tsv.gz") if profile=="primary" else load(stage/"analysis/buckley-counts.tsv.gz")[list(measured)]
    r=ad.AnnData(X=reference.to_numpy(),dtype="float64");r.obs_names=reference.index;r.var_names=reference.columns
    calib=[g for g in measured if g not in targets]
    a=ad.AnnData(X=measured[calib].to_numpy(),dtype="float64");a.var_names=calib;a.obs_names=measured.index;a.obsm["spatial"]=xy.to_numpy()
    build_spatial_graph(a,method="fixed_radius",n_neighbors=15)
    method="spage";key=method+"_predicted_expression"
    pv=20 if len(calib)<40 else round(min(len(calib),len(a.obs_names))/2)
    np.random.seed(444)
    predict_gene_expression(a,r,targets,method=method,n_folds=10,n_pv=pv)
    conformalize_spatial_uncertainty(a,key,calib,weight="exp_cos",mean_normalized=False,add_one=True,grouping_method="kmeans_gene_cell",k=4,k2=1,n_pc=15,n_pc2=cell_pcs)
    pred=a.obsm[key];save(pred,folder/"predicted.tsv.gz");(folder/"calibration.txt").write_text("\n".join(calib)+"\n")
    graph=a.obsp["spatial_connectivities"].tocoo();edf=pd.DataFrame(dict(cell_id=a.obs_names[graph.row],neighbor=a.obs_names[graph.col],weight=graph.data))
    edf.to_csv(folder/"graph.tsv.gz",index=False,sep="\t",float_format="%.17g")
    for suffix,out in [("_uncertainty","variability"),("_score","scores"),("_error","residuals"),("_groups","groups")]:
        v=a.obsm[key+suffix]
        if not isinstance(v,pd.DataFrame):v=pd.DataFrame(v,index=pred.index,columns=pred.columns)
        save(v,folder/(out+".tsv.gz"))
    metrics=[]
    for alpha in (.05,.1,.2,.33,.5):
        conformalize_prediction_interval(a,key,calib,alpha_level=alpha,symmetric=False)
        lo,hi=a.obsm[key+"_lo"],a.obsm[key+"_hi"]
        if alpha==.1:save(lo,folder/"lower.tsv.gz");save(hi,folder/"upper.tsv.gz")
        for gene in targets:
            y=measured[gene].to_numpy();p=pred[gene].to_numpy();u=a.obsm[key+"_uncertainty"][gene].to_numpy()
            l,h=lo[gene].to_numpy(),hi[gene].to_numpy();mask=(y!=0)&(p!=0)&(u!=0)
            metrics.append(dict(gene=gene,alpha=alpha,eligible=int(mask.sum()),covered=int(((y>l)&(y<h)&mask).sum()),
                                all_observations=len(y),unavailable_bounds=int((~np.isfinite(l)|~np.isfinite(h)).sum())))
    pd.DataFrame(metrics).to_csv(folder/"accuracy.tsv",sep="\t",index=False)
    (folder/"done.json").write_text(json.dumps(dict(status="PASS",fold=i,profile=profile,principal_vectors=pv,calibration_genes=len(calib),held_genes=len(targets),cells=len(a),rna_cells=len(r),directed_edges=len(edf),gene_pcs=15,cell_pcs=cell_pcs))+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("operation",choices=["prepare","fold"]);p.add_argument("--index",type=int);p.add_argument("--cell-pcs",type=int,default=15);p.add_argument("--profile",default="primary",choices=["primary","counts"]);p.add_argument("--coarse",action="store_true");a=p.parse_args()
    if a.operation=="prepare":subset(a.stage,a.coarse)
    else:fit(a.stage,a.index,a.profile,a.cell_pcs)
