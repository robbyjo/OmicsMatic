"""Run the authors' nested held-out SpaGE/TISSUE analysis on two bounded real mouse panels."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
from tissue import main as tissue


def spread(n, size):
    return np.linspace(0, n-1, min(n, size), dtype=int)


def data(root):
    spatial = pd.read_csv(root/"Spatial_count.txt.gz", sep="\t")
    locations = pd.read_csv(root/"Locations.txt.gz", sep=r"\s+")
    assert len(spatial) == len(locations)
    spatial = spatial.loc[:, (spatial > 0).any()]
    spatial.columns = spatial.columns.str.lower()
    positions = spread(len(spatial), 256)
    spatial = spatial.iloc[positions].copy()
    spatial.index = ["s"+str(i) for i in positions]
    all_genes = []
    for piece in pd.read_csv(root/"scRNA_count.txt.gz", sep="\t", index_col=0, chunksize=150):
        chosen = spread(len(piece.columns), 512)
        all_genes.append(piece.iloc[:,chosen])
    rna = pd.concat(all_genes)
    rna = rna.loc[(rna>0).any(axis=1)]
    rna = ad.AnnData(rna.T.astype(float))
    rna.var_names = rna.var_names.str.lower()
    rna.var_names_make_unique()
    tissue.preprocess_data(rna, standardize=False, normalize=True)
    genes = np.intersect1d(spatial.columns, rna.var_names)
    nonconstant = (spatial.loc[:,genes].std(axis=0).to_numpy()>0) & (rna[:,genes].X.std(axis=0)>0)
    genes=genes[nonconstant]
    spatial = spatial.loc[:,genes]
    # Select a systematic subset of valid shared markers before shuffle, reducing runtime and memory.
    genes = genes[spread(len(genes),80)]
    spatial = spatial.loc[:,genes]
    cells = ad.AnnData(spatial.astype(float))
    cells.obsm["spatial"] = locations.iloc[positions,:2].to_numpy().astype(float)
    return cells, rna[:,genes].copy(), genes


def run(root, out):
    out.mkdir(parents=True,exist_ok=True)
    spatial, rna, genes = data(root)
    np.random.seed(444)
    order = genes.copy()
    np.random.shuffle(order)
    folds = np.array_split(order,10)
    alphas = [0.05,0.1,0.2,0.33,0.5,0.7,0.9]
    direct = {}; obj = {}
    with gzip.open(out/"intervals.tsv.gz","wt") as table:
        writer=csv.writer(table,delimiter="\t",lineterminator="\n")
        writer.writerow(["cell","gene","fold","alpha","observed","predicted","uncertainty","lower","upper"])
        for i, fold in enumerate(folds):
            calib=[g for g in order if g not in fold]
            block=spatial[:,~spatial.var_names.isin(fold)].copy()
            tissue.preprocess_data(block,standardize=False,normalize=False)
            tissue.build_spatial_graph(block,method="fixed_radius",n_neighbors=15)
            rank=20 if block.n_vars<40 else round(min(block.shape)/2)
            tissue.predict_gene_expression(block,rna,list(fold),method="spage",n_folds=10,n_pv=rank)
            pred="spage_predicted_expression"
            tissue.conformalize_spatial_uncertainty(block,pred,calib,weight="exp_cos",
                                                   add_one=True,grouping_method="kmeans_gene_cell",k=4,k2=1,n_pc=15)
            actual=spatial[:,list(fold)].X
            predicted=block.obsm[pred].loc[:,fold].values
            indexes=[block.obsm[pred].columns.get_loc(g) for g in fold]
            _,_,sd,_,_=tissue.get_spatial_uncertainty_scores_from_metadata(block,pred)
            sd=sd[:,indexes]
            selected=(actual!=0)&(predicted!=0)&(sd!=0)
            for alpha in alphas:
                tissue.conformalize_prediction_interval(block,pred,calib,alpha_level=alpha,symmetric=False,return_scores_dict=False)
                lo=block.obsm[pred+"_lo"].loc[:,fold].values
                hi=block.obsm[pred+"_hi"].loc[:,fold].values
                inside=(actual>lo)&(actual<hi)
                direct[str(alpha),str(i)] = [int(selected.sum()),int(inside[selected].sum()),float(inside[selected].mean()),len(fold)]
                for j,g in enumerate(fold):
                    q=selected[:,j]; obj[str(alpha),str(g)] = float(np.mean(inside[:,j][q]))
                    writer.writerows((name,g,i,alpha,v,a,u,l,h) for name,v,a,u,l,h in zip(spatial.obs_names,actual[:,j],predicted[:,j],sd[:,j],lo[:,j],hi[:,j]))
            print(i,len(fold),len(calib),rank,flush=True)
    result=dict(taxon="Mus musculus",dataset=root.name,spatial_cells=spatial.n_obs,rna_cells=rna.n_obs,genes=len(genes),alphas=alphas,
                folds=[dict(alpha=float(k[0]),fold=k[1],eligible=v[0],covered=v[1],coverage=v[2],genes=v[3]) for k,v in direct.items()],
                gene_curves=[dict(alpha=float(k[0]),gene=k[1],coverage=float(v)) for k,v in obj.items()])
    with (out/"original.json").open("w") as f:json.dump(result,f)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("input",type=Path);p.add_argument("out",type=Path)
    args=p.parse_args();run(args.input,args.out)
