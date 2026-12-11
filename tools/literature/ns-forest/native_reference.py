"""Prepare an independent human PBMC oracle with the immutable P096 author functions."""
import argparse
import hashlib
import importlib.util
import itertools
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import confusion_matrix, fbeta_score, precision_score
from sklearn.tree import DecisionTreeClassifier

SCRIPT_SHA = "6f52ef55f60fcf26d29e059bff9e50ae66b5856bfbcde7e19d5b43a7542c00fd"


def sha(path):
    with path.open("rb") as f:
        digest=hashlib.sha256()
        for chunk in iter(lambda:f.read(1048576),b""):digest.update(chunk)
        return digest.hexdigest()


def expected_stumps(adata, dummies, cluster, genes, beta, stumps, combinations):
    predictions={}
    y=dummies[cluster]
    for gene in genes:
        x=adata[:,gene].to_df()
        tree=DecisionTreeClassifier(max_leaf_nodes=2).fit(x,y)
        predictions[gene]=tree.apply(x)-1
        stumps.append((cluster,gene,tree.tree_.threshold[0]))
    for size in range(1,len(genes)+1):
        for group in itertools.combinations(genes,size):
            p=np.column_stack([predictions[g] for g in group]).prod(axis=1)
            tn,fp,fn,tp=confusion_matrix(y,p).ravel()
            combinations.append((cluster,"&".join(group),fbeta_score(y,p,beta=beta),
                                 precision_score(y,p,zero_division=0),tn,fp,fn,tp))



def exported_reference(args, module):
    """Refit the genuine two-leaf sklearn controls on a bounded exported candidate matrix."""
    import anndata
    table=pd.read_csv(args.expression,sep="\t",index_col="cell_id",float_precision="round_trip",keep_default_na=False)
    clusters=table.pop("cluster").astype("category")
    adata=anndata.AnnData(X=table.to_numpy(dtype=np.float64),obs=pd.DataFrame({"cluster":clusters}),var=pd.DataFrame(index=table.columns))
    dummies=pd.get_dummies(clusters)
    top=pd.read_csv(args.binary,keep_default_na=False)
    source=pd.read_csv(args.results,keep_default_na=False).set_index("clusterName")
    import ast
    stumps=[]; combos=[]
    for target,subset in top.groupby("clusterName",sort=False):
        genes=subset["binary_genes"].tolist()[:6]
        reference,score,_=module.myDecisionTreeEvaluation(adata,dummies,target,genes,0.5)
        expected=source.loc[target]
        assert list(reference)==ast.literal_eval(expected["NSForest_markers"])
        assert list(map(int,score.iloc[2:6]))==[int(expected[k]) for k in ("TN","FP","FN","TP")]
        expected_stumps(adata,dummies,target,genes,0.5,stumps,combos)
    pd.DataFrame(stumps,columns=["clusterName","gene","threshold"]).to_csv(args.out/"stumps.tsv",sep="\t",index=False,float_format="%.17g")
    pd.DataFrame(combos,columns=["clusterName","genes","f_score","PPV","TN","FP","FN","TP"]).to_csv(
                    args.out/"combinations.tsv",sep="\t",index=False,float_format="%.17g")
    source_info=dict(expression_cells=adata.n_obs,expression_clusters=len(dummies.columns),exported_genes=adata.n_vars,
                     evaluated_clusters=len(source),stumps=len(stumps),combinations=len(combos),source_script_sha256=SCRIPT_SHA)
    (args.out/"source.json").write_text(json.dumps(source_info,indent=2)+"\n")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--expression",type=Path,help="Use an original cortical candidate-expression export for genuine stump and conjunction checks")
    parser.add_argument("--binary",type=Path,help="Original supplementary candidate CSV in genuine binary-score order")
    parser.add_argument("--results",type=Path,help="Original per-cluster result CSV")
    args=parser.parse_args()
    assert sha(args.source)==SCRIPT_SHA
    args.out.mkdir(parents=True,exist_ok=False)
    spec=importlib.util.spec_from_file_location("p096_author",args.source)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    if args.expression:
        if not args.binary or not args.results:parser.error("Provide --binary and --results with an expression export")
        exported_reference(args,module)
        return
    pbmc=sc.datasets.pbmc68k_reduced()
    adata=pbmc.raw.to_adata()
    adata.X=adata.X.astype(np.float64)
    rf=module.myRandomForest; evaluate=module.myDecisionTreeEvaluation
    rankings={};orders={};stumps=[];combinations=[]
    def capture_rf(adata,df_dummies,cl,n_trees,n_jobs,n_top_genes):
        value=rf(adata,df_dummies,cl,n_trees,n_jobs,n_top_genes);rankings[cl]=value;return value
    def capture_eval(adata,df_dummies,cl,genes_eval,beta):
        orders[cl]=sys._getframe(1).f_locals["top_binary_genes"].index.to_list()
        expected_stumps(adata,df_dummies,cl,genes_eval,beta,stumps,combinations)
        return evaluate(adata,df_dummies,cl,genes_eval,beta)
    module.myRandomForest=capture_rf;module.myDecisionTreeEvaluation=capture_eval
    genuine=args.out/"original"
    genuine.mkdir()
    result=module.NSForest(adata,cluster_header="bulk_labels",n_trees=64,n_jobs=1,output_folder=str(genuine)+"/")
    result["NSForest_markers"]=result["NSForest_markers"].map("&".join)
    result.to_csv(genuine/"results.tsv",index=False,sep="\t",float_format="%.17g")
    rank_rows=[]
    union=set()
    for cluster,by_gene in rankings.items():
        ordinals={gene:index+1 for index,gene in enumerate(orders.get(cluster,[]))}
        for rank,(gene,importance) in enumerate(by_gene.items(),1):
            rank_rows.append((cluster,rank,gene,importance,ordinals.get(gene,"")));union.add(gene)
    genes=[g for g in adata.var_names if g in union]
    data=adata[:,genes].to_df()
    data.insert(0,"cluster",adata.obs["bulk_labels"].astype(str));data.index.name="cell_id"
    data.to_csv(args.out/"candidate-expression.tsv.gz",sep="\t",float_format="%.17g")
    pd.DataFrame(rank_rows,columns=["cluster","rank","gene","importance","binary_rank"]).to_csv(args.out/"candidate-ranks.tsv",
                 index=False,sep="\t",float_format="%.17g")
    pd.DataFrame(stumps,columns=["clusterName","gene","threshold"]).to_csv(genuine/"stumps.tsv",index=False,sep="\t",float_format="%.17g")
    pd.DataFrame(combinations,columns=["clusterName","genes","f_score","PPV","TN","FP","FN","TP"]).to_csv(
                 genuine/"combinations.tsv",index=False,sep="\t",float_format="%.17g")
    panels=[(r.clusterName,gene) for r in result.itertuples() for gene in r.NSForest_markers.split("&")]
    pd.DataFrame(panels,columns=["cluster","gene"]).to_csv(args.out/"panels.tsv",index=False,sep="\t")
    # The Scanpy packager may have changed the documentation example's dimensions across versions.
    dataset_path=next((Path(sc.__file__).parent/"datasets").rglob("10x_pbmc68k_reduced.h5ad"))
    counts={str(k):int(v) for k,v in adata.obs["bulk_labels"].value_counts().items()}
    (args.out/"source.json").write_text(json.dumps(dict(data_source="Scanpy bundled 10x_pbmc68k_reduced.h5ad",data_sha256=sha(dataset_path),
             source_script_sha256=SCRIPT_SHA,cells=adata.n_obs,available_genes=adata.n_vars,exported_genes=len(genes),
             expression_layer="raw.X, float32 values exactly promoted to float64 before original median calculation and TSV export",
             cluster_counts=counts,trees=64,seed=123456,rf_jobs=1,stumps=len(stumps),combinations=len(combinations)),indent=2)+"\n")


if __name__=="__main__":main()
