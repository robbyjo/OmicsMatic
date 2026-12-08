"""Reanalyse the two real lung H5AD examples in the original P093 software deposit.

Run in the supported CPU environment with PYTHONHASHSEED=0, PYTHONPATH pointing to the
unchanged 47b42f52 paper submodule and the pinned harmony-pytorch 0.1.7 dependency.
Each method saves scientific predictions in the private stage so an upstream error
in a different expert cannot discard successful results.
"""
import argparse
import importlib
from importlib import metadata, util
import json
import os
from pathlib import Path
import random
import sys
import time
import traceback

import anndata as ad
import numpy as np
import pandas as pd
import popv
import torch

METHODS=("celltypist","knn_on_bbknn","knn_on_scanorama","knn_on_scvi","onclass","rf","scanvi","svm")


def initialize(root):
    assert (root/"refs/gitlink/popv/__init__.py").resolve()==Path(popv.__file__).resolve()
    assert os.environ.get("PYTHONHASHSEED")=="0"
    np.random.seed(719)
    random.seed(719)
    torch.manual_seed(719);torch.set_num_threads(2)
    import scvi
    scvi.settings.seed=719
    popv.settings.n_jobs=2
    popv.settings.cuml=False


def prepare(root):
    from popv.preprocessing import Process_Query
    private=root/"private"
    ref=ad.read_h5ad(private/"ts_lung_subset.h5ad")
    query=ad.read_h5ad(private/"lca_subset.h5ad")
    query.obs_names_make_unique()
    query.var_names=query.var_names.str.upper()
    # The notebook uses donor_assay. Its distributed subset names the same combination donor_method.
    assert "donor_method" in query.obs and "donor_assay" not in query.obs
    query.obs["study_query_id"]=query.obs_names.astype(str)
    query.obs["study_ground_truth"]=query.obs.cell_ontology_type.astype(str)
    ref.obs["cell_ontology_class"]=ref.obs["cell_ontology_class"].astype(str)
    ref.obs.loc[ref.obs.free_annotation=="capillary aerocyte","cell_ontology_class"]="alveolar capillary type 2 endothelial cell"
    ref.obs["cell_ontology_class"]=ref.obs.cell_ontology_class.astype("category")
    subsample=max(500,ref.obs.cell_ontology_class.value_counts().min())
    a=Process_Query(query,ref,query_labels_key=None,query_batch_key="donor_method",ref_labels_key="cell_ontology_class",
        ref_batch_key="donor_assay",unknown_celltype_label="unknown",cl_obo_folder=str(root/"refs/gitlink/ontology")+"/",
        save_path_trained_models=str(private/"models")+"/",prediction_mode="retrain",n_samples_per_label=int(subsample),
        compute_embedding=False,return_probabilities=False,use_gpu=False,hvg=4000).adata
    # Process_Query drops most input obs columns in some releases. Match source cells by original name when necessary.
    a.write_h5ad(private/"prepared.h5ad",compression="gzip")
    (private/"prep-receipt.json").write_text(json.dumps(dict(reference_input=ref.n_obs,query_input=query.n_obs,
        shared_selected_genes=a.n_vars,retained_by_source=a.obs["_dataset"].value_counts().to_dict(),labels_given_to_query=False,
        per_label_reference_cap=int(subsample),query_batch="donor_method",reference_batch="donor_assay",
        source="47b42f52e303d97e9bf16ba19787851cf44e1dc5",source_inputs="P093 release archive, dataset/test/*.h5ad")))


def expert(root,method,attempt=None,env_celltypist=False,small_batch_engine=None):
    assert method in METHODS
    out=root/"private/experts"/(attempt or method)
    out.mkdir(exist_ok=False,parents=True)
    a=ad.read_h5ad(root/"private/prepared.h5ad")
    # Restore Python types supplied to Process_Query before writing the optional intermediate H5AD.
    for flag in ["_use_gpu","_compute_embedding","_return_probabilities"]:
        a.uns[flag]=bool(a.uns[flag])
    a.uns["_save_path_trained_models"]=str(out)+"/"
    if method=="celltypist":
        import celltypist
        # The classifier below is trained locally. The original loader checks its
        # registry even for a supplied model path if the expected directory is empty.
        celltypist.models.models_path=str(out)
    obj=getattr(popv.algorithms,method)()
    if small_batch_engine:
        assert method=="knn_on_bbknn"
        counts=a.obs["_batch_annotation"].value_counts()
        small=int(counts[counts>0].min())
        obj=getattr(popv.algorithms,method)(method_dict={"approx":small_batch_engine=="annoy","use_annoy":small_batch_engine=="annoy",
            "metric":"euclidean","neighbors_within_batch":min(small,3)})
    if env_celltypist:
        assert method=="celltypist"
        dist=metadata.distribution("popv")
        assert dist.version=="0.2.2"
        path=dist.locate_file("popv/algorithms/_celltypist.py")
        spec=util.spec_from_file_location("env_celltypist",path)
        module=util.module_from_spec(spec)
        spec.loader.exec_module(module)
        obj=module.CELLTYPIST()
    t=time.monotonic()
    try:
        obj.compute_integration(a);obj.predict(a);obj.compute_embedding(a)
        cols=[obj.result_key]
        if hasattr(obj,"seen_result_key"):cols.append(obj.seen_result_key)
        assert all(c in a.obs for c in cols)
        df=a.obs.loc[a.obs["_dataset"]=="query",cols]
        df.index.name="cell_id"
        df.to_csv(out/"predictions.tsv",sep="\t")
        r=dict(status="PASS",method=method,columns=cols,query_rows=len(df),missing_per_column=df.isna().sum().to_dict())
    except Exception as e:
        r=dict(status="SOURCE_ERROR",method=method,error=type(e).__name__,message=str(e))
        (out/"traceback.txt").write_text(traceback.format_exc())
    r["elapsed_seconds"]=time.monotonic()-t
    r["method_source"]="paper environment PyPI 0.2.2" if env_celltypist else "paper notebook gitlink 47b42f52"
    if small_batch_engine:r["method_dict"]=obj.method_dict
    (out/"receipt.json").write_text(json.dumps(r,indent=2)+"\n")
    if r["status"]!="PASS":sys.exit(2)


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("op",choices=["prepare",*METHODS])
    p.add_argument("--attempt");p.add_argument("--env-celltypist",action="store_true")
    p.add_argument("--small-batch-engine",choices=["exact","annoy"])
    args=p.parse_args();root=args.root.resolve();initialize(root)
    if args.op=="prepare":prepare(root)
    else:expert(root,args.op,args.attempt,args.env_celltypist,args.small_batch_engine)
