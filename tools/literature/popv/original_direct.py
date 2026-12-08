"""Independent direct invocation for the measured GSE60361 panel, separate from the CLI worker."""
import argparse
import os
from pathlib import Path
import random
import anndata
import celltypist
import numpy as np
import pandas as pd
import popv
import scanpy
import scvi
import tensorflow as tf
import torch

p=argparse.ArgumentParser()
p.add_argument("root",type=Path)
p.add_argument("output",type=Path)
p.add_argument("mode",choices=["retrain","fast","inference"])
p.add_argument("methods")
p.add_argument("--ontology",action="store_true")
p.add_argument("--models",type=Path)
p.add_argument("--epochs",type=int,default=2)
a=p.parse_args()
a.output.mkdir(exist_ok=True,parents=True)
os.chdir(a.output)
seed=13
random.seed(seed)
scvi.settings.seed=seed
tf.random.set_seed(seed)
np.random.seed(seed)
torch.manual_seed(seed)
torch.set_num_threads(1)
scanpy.settings.n_jobs=1
popv.Config.num_threads=1
query=anndata.read_h5ad(a.root/"mouse-query.h5ad")
reference=None if a.mode=="fast" else anndata.read_h5ad(a.root/"mouse-reference.h5ad")
prefix=Path(os.environ["POPV_PREFIX"])
models=a.models or (a.output/"models")
celltypist.models.models_path=str(models)
data=popv.preprocessing.Process_Query(query,reference,ref_labels_key="cell_type",ref_batch_key="tissue",
    query_batch_key="tissue",prediction_mode=a.mode,cl_obo_folder=str(prefix/"ontology")+"/",
    n_samples_per_label=80,save_path_trained_models=str(models),hvg=320 if a.mode=="retrain" else None,
    use_gpu=False,compute_embedding=False,return_probabilities=True).adata
if not a.ontology:
    for key in ("_cl_obo_file","_cl_ontology_file","_nlp_emb_file"):
        data.uns[key]=False
kwargs={"knn_on_scvi":{"max_epochs":a.epochs},
        "scanvi":{"n_epochs_unsupervised":a.epochs,"n_epochs_semisupervised":a.epochs},
        "onclass":{"max_iter":a.epochs},"celltypist":{"method_dict":{"n_jobs":1}},
        "rf":{"classifier_dict":{"n_jobs":1}}}
popv.annotation.annotate_data(data,methods=a.methods.split(","),methods_kwargs=kwargs,save_path=None)
q=data[data.obs._dataset=="query"]
q.obs.to_csv("query.tsv",sep="\t",index_label="cell_id")
pd.DataFrame({"prediction_key":data.uns["prediction_keys"],"seen_prediction_key":data.uns["prediction_keys_seen"]}).to_csv("method-keys.tsv",sep="\t",index=False)
if a.mode=="retrain" and a.methods=="rf,svm":
    q.to_df().to_csv("mouse-original-query-X.tsv",sep="\t",index_label="cell_id")
