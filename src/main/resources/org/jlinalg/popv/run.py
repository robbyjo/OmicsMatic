"""Run the unmodified popV 0.2.2 classifiers. Invocation is managed by PopvOriginal."""
import argparse
import csv
import importlib.metadata as metadata
import inspect
import logging
import os
from pathlib import Path
import random
import sys
import tempfile
import traceback


class Unavailable(Exception):
    pass


def require_files(directory, names):
    missing = [n for n in names if not (directory / n).is_file()]
    if missing:
        raise Unavailable("Restore the trusted popV 0.2.2 files " + ", ".join(missing)
                          + " for the selected mode and methods, then retry")


def parse():
    p = argparse.ArgumentParser()
    for key in ("reference", "query", "reference-label", "reference-batch", "query-batch",
                "query-layer", "mode", "methods", "trained-models", "ontology", "embedding"):
        p.add_argument("--"+key)
    for key in ("hvg", "epochs", "onclass-epochs", "cells-per-label", "seed", "cores"):
        p.add_argument("--"+key, type=int)
    return p.parse_args()


def run(a):
    if metadata.version("popv") != "0.2.2":
        raise Unavailable("Install popV exactly 0.2.2 with its compatible CPU dependencies and select --python")
    import anndata
    import celltypist
    import numpy as np
    import pandas as pd
    import popv
    import scanpy
    import scvi
    import torch
    import tensorflow as tf

    rng = a.seed
    random.seed(rng)
    scvi.settings.seed = rng
    tf.random.set_seed(rng)
    np.random.seed(rng)
    torch.manual_seed(rng)
    torch.set_num_threads(a.cores)
    scanpy.settings.n_jobs = a.cores
    popv.Config.num_threads = a.cores
    notes = []
    normal = [name for name, _ in inspect.getmembers(popv.algorithms, inspect.isclass)]
    fast = ["knn_on_scvi", "scanvi", "svm", "rf", "onclass", "celltypist"]
    methods = a.methods.split(",") if a.methods else list(fast if a.mode == "fast" else normal)
    ontology = Path(a.ontology) if a.ontology else None
    omitted = []
    if ontology is None and "onclass" in methods:
        methods.remove("onclass")
        omitted.append("onclass")
        notes.append("OnClass was omitted because ontology voting is disabled. Provide --ontology with the three release-compatible files for its predictions.")
    if ontology:
        require_files(ontology, ["cl.obo", "cl.ontology", "cl.ontology.nlp.emb"])
    if a.mode == "fast" and "onclass" in methods:
        # This release writes 'onclass_seen' but asks compute_consensus for 'popv_onclass_seen'.
        raise ValueError("popV 0.2.2 fast OnClass writes a different seen-label key from the ensemble. Use retrain or inference for ontology, or use fast without --ontology")
    models = Path(a.trained_models) if a.trained_models else Path("models").resolve()
    if "celltypist" in methods:
        # Model.load checks this catalog even for an absolute model path. Use
        # the real locally trained classifier to prevent an unrelated download.
        celltypist.models.models_path = str(models)
    if a.mode != "retrain":
        required = ["scvi/model.pt"]
        if a.mode == "inference":
            required.extend(["scanvi/model.pt", "OnClass.npz"])
        files = {"svm":"svm_classifier.pkl", "rf":"rf_classifier.pkl", "celltypist":"celltypist.pkl",
                 "knn_on_scvi":"scvi_knn_classifier.pkl", "scanvi":"scanvi/model.pt", "onclass":"OnClass.npz"}
        required.extend(files[m] for m in methods if m in files)
        if ontology:
            required.append("obo_dag.pkl")
        require_files(models, list(dict.fromkeys(required)))
    q = anndata.read_h5ad(a.query)
    ref = anndata.read_h5ad(a.reference) if a.reference and a.mode != "fast" else None
    for adata, keys in [(q,[a.query_batch]), (ref,[a.reference_label,a.reference_batch])]:
        if adata is None:
            continue
        if not adata.obs_names.is_unique or not adata.var_names.is_unique:
            raise ValueError("Use unique cell and feature identifiers in each H5AD")
        if not adata.n_obs or not adata.n_vars:
            raise ValueError("The H5AD contains no cells or no features")
        if any(k and (k not in adata.obs or adata.obs[k].isna().any()) for k in keys):
            raise ValueError("A specified obs column is absent or contains missing labels. Check label and batch settings")
    if ref is not None and len(ref.obs_names.intersection(q.obs_names)):
        raise ValueError("Give reference and query cells distinct identifiers before concatenation")
    if a.query_layer and a.query_layer not in q.layers:
        raise ValueError("The query count layer is absent. Inspect query.layers and correct --query-layer")
    with tempfile.TemporaryDirectory() as tmp:
        # In 0.2.2 'with open(self.cl_obo_file) if self.cl_obo_file else True'
        # attempts 'with True' for False. Only an existence check occurs during preprocessing.
        folder = ontology or Path(tmp)
        if ontology is None:
            (folder / "cl.obo").touch()
        prep = popv.preprocessing.Process_Query(q,ref,ref_labels_key=a.reference_label,
            ref_batch_key=a.reference_batch,query_batch_key=a.query_batch,query_layers_key=a.query_layer,
            prediction_mode=a.mode,cl_obo_folder=str(folder)+os.sep,n_samples_per_label=a.cells_per_label,
            save_path_trained_models=str(models),hvg=a.hvg or None,use_gpu=False,
            compute_embedding=a.embedding=="true",return_probabilities=True)
    data = prep.adata
    if ontology is None:
        for key in ("_cl_obo_file","_cl_ontology_file","_nlp_emb_file"):
            data.uns[key] = False
    if not (data.obs["_dataset"] == "query").any():
        raise ValueError("No query cells passed the release's batch and raw-count filters")
    kwargs = {}
    if a.epochs:
        kwargs["knn_on_scvi"] = {"max_epochs": a.epochs}
        kwargs["scanvi"] = {"n_epochs_unsupervised":a.epochs,"n_epochs_semisupervised":a.epochs}
    if a.onclass_epochs:
        kwargs["onclass"] = {"max_iter":a.onclass_epochs}
    kwargs["celltypist"] = {"method_dict":{"n_jobs":a.cores}}
    kwargs["rf"] = {"classifier_dict":{"n_jobs":a.cores}}
    popv.annotation.annotate_data(data,methods=list(methods),methods_kwargs=kwargs,save_path=None)
    keys = list(data.uns["prediction_keys"])
    seen = list(data.uns["prediction_keys_seen"])
    if len(keys) != len(methods) or len(seen) != len(keys):
        raise RuntimeError("The release returned incomplete method keys")
    predictions = data.obs.loc[data.obs["_dataset"]=="query"]
    consensus = ["popv_prediction","popv_prediction_score","popv_majority_vote_prediction","popv_majority_vote_score"]
    if ontology:
        consensus += ["popv_parent","popv_prediction_depth","popv_prediction_onclass_relative_depth"]
    for key in keys+seen+consensus:
        if key not in predictions or predictions[key].isna().all():
            raise RuntimeError("A requested prediction or summary column is missing from the release")
    optional = [k+"_probabilities" for k in keys+seen if k+"_probabilities" in predictions]
    selected = list(dict.fromkeys(keys+seen+consensus+optional))
    predictions[selected].to_csv("predictions.tsv",sep="\t",index_label="cell_id",na_rep="NA")
    status = pd.DataFrame({"cell_id":q.obs_names, "status":np.where(q.obs_names.isin(predictions.index),"annotated","filtered")})
    status.to_csv("query-status.tsv",sep="\t",index=False)
    removed = len(status)-len(predictions)
    if removed:
        notes.append(f"The release filtered {removed} query cells. Inspect query-status.tsv, raw counts and batch sizes before downstream use.")
    if predictions[keys+seen].isna().any().any():
        notes.append("Some individual method labels are missing. Inspect predictions.tsv before using consensus scores.")
    with open("methods.tsv","w",newline="") as f:
        writer=csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(["order","method","prediction_key","seen_prediction_key","status"])
        writer.writerows((i,m,k,s,"completed") for i,(m,k,s) in enumerate(zip(methods,keys,seen),1))
        writer.writerows(("",m,"","","skipped-ontology-disabled") for m in omitted)
    with open("runtime.tsv","w") as f:
        f.write("package\tversion\n")
        for package in ("popv","scanpy","anndata","scvi-tools","scikit-learn","torch","onclass","celltypist"):
            f.write(package+"\t"+metadata.version(package)+"\n")
    Path("warnings.txt").write_text("\n".join(notes))


if __name__=="__main__":
    try:
        with tempfile.TemporaryDirectory(prefix="popv-celltypist-") as cache:
            os.environ["CELLTYPIST_FOLDER"] = cache
            run(parse())
    except (Unavailable, ImportError, metadata.PackageNotFoundError) as e:
        traceback.print_exc()
        message=str(e) if isinstance(e,Unavailable) else "Install the complete compatible popV 0.2.2 Python environment. Inspect the import failure in caller.log and select --python"
        Path("diagnosis.txt").write_text(message)
        sys.exit(3)
    except Exception as e:
        traceback.print_exc()
        message = str(e) if type(e) is ValueError and e.__traceback__.tb_next.tb_next is None else "The original popV analysis failed. Inspect caller.log for the failing model, raw counts, batch sizes, ontology labels or incompatible model files"
        Path("diagnosis.txt").write_text(message)
        sys.exit(2)
