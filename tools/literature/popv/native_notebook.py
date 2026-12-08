"""Validate the notebook's integer-category model coding on measured mouse expression."""
import importlib
import json
from pathlib import Path
import pickle
import sys
import numpy as np
import pandas as pd
import anndata
from scipy import sparse
from export_classifier import export_model,save

root=Path(sys.argv[1]).resolve();snapshot=Path(sys.argv[2]).resolve()
sys.path.insert(0,str(snapshot))
import popv
assert Path(popv.__file__).resolve().is_relative_to(snapshot)
popv.settings.cuml=False
src=root/"evidence/regional"
out=root/"evidence/notebook";out.mkdir()
frame=pd.read_csv(src/"expression.tsv.gz",sep="\t",index_col="cell_id",float_precision="round_trip")
design=pd.read_csv(src/"design.tsv",sep="\t",index_col="cell_id").loc[frame.index]
categories=["microglia","unassigned","oligodendrocytes","interneurons","pyramidal neuron"]
obs=pd.DataFrame(index=frame.index)
obs["_labels_annotation"]=pd.Categorical(design["cell_class"],categories=categories)
query=obs.groupby("_labels_annotation",observed=True).cumcount().to_numpy()%3==0
obs["_ref_subsample"]=~query
adata=anndata.AnnData(sparse.csr_matrix(frame.to_numpy(dtype=np.float32)),obs=obs,var=pd.DataFrame(index=frame.columns),dtype=np.float32)
adata.uns.update(_prediction_mode="retrain",_return_probabilities=True,_save_path_trained_models=str(out)+"/")
# Keep an unrepresented level on the fitted categorical axis to test nonconsecutive codes.
meta={}
for kind in ("rf","svm"):
    np.random.seed(719)
    method=getattr(importlib.import_module("popv.algorithms._"+kind),kind.upper())()
    method.predict(adata)
    with (out/(kind+"_classifier.pkl")).open("rb") as f:model=pickle.load(f)
    labels=[categories[i] for i in model.classes_]
    assert list(model.classes_)==[0,2,3,4]
    p=model.predict_proba(adata.X[query])
    expected_labels=np.asarray(labels)[p.argmax(axis=1)]
    key=method.result_key
    assert np.array_equal(expected_labels,np.asarray(adata.obs.loc[query,key]))
    assert np.allclose(p.max(axis=1),adata.obs.loc[query,key+"_probabilities"].to_numpy(dtype=float),atol=1e-14,rtol=0)
    expected=pd.DataFrame(p,index=frame.index[query],columns=["probability:"+c for c in labels])
    expected.insert(0,key,expected_labels)
    expected.to_csv(out/(kind+"-reference.tsv"),index_label="cell_id",sep="\t",float_format="%.17g")
    save(export_model(model,list(frame.columns),class_labels=categories),out/(kind+"-model.json.gz"))
    meta[kind]=dict(classes=labels,features=len(frame.columns),query_cells=int(query.sum()),training_cells=int((~query).sum()),
                    category_axis=categories,class_codes=[int(x) for x in model.classes_])
frame.loc[query].to_csv(out/"expression.tsv.gz",index_label="cell_id",sep="\t",float_format="%.17g")
(out/"design-summary.json").write_text(json.dumps(meta,indent=2)+"\n")
print("Notebook models recovered with original category codes:",meta["rf"]["class_codes"])
