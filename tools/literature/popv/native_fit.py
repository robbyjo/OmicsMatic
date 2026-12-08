"""Fit the released popV SVM and RF on measured mouse cortex cells and test hippocampal cells."""
import importlib.util
import json
from pathlib import Path
import pickle
import sys
import anndata
import numpy as np
import pandas as pd
from scipy import sparse
import sklearn
from export_classifier import export_model,save

root=Path(sys.argv[1]).resolve()
src=root/"source"
package=root/"packages/popv/algorithms"
out=root/"evidence"
assert sklearn.__version__=="0.24.2" and anndata.__version__=="0.8.0"


def source_class(name):
    spec=importlib.util.spec_from_file_location(name,package/("_"+name+".py"))
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return getattr(module,name.upper())


meta=pd.read_csv(src/"cells.tsv",sep="\t").set_index("cell_id")
expr=pd.read_csv(src/"GSE60361_C1-3005-Expression.txt.gz",sep="\t",index_col=0)
assert not expr.columns.duplicated().any() and set(expr.columns)==set(meta.index)
# Include every measured row in library totals, then select unambiguous gene symbols.
counts=expr.to_numpy(dtype=np.float64)
exposure=counts.sum(axis=0)
assert np.all(exposure>0)
labels=meta.loc[expr.columns,"level1class"].replace({"pyramidal SS":"pyramidal neuron","pyramidal CA1":"pyramidal neuron"})
tissue=meta.loc[expr.columns,"tissue"]
valid=~expr.index.duplicated(keep=False)
genes=expr.index[valid].to_numpy()
matrix=np.log1p(counts[valid,:].T*(1e4/exposure[:,None])).astype(np.float32)
del expr,counts
for panel,classes in [
    ("binary",["interneurons","oligodendrocytes"]),
    ("regional",["interneurons","oligodendrocytes","microglia","pyramidal neuron"])]:
    dest=out/panel;dest.mkdir()
    keep=labels.isin(classes).to_numpy()
    train=tissue[keep].to_numpy()=="sscortex";query=tissue[keep].to_numpy()=="ca1hippocampus"
    assert np.all(train^query)
    Y=labels[keep].to_numpy();X=matrix[keep]
    # Fit feature selection exclusively on the training cortex cells.
    rank=np.argsort(-X[train].var(axis=0,dtype=np.float64),kind="mergesort")[:256]
    features=genes[rank].tolist(); X=X[:,rank]
    obs=pd.DataFrame({"_labels_annotation":Y,"_ref_subsample":train},index=labels[keep].index)
    data=anndata.AnnData(sparse.csr_matrix(X),obs=obs,var=pd.DataFrame(index=features),dtype=np.float32)
    data.uns.update(_prediction_mode="retrain",_return_probabilities=True,_save_path_trained_models=str(dest)+"/")
    pd.DataFrame(X[query].astype(np.float64),index=data.obs.index[query],columns=features).to_csv(
        dest/"expression.tsv.gz",index_label="cell_id",sep="\t",float_format="%.17g")
    pd.DataFrame({"cell_id":data.obs.index,"tissue":tissue[keep].to_numpy(),"cell_class":Y}).to_csv(dest/"design.tsv",sep="\t",index=False)
    result={}
    for name in ["rf","svm"]:
        np.random.seed(719)
        method=source_class(name)()
        method.predict(data)
        with (dest/(name+"_classifier.pkl")).open("rb") as f:model=pickle.load(f)
        p=model.predict_proba(data.X[query])
        pred=data.obs[method.result_key].to_numpy()[query]
        assert np.array_equal(pred,model.classes_[np.argmax(p,axis=1)])
        assert np.array_equal(data.obs[method.result_key+"_probabilities"].to_numpy()[query],np.max(p,axis=1))
        calls=pd.DataFrame(p,index=data.obs.index[query],columns=["probability:"+c for c in model.classes_])
        calls.insert(0,method.result_key,pred)
        calls.to_csv(dest/(name+"-reference.tsv"),sep="\t",index_label="cell_id",float_format="%.17g")
        save(export_model(model,features),dest/(name+"-model.json.gz"))
        result[name]=dict(query_cells=int(sum(query)),train_cells=int(sum(train)),classes=model.classes_.tolist(),features=len(features))
    (dest/"design-summary.json").write_text(json.dumps(result,indent=2)+"\n")
    print(panel,len(Y),int(sum(query)),flush=True)
