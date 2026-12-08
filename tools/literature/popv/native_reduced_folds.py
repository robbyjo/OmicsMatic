"""Exercise sklearn 0.24.2 fold-local class axes on held-out mouse cells."""
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.calibration import CalibratedClassifierCV
from sklearn.svm import LinearSVC
import sklearn
from export_classifier import export_model,save

assert sklearn.__version__=="0.24.2"
root=Path(sys.argv[1]);src=root/"evidence/regional";out=root/"evidence/reduced-folds";out.mkdir()
frame=pd.read_csv(src/"expression.tsv.gz",sep="\t",index_col="cell_id",float_precision="round_trip")
cell_type=pd.read_csv(src/"design.tsv",sep="\t",index_col="cell_id").loc[frame.index,"cell_class"]
axis=["microglia","unassigned","oligodendrocytes","interneurons","pyramidal neuron"]
labels=pd.Categorical(cell_type,categories=axis)
assert np.all(labels.codes>=0)
query=(cell_type.groupby(cell_type).cumcount()%4==0).to_numpy()
x=sparse.csr_matrix(frame.to_numpy(dtype=np.float32));y=labels.codes[~query]
row=np.arange(len(y))
splits=[(np.flatnonzero((row%3!=i)&np.isin(y,allowed)),np.flatnonzero(row%3==i))
        for i,allowed in enumerate([[2,3,4],[0,4],[0,2,3,4]])]
model=CalibratedClassifierCV(LinearSVC(C=1,max_iter=5000,class_weight="balanced",random_state=719),cv=splits)
model.fit(x[~query],y)
portable=export_model(model,list(frame.columns),class_labels=axis)
assert [f['class_indices'] for f in portable['folds']]==[[1,2,3],[0],[0,1,2,3]]
save(portable,out/"svm-model.json.gz")
p=model.predict_proba(x[query]);names=np.array(portable["classes"])
assert np.array_equal(names[p.argmax(axis=1)],np.array(axis)[model.predict(x[query])])
expected=pd.DataFrame(p,index=frame.index[query],columns=["probability:"+c for c in names])
expected.insert(0,"popv_svm_prediction",names[p.argmax(axis=1)])
expected.to_csv(out/"svm-reference.tsv",index_label="cell_id",sep="\t",float_format="%.17g")
frame.loc[query].to_csv(out/"expression.tsv.gz",index_label="cell_id",sep="\t",float_format="%.17g")
(out/"design-summary.json").write_text(json.dumps({"svm":{"classes":names.tolist(),"fold_indices":[f["class_indices"] for f in portable["folds"]],"query_cells":int(query.sum()),"features":len(frame.columns)}})+"\n")
print("Qualified sklearn reduced folds",int(query.sum()),[len(f["class_indices"]) for f in portable["folds"]])
