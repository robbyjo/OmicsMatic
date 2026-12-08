"""Verify trusted, freshly fitted popV models against the original pipeline's query table."""
import json
from pathlib import Path
import pickle
import sys
import numpy as np
import pandas as pd
from scipy import sparse
from export_classifier import export_model,save

original=Path(sys.argv[1]).resolve()
out=Path(sys.argv[2]).resolve()
out.mkdir()
frame=pd.read_csv(original/"mouse-original-query-X.tsv",sep="\t",index_col="cell_id",float_precision="round_trip")
obs=pd.read_csv(original/"query.tsv",sep="\t",index_col="cell_id",float_precision="round_trip").loc[frame.index]
matrix=sparse.csr_matrix(frame.astype(np.float32).to_numpy())
pd.DataFrame(matrix.toarray().astype(np.float64),index=frame.index,columns=frame.columns).to_csv(
    out/"expression.tsv.gz",sep="\t",index_label="cell_id",float_format="%.17g")
design={}
for kind in ("rf","svm"):
    with (original/"models"/(kind+"_classifier.pkl")).open("rb") as f:
        model=pickle.load(f)
    p=model.predict_proba(matrix)
    key="popv_"+kind+"_prediction"
    assert np.array_equal(model.classes_[np.argmax(p,axis=1)],obs[key].to_numpy())
    delta=float(np.max(np.abs(p.max(axis=1)-obs[key+"_probabilities"].to_numpy())))
    assert delta<1e-10,(kind,delta)
    expected=pd.DataFrame(p,index=frame.index,columns=["probability:"+c for c in model.classes_])
    expected.insert(0,key,obs[key])
    expected.to_csv(out/(kind+"-reference.tsv"),index_label="cell_id",sep="\t",float_format="%.17g")
    save(export_model(model,list(frame.columns)),out/(kind+"-model.json.gz"))
    design[kind]={"classes":model.classes_.tolist(),"features":len(frame.columns),"query_cells":len(frame),"upstream_max_score_difference":delta}
(out/"design-summary.json").write_text(json.dumps(design,indent=2)+"\n")
print("Original fits reproduced",len(frame),"query cells")
