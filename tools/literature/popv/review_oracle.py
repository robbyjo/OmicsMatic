"""Run the original 0.2.2 metrics on deposited, strictly held-out mouse predictions."""
import csv
import json
import sys
import types
from collections import Counter
from pathlib import Path

import h5py
import pandas as pd


def values(group,key):
    data=group[key]
    if isinstance(data,h5py.Group):
        codes=data["codes"][:]
        assert (codes>=0).all()
        return data["categories"].asstr()[:][codes]
    return data.asstr()[:]


def oracle(root):
    vendor=root/"work/vendor"
    sys.path.insert(0,str(vendor))
    # These original functions only import NumPy, NetworkX and obonet. Keep
    # unrelated neural-network annotation dependencies outside the evaluation.
    package=types.ModuleType("popv");package.__path__=[str(vendor/"popv")]
    sys.modules["popv"]=package
    from anndata import AnnData
    import numpy as np
    def container(frame):
        return AnnData(X=np.empty((len(frame),0),dtype="float32"),obs=frame.copy())
    from popv import _utils
    from popv.reproducibility import _accuracy as upstream
    import networkx as nx

    obo=root/"refs/cl.obo"
    dag=_utils.make_ontology_dag(str(obo))
    results=[];organs={}
    for file in sorted((root/"refs").glob("*/minified_ref_adata.h5ad")):
        organ=file.parent.name
        pred=pd.read_csv(file.parent/"predictions.csv",keep_default_na=False).set_index("index")
        with h5py.File(file) as f:
            axes=f["obs"];index=values(axes,axes.attrs["_index"]);assert len(index)==len(set(index))
            pos=pd.Index(index).get_indexer(pred.index)
            assert min(pos)>=0 and pred.index.is_unique and set(values(axes,"organism")[pos])=={"Mus musculus"}
            assert set(values(axes,"_dataset")[pos])=={"query"} and set(values(axes,"_labels_annotation")[pos])=={"unassigned"}
            truth=values(axes,"cell_type")[pos]
            assert (truth==values(axes,"_reference_labels_annotation")[pos]).all()
        methods=[k for k in pred if k.endswith("_prediction") or k in ("popv_prediction","popv_parent")]
        assert len(methods)==11
        folder=root/"work"/organ;folder.mkdir(exist_ok=True)
        v=pred.copy();v["truth"]=truth;v.to_csv(folder/"predictions-and-truth.tsv",sep="\t",index_label="cell_id")
        lines=json.loads((file.parent/"accuracies.json").read_text())["query_accuracy"].splitlines()
        methods_card=[x.strip() for x in lines[0].strip("|").split("|")][2:]
        card={m:("popv_prediction" if m.lower()=="consensus prediction" else "popv_"+m.strip().lower().replace(" ","_")+"_prediction") for m in methods_card}
        checks=0
        for line in lines[2:]:
            label,n,*fields=[x.strip() for x in line.strip("|").split("|")];t=truth==label
            assert sum(t)==int(n)
            for label_key,reported in zip(card.values(),fields):
                called=pred[label_key].to_numpy()==label
                num=2*sum(called&t);den=sum(called)+sum(t);calculated=num/den if den else 0
                assert abs(calculated-float(reported))<=.005000001
                checks+=1
        for method in methods:
            results.extend((organ+"|"+cell+"|"+method,organ,method,p,t) for cell,p,t in zip(pred.index,pred[method],truth))
        organs[organ]=dict(heldout_cells=len(pred),labels=len(set(truth)),methods=methods,source_model_card_f1_fields=checks)
    frame=pd.DataFrame(results,columns=["cell_id","organ","method","predicted","truth"]).set_index("cell_id")
    assert frame.index.is_unique
    frame[["predicted","truth"]].to_csv(root/"labels.tsv",sep="\t")
    valid=(frame.predicted==frame.truth)|(frame.predicted.isin(dag)&frame.truth.isin(dag))
    assert not frame.predicted.eq("").any() and not frame.truth.eq("").any()
    connected={term:i for i,part in enumerate(nx.weakly_connected_components(dag)) for term in part}
    both=frame.predicted.isin(dag)&frame.truth.isin(dag)
    complete=valid&(~both|(frame.predicted.map(connected)==frame.truth.map(connected)))
    obj=container(frame)
    frame["absolute"]=upstream._absolute_accuracy(obj,"predicted","truth")
    known=container(frame[valid])
    upstream._ontology_accuracy(known,"predicted","truth",str(obo),save_key="relationship")
    obj=container(frame[complete])
    upstream._fine_ontology_sibling_accuracy(obj,str(obo),"predicted","truth",save_key="fine_distance")
    frame["relationship"]=known.obs["relationship"].reindex(frame.index).fillna("NA")
    frame["fine_distance"]=obj.obs["fine_distance"].astype(str).reindex(frame.index).fillna("NA")
    frame["status"]="OK";frame.loc[~valid,"status"]="UNKNOWN";frame.loc[valid&~complete,"status"]="DISCONNECTED"
    frame.loc[~both&(frame.predicted==frame.truth),"status"]="EXACT_OUTSIDE_ONTOLOGY"
    frame.to_csv(root/"oracle.tsv.gz",sep="\t")
    source=dict(status="PASS",organ_metrics=organs,ontology=dict(nodes=len(dag),isa_edges=dag.number_of_edges()),
        version="0.2.2",model_release="0.6.0",rows=len(frame),pair_classes=frame.relationship.value_counts().to_dict(),
        fine_distances=frame.fine_distance.value_counts().to_dict(),status_counts=frame.status.value_counts().to_dict(),
        hierarchy=dict(multiparent_terms=sum(dag.out_degree(x)>1 for x in dag),unmatched_or_missing=int((~complete).sum())))
    (root/"source-summary.json").write_text(json.dumps(source,indent=2)+"\n")


if __name__=="__main__":
    oracle(Path(sys.argv[1]).resolve())
