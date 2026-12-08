"""Run the installed popV 0.2.2 voting functions on three deposited mouse classifier panels."""
from pathlib import Path
import argparse
import importlib.metadata
import json
import os
import pickle
import anndata
import networkx as nx
import numpy as np
import pandas as pd
from popv import _utils,annotation


def main(root):
    assert importlib.metadata.version("popv")=="0.2.2"
    src=root/"source";out=root/"evidence"/"votes";out.mkdir()
    graph=_utils.make_ontology_dag(str(src/"cl.obo"))
    with (out/"obo_dag.pkl").open("wb") as h:pickle.dump(graph,h)
    labels=set();summary={}
    for tissue in ("Spleen","Lung","Bone_Marrow"):
        dest=out/tissue;dest.mkdir()
        full=pd.read_csv(src/(tissue+".tsv"),sep="\t",keep_default_na=False).set_index("cell_id")
        methods=[c for c in full.columns if c.startswith("popv_") and c.endswith("_prediction") and c not in {"popv_prediction","popv_majority_vote_prediction"}]
        assert len(methods)==8 and "popv_onclass_prediction" in methods and full.index.is_unique
        def adata(df):
            a=anndata.AnnData(np.zeros((len(df),0),dtype=np.float32),obs=df[methods].copy())
            a.uns.update(_prediction_mode="inference",_save_path_trained_models=str(out)+"/")
            return a
        a=adata(full)
        annotation.compute_consensus(a,methods)
        a.obs[["popv_majority_vote_prediction","popv_majority_vote_score"]].to_csv(dest/"consensus.tsv",sep="\t",index_label="cell_id")
        # Mark unresolved graph labels explicitly and keep their original plain votes.
        good=full[methods].applymap(lambda x:x in graph and nx.has_path(graph,x,"cell")).all(axis=1)
        full.loc[~good,methods].to_csv(dest/"unresolved.tsv.gz",sep="\t",index_label="cell_id")
        resolved=full.loc[good,methods]
        resolved.to_csv(dest/"resolved.tsv.gz",sep="\t",index_label="cell_id")
        labels.update(resolved.to_numpy().ravel())
        a=adata(resolved)
        annotation.ontology_vote_onclass(a,methods)
        vote=["popv_prediction","popv_prediction_score","popv_prediction_depth","popv_prediction_onclass_relative_depth"]
        a.obs[vote].to_csv(dest/"ontology-vote.tsv",sep="\t",index_label="cell_id")
        for errors in [0,2,7]:
            annotation.ontology_parent_onclass(a,methods,allowed_errors=errors)
            a.obs[["popv_parent"]].to_csv(dest/("parent-"+str(errors)+".tsv"),sep="\t",index_label="cell_id")
        summary[tissue]=dict(all_cells=len(full),resolved_cells=len(resolved),unresolved_cells=int((~good).sum()),methods=methods)
    with (out/"ancestor-order.tsv").open("w") as f:
        f.write("label\tancestor\n")
        for label in sorted(labels):
            for ancestor in nx.descendants(graph,label):f.write(label+"\t"+ancestor+"\n")
    summary["runtime"]={k:importlib.metadata.version(k) for k in ["popv","numpy","pandas","networkx","obonet","anndata"]}
    summary["python_hash_seed"]=os.environ.get("PYTHONHASHSEED")
    (out/"design.json").write_text(json.dumps(summary,indent=2)+"\n")
    print([(k,v.get("resolved_cells")) for k,v in summary.items() if isinstance(v,dict)])

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path)
    main(p.parse_args().root.resolve())
