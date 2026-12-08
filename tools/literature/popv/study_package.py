"""Privately compare the P093 lung tutorial original predictions and portable estimators to Java."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import pickle
import subprocess

import anndata as ad
import networkx as nx
import numpy as np
import pandas as pd
import popv
from popv import annotation as original, _utils
from popv.reproducibility import _accuracy
from export_classifier import export_model, save

EXPERTS={"celltypist":"celltypist-environment","knn_on_bbknn":"bbknn-annoy-small-batches","knn_on_scanorama":"knn_on_scanorama",
         "knn_on_scvi":"knn_on_scvi","onclass":"onclass","rf":"rf","scanvi":"scanvi-python-bool","svm":"svm"}


def tab(path):
    return pd.read_csv(path,sep="\t",keep_default_na=False,dtype=str).set_index("cell_id")


def write(df,path):
    df.to_csv(path,index_label="cell_id",sep="\t",float_format="%.17g")


def run(jar, op, output, **options):
    args=["java","-jar",str(jar),"popv",op]
    for key,value in options.items():args.extend(["--"+key.replace("_","-"),str(value)])
    subprocess.run(args+["--out",str(output)],check=True)


def case(query,jar,dest,ontology,directory,full):
    selected=[m for m in EXPERTS if full or m not in ("celltypist","knn_on_bbknn")]
    cols=[];seen=[];preds=pd.DataFrame(index=query.obs_names)
    for m in selected:
        loc=directory/EXPERTS[m]
        assert json.loads((loc/"receipt.json").read_bytes())["status"]=="PASS"
        x=tab(loc/"predictions.tsv");assert x.index.equals(query.obs_names)
        for c in x:preds[c]=x[c]
        cols.append(x.columns[0]);seen.append(x.columns[1] if m=="onclass" else x.columns[0])
    dst=dest/("eight-sensitivity" if full else "six-baseline");dst.mkdir()
    write(preds,dst/"expert-votes.tsv")
    a=ad.AnnData(obs=preds.copy());a.uns.update({"_prediction_mode":"retrain","_cl_obo_file":str(ontology),"_save_path_trained_models":None})
    original.compute_consensus(a,seen);original.ontology_vote_onclass(a,cols);original.ontology_parent_onclass(a,cols)
    direct=a.obs[[c for c in a.obs if c not in preds.columns]].copy();write(direct,dst/"direct.tsv")
    graph=_utils.make_ontology_dag(str(ontology))
    with (dst/"ancestor-order.tsv").open("w") as f:
        f.write("label\tancestor\n")
        for label in sorted(set(preds[cols].values.ravel())):
            for ancestor in nx.descendants(graph,label):f.write(label+"\t"+ancestor+"\n")
    results={}
    for op in ("consensus","ontology-vote","ontology-parent"):
        kw=dict(predictions=dst/"expert-votes.tsv",methods=",".join(seen if op=="consensus" else cols))
        if op!="consensus":kw.update(ontology=ontology,ancestor_order=dst/"ancestor-order.tsv")
        run(jar,op,dst/op,**kw)
        frame=tab(dst/op/"predictions.tsv");assert frame.index.equals(direct.index)
        errs={}
        for c in frame:
            obs,exp=frame[c],direct[c]
            if c.endswith(("_score","_depth")):errs[c]=int((pd.to_numeric(obs)!=pd.to_numeric(exp)).sum())
            else:errs[c]=int((obs.astype(str)!=exp.astype(str)).sum())
        assert set(frame) and not any(errs.values()),(op,errs)
        results[op]=dict(rows=len(frame),columns=list(frame),mismatches=errs)
    labels=pd.DataFrame(dict(predicted=direct.popv_prediction.astype(str).to_numpy(),truth=query.obs["study_ground_truth"].astype(str).to_numpy()),index=direct.index)
    write(labels,dst/"labels.tsv");run(jar,"evaluate-ontology",dst/"ontology-evaluation",labels=dst/"labels.tsv",ontology=ontology,unknown="report")
    matches=tab(dst/"ontology-evaluation/relationships.tsv")
    valid=np.array([p==t or (p in graph and t in graph) for p,t in labels.values])
    b=ad.AnnData(obs=labels.loc[valid].copy())
    _accuracy._absolute_accuracy(b,"predicted","truth","absolute");_accuracy._ontology_accuracy(b,"predicted","truth",str(ontology),"relationship")
    _accuracy._fine_ontology_sibling_accuracy(b,str(ontology),"predicted","truth","fine_distance")
    for c in ("absolute","relationship","fine_distance"):
        assert list(matches.loc[b.obs_names,c].astype(str))==list(b.obs[c].astype(str)),c
    assert (matches.loc[~valid,"status"]=="UNKNOWN").all()
    write(b.obs,dst/"direct-evaluation.tsv")
    results["evaluate-ontology"]=dict(known_rows=len(b.obs),unknown_rows=int(len(labels)-len(b.obs)),source_agreement=True,summary=matches.relationship.value_counts().to_dict())
    return results


def classifiers(query,categories,jar,dest,rawdir):
    dst=dest/"classifiers";dst.mkdir();features=query.var_names.astype(str).tolist();matrix=query.X
    write(pd.DataFrame(matrix.toarray() if hasattr(matrix,"toarray") else matrix,columns=features,index=query.obs_names),dst/"expression.tsv.gz")
    result={}
    for key,op in [("rf","predict-forest"),("svm","predict-svm")]:
        # These files were trained locally from the released study matrices.
        with (rawdir/key/(key+"_classifier.pkl")).open("rb") as f:model=pickle.load(f)
        codes=model.classes_
        assert all(isinstance(z,(np.integer,int)) and 0<=int(z)<len(categories) for z in codes)
        names=[categories[int(z)] for z in codes]
        portable=export_model(model,features,class_labels=categories);assert portable["classes"]==names
        options=dst/(key+".json.gz");save(portable,options)
        run(jar,op,dst/op,model=options,expression=dst/"expression.tsv.gz")
        java=tab(dst/op/"predictions.tsv");label="popv_"+key+"_prediction";assert java.index.equals(query.obs_names)
        source_labels=np.asarray(categories,dtype=object)[model.predict(matrix).astype(int)]
        recorded=tab(rawdir/key/"predictions.tsv").loc[java.index,label].values
        assert np.array_equal(source_labels,recorded) and np.array_equal(java[label].values,recorded)
        calc=java[["probability:"+s for s in names]].to_numpy(float);expected=model.predict_proba(matrix)
        diff=float(np.max(abs(calc-expected)));assert diff<1e-10,(key,diff)
        assert np.allclose(expected.max(axis=1),java[label+"_probabilities"].astype(float),atol=1e-12,rtol=0)
        result[key]=dict(rows=len(java),classes=len(names),expression_features=len(features),all_estimator_probabilities_checked=int(expected.size),
                         class_codes_explicitly_mapped=True,max_abs_probability_difference=diff,labels_equal=True)
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser()
    for name in ["stage","jar","output"]:p.add_argument(name,type=Path)
    args=p.parse_args();root=args.stage.resolve();dst=args.output.resolve();dst.mkdir()
    assert os.environ.get("PYTHONHASHSEED")=="0" and Path(popv.__file__).resolve()==root/"refs/gitlink/popv/__init__.py"
    data=ad.read_h5ad(root/"private/prepared.h5ad");categories=data.obs["_labels_annotation"].cat.categories.astype(str).tolist()
    query=data[data.obs["_dataset"]=="query"].copy()
    ontology=root/"refs/gitlink/ontology/cl.obo";e=root/"private/experts"
    report=dict(status="PASS",jar_sha256=hashlib.sha256(args.jar.read_bytes()).hexdigest(),ontology_sha256=hashlib.sha256(ontology.read_bytes()).hexdigest(),
                query_cells=len(query),baseline=case(query,args.jar,dst,ontology,e,False),sensitivity=case(query,args.jar,dst,ontology,e,True),
                classifiers=classifiers(query,categories,args.jar,dst,e))
    (dst/"STUDY-PACKAGE.json").write_text(json.dumps(report,indent=2)+"\n")
