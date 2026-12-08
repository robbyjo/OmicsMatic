"""Run the public nonhuman test panel against the normal application entry point."""
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

PROFILES = {"classical":("retrain","rf,svm"),"seven":("retrain","knn_on_scvi,scanvi,rf,svm,knn_on_scanorama,knn_on_bbknn,celltypist"),
    "fast":("fast","knn_on_scvi,scanvi,svm,rf,celltypist"),"inference":("inference","rf,svm"),
    "ontology":("retrain","rf,svm,onclass"),
    "all":("retrain","celltypist,knn_on_bbknn,knn_on_scanorama,knn_on_scvi,onclass,rf,scanvi,svm"),
    "plain-default":("retrain","celltypist,knn_on_bbknn,knn_on_scanorama,knn_on_scvi,rf,scanvi,svm")}

def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))

def digest(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def args(root,name,jar,prefix):
    mode,methods=PROFILES[name]
    cmd=["java","-jar",str(jar),"popv","original","--query",str(root/"mouse-query.h5ad"),
         "--query-batch","tissue","--mode",mode,"--methods",methods,"--cells-per-label","80","--seed","13",
         "--cores","1","--epochs","2","--onclass-epochs","2","--python",str(prefix/"bin/python")]
    if mode!="fast":
        cmd+=["--reference",str(root/"mouse-reference.h5ad"),"--reference-label","cell_type","--reference-batch","tissue"]
    if mode=="retrain":
        cmd+=["--hvg","320"]
    else:
        cmd+=["--trained-models",str(root/("direct-seven/models" if mode=="fast" else "co-trained-models"))]
    if name in ("ontology","all"):cmd+=["--ontology",str(prefix/"ontology")]
    if name in ("all","plain-default"):
        idx=cmd.index("--methods")
        del cmd[idx:idx+2]
    return cmd

def compare(root,name,out):
    direct=root/("direct-"+name)
    source={r["cell_id"]:r for r in read(direct/"query.tsv")}
    actual={r["cell_id"]:r for r in read(out/"predictions.tsv")}
    truth={r["cell_id"]:r["cell_type"] for r in read(root/"mouse-query-truth.tsv")}
    assert source.keys()==actual.keys()==truth.keys()
    orders=read(direct/"method-keys.tsv")
    methods=read(out/"methods.tsv")
    used=[m for m in methods if m["status"]=="completed"]
    skipped=[m["method"] for m in methods if m["status"]!="completed"]
    assert skipped==(["onclass"] if name=="plain-default" else [])
    assert [m["method"] for m in used]==PROFILES[name][1].split(",")
    assert [(m["prediction_key"],m["seen_prediction_key"]) for m in used]==[(m["prediction_key"],m["seen_prediction_key"]) for m in orders]
    maximum=0
    metrics={}
    for k in next(iter(actual.values())):
        if k=="cell_id":continue
        a=[actual[i][k] for i in source]
        b=[source[i][k] for i in source]
        if k.endswith(("_probabilities","_score","_depth")):
            errors=[abs(float(x)-float(y)) for x,y in zip(a,b)]
            maximum=max(maximum,max(errors))
            assert all(delta<1e-6 for delta in errors),(name,k,max(errors))
        else:
            assert a==b,(name,k,sum(x!=y for x,y in zip(a,b)))
            metrics[k]=dict(identical=len(a),matched_original_cell_class=sum(actual[i][k]==truth[i] for i in truth))
    assert all(r["status"]=="annotated" for r in read(out/"query-status.tsv"))
    out_info=dict(mode=PROFILES[name][0],samples=len(actual),methods=methods,comparison_columns=len(next(iter(actual.values())))-1,
                  maximum_numeric_delta=maximum,labels=metrics,completed_methods=[m["method"] for m in used],skipped_methods=skipped)
    if "popv_onclass_seen" in next(iter(actual.values())):
        out_info["onclass_regular_seen_disagreements"]=sum(v["popv_onclass_prediction"]!=v["popv_onclass_seen"] for v in actual.values())
    return out_info

def main(root,jar,stage):
    jar=jar.resolve();prefix=Path.home()/".local/opt/omicsmatic/popv/0.2.2"
    stage.mkdir(exist_ok=True)
    def profile(name):
        out=stage/name
        if not out.exists():
            with (stage/(name+".log")).open("w") as log:
                subprocess.run(args(root,name,jar,prefix)+["--out",str(out)],stdout=log,stderr=subprocess.STDOUT,check=True)
        return name,compare(root,name,out)
    names=sys.argv[4:] or list(PROFILES)
    with ThreadPoolExecutor(3) as pool:
        reports=dict(pool.map(profile,names))
    result=dict(status="PASS",source_release="0.2.2",jar_sha256=digest(jar),species="Mus musculus",
        accession="GSE60361",reference_tissue="somatosensory cortex",query_tissue="hippocampal CA1",
        reference_cells=320,query_cells=134,unique_genes=19968,excluded_duplicate_gene_rows=4,profiles=reports)
    (stage/"ORIGINAL-COMPARISON.json").write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__":main(*map(Path,sys.argv[1:4]))
