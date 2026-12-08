"""Compare packaged OmicsMatic with authentic popV voting and fitted classifier results."""
import argparse
import csv
import json
import hashlib
import math
from pathlib import Path
import subprocess


def table(path):
    with path.open(newline="") as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    ids=[x["cell_id"] for x in rows]
    assert len(ids)==len(set(ids)) and ids
    return rows


def main(root,jar,label):
    root=root.resolve();jar=jar.resolve()
    src=root/"source";ev=root/"evidence";out=ev/label;out.mkdir()
    def run(name,op,**kw):
        dest=out/name
        args=["java","-jar",str(jar),"popv",op,"--out",str(dest)]
        for key,value in kw.items():args+=["--"+key.replace("_","-"),str(value)]
        with (out/(name+".log")).open("w") as f:
            subprocess.run(args,check=True,stdout=f,stderr=subprocess.STDOUT)
        return table(dest/"predictions.tsv")
    result={}
    panels=("binary","regional","original-worker")
    if label=="java-notebook":panels=("notebook",)
    if label=="java-corrected":panels+=("notebook","reduced-folds")
    for panel in panels:
        folder=ev/panel;design=json.loads((folder/"design-summary.json").read_text())
        for kind,op in [("svm","predict-svm"),("rf","predict-forest")]:
            if kind not in design:continue
            actual=run(panel+"-"+kind,op,model=folder/(kind+"-model.json.gz"),expression=folder/"expression.tsv.gz")
            expected=table(folder/(kind+"-reference.tsv"))
            assert [r["cell_id"] for r in actual]==[r["cell_id"] for r in expected]
            key="popv_"+kind+"_prediction";columns=["probability:"+c for c in design[kind]["classes"]]
            assert all(a[key]==b[key] for a,b in zip(actual,expected))
            delta=max(abs(float(a[c])-float(b[c])) for a,b in zip(actual,expected) for c in columns)
            assert math.isfinite(delta) and delta<=1e-10,(kind,panel,delta)
            assert all(abs(float(a[key+"_probabilities"])-max(float(b[c]) for c in columns))<=1e-10 for a,b in zip(actual,expected))
            result[panel+"-"+kind]=dict(cells=len(actual),score_values=len(actual)*len(columns),
                exact_labels=len(actual),max_probability_error=delta,absolute_tolerance=1e-10)
    ref=ev/"votes";design=json.loads((ref/"design.json").read_text())
    for tissue in (() if label=="java-notebook" else ("Spleen","Lung","Bone_Marrow")):
        folder=ref/tissue;m=",".join(design[tissue]["methods"])
        common=dict(predictions=folder/"resolved.tsv.gz",methods=m,ontology=src/"cl.obo",ancestor_order=ref/"ancestor-order.tsv")
        for case,op,args,expect in [
          ("majority","consensus",dict(predictions=src/(tissue+".tsv"),methods=m),"consensus.tsv"),
          ("vote","ontology-vote",common,"ontology-vote.tsv"),
          *[("parent-"+str(k),"ontology-parent",dict(common,allowed_errors=k),"parent-"+str(k)+".tsv") for k in (0,2,7)]]:
            actual=run(tissue+"-"+case,op,**args);expected=table(folder/expect)
            assert actual==expected,(tissue,case,next(((a,b) for a,b in zip(actual,expected) if a!=b),None))
            result[tissue+"-"+case]=dict(rows=len(actual),exact_fields_per_row=len(actual[0])-1)
    with jar.open("rb") as f:digest=hashlib.file_digest(f,"sha256").hexdigest()
    receipt=dict(status="PASS",jar_sha256=digest,source_wheel="popv 0.2.2",taxon="Mus musculus",
        classifier_data="GSE60361 held-out hippocampal cells" if label=="java-notebook" else "GSE60361 cortex training, hippocampal predictions",
        classifier_reference="P093 notebook gitlink 47b42f52, integer-coded sklearn 0.24.2 models" if label=="java-notebook" else "original popV 0.2.2 classes with scikit-learn 0.24.2",
        vote_data="Tabula Muris Senis held-out deposited calls from later models; votes freshly recomputed by popV 0.2.2",
        vote_classifiers=8,graph_input_counts={k:{a:design[k][a] for a in ["all_cells","resolved_cells","unresolved_cells"]} for k in ("Spleen","Lung","Bone_Marrow")},
        cases=result)
    if label=="java-corrected":
        receipt["classifier_reference"]="PyPI 0.2.2 and notebook gitlink 47b42f52 CPU models, plus a sklearn 0.24.2 fold-subset check"
        receipt["classifier_data"]="GSE60361 measured cortex and hippocampal cells, with separate train/query splits per panel"
        subset={k:v for k,v in result.items() if k.startswith(("notebook-","reduced-folds-"))}
        axis=json.loads((ev/"reduced-folds/design-summary.json").read_text())["svm"]["fold_indices"]
        report=dict(status="PASS",jar_sha256=digest,taxon="Mus musculus",cases=subset,explicit_fold_class_indices=axis)
        (out/"NOTEBOOK-CLASSIFIERS.json").write_text(json.dumps(report,indent=2)+"\n")
    (out/"NATIVE-COMPARISON.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("PASS",len(result),"profiles",digest)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("jar",type=Path);p.add_argument("label",choices=["java-initial","java-final","java-notebook","java-corrected"])
    a=p.parse_args();main(a.root,a.jar,a.label)
