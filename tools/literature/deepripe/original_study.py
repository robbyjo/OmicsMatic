"""Independently compare upstream eCLIP heads with the finite published SpliTWAS variant panels."""
import argparse
import csv
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path

PANEL_SHA = "f31a8d0f8d8ca55c643033323ba6ce3cb5eab53aee1053560e6f64a69c760e39"
TABLE_SHA = "3a9b80b1cea53d0c1b3138ea740b6f1b31c728dca7225aae065b6e92f0492691"


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as stream:
        for b in iter(lambda:stream.read(1024*1024),b""):h.update(b)
    return h.hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for x in ["panel","table","release","models","out"]:
        p.add_argument("--"+x,type=Path,required=True)
    a=p.parse_args()
    if sha(a.panel)!=PANEL_SHA or sha(a.table)!=TABLE_SHA:
        raise ValueError("This verifier requires the published-study panel and allele table with their exact pinned identities.")
    import numpy as np
    from keras.models import load_model
    import keras.backend as K
    content=json.loads(a.panel.read_text()); release=json.loads(a.release.read_text())
    expected={}
    for v in csv.DictReader(a.table.open(),delimiter="\t"):
        key=(v["cohort"]+"|"+v["study_variant"],v["model"],v["RBP"])
        if key in expected:raise ValueError("Repeated published key")
        expected[key]=(float(v["Ref_score"]),float(v["Alt_Score"]))
    groups=Counter(); selected=[]; comp=str.maketrans("ACGT","TGCA")
    for v in content["variants"]:
        fw=v["sequence"];ref=fw[99]
        if ref!=v["reference"] or ref not in (v["allele1"],v["allele2"]):raise ValueError("Genomic allele mismatch")
        if v["strand"]=="-": seq=fw.translate(comp)[::-1];center=100;effective=v["allele2"].translate(comp)
        else:seq=fw;center=99;effective=v["allele2"]
        if effective not in (v["allele1"],v["allele2"]):
            groups["outside_observed_pair"]+=1
            continue
        other=seq[:center]+v["allele2"]+seq[center+1:]
        kind="unchanged" if effective==ref else "observed_alternate"
        groups[kind]+=1
        selected.append((v["id"],kind,seq,other))
    if dict(groups)!={"observed_alternate":174,"unchanged":83,"outside_observed_pair":181}:raise ValueError("Unexpected study selection")
    a.out.mkdir(parents=True,exist_ok=False)
    results=defaultdict(lambda: {"rows":0,"probabilities":0,"above_1e_5":0,"max_absolute_probability_difference":0.0,"max_absolute_noop_delta":0.0})
    states=sorted(set(v[1] for v in selected))
    with (a.out/"scores.tsv").open("w") as f:
        writer=csv.writer(f,delimiter="\t",lineterminator="\n");writer.writerow(["id","comparison","model","RBP","ref_score","alt_score","delta"])
        for key,labels in content["channels"].items():
            m=release["models"][key];model_file=a.models/m["filename"]
            if sha(model_file)!=m["sha256"]:raise ValueError("Unverified original HDF5")
            original=load_model(str(model_file),compile=False)
            channels=np.asarray([ord(c) for c in "ACGT"])
            # Keep separate batch ordering from the packaged worker; audit the complete output by key.
            for kind in states:
                part=[v for v in selected if v[1]==kind]
                both=[s for _,_,x,y in part for s in (x,y)]
                values=np.asarray([list(s.encode("ascii")) for s in both])
                enc=(values[:,:,None]==channels[None,None,:]).astype(np.int64)
                pred=original.predict([enc,np.full((len(both),250,4),.25)],batch_size=8)
                for index,(vid,_,_,_) in enumerate(part):
                    for j,label in enumerate(labels):
                        x,y=pred[index*2,j],pred[index*2+1,j]
                        if kind=="unchanged" and abs(float(y-x))>1e-6:raise ValueError("Reference-only predictions differ beyond float32 tolerance")
                        aa,bb=expected[vid,key,label];err=max(abs(float(x)-aa),abs(float(y)-bb))
                        o=results[kind]
                        if kind=="unchanged":o["max_absolute_noop_delta"]=max(o["max_absolute_noop_delta"],abs(float(y-x)))
                        o["rows"]+=1;o["probabilities"]+=2;o["above_1e_5"]+=int(abs(float(x)-aa)>1e-5)+int(abs(float(y)-bb)>1e-5)
                        o["max_absolute_probability_difference"]=max(o["max_absolute_probability_difference"],err)
                        writer.writerow([vid,kind,key,label,format(x,".17g"),format(y,".17g"),format(y-x,".17g")])
            K.clear_session()
    if any(x["above_1e_5"] for x in results.values()):raise ValueError("Original study numerical comparison exceeded tolerance")
    report={"status":"PASS","published_score_rows":len(expected),"source_variant_cases":dict(groups),"outcomes":dict(results),
            "models":len(content["channels"]),"source_channels":sum(map(len,content["channels"].values())),
            "scope":"Only observed natural changes and unchanged reference inputs were computed. The released table retains the other historical cases."}
    (a.out/"aggregate.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
