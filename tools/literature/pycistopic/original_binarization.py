"""Exercise original pycisTopic 2.0a0 threshold choices and compare its selected features to the packaged commands."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace


def matrices():
    import numpy as np
    import pandas as pd
    rs=np.random.RandomState(8519)
    topics=["Topic1","Topic2","Topic3"]
    rscores=rs.gamma(1.4,1,size=(36,3));cscores=rs.gamma(1.1,1,size=(25,3))
    rscores[:9,0]=[0,0,0.2,0.2,1.3,1.3,6,6,6]
    cscores[2:5,:]=cscores[0,:]
    reg=pd.DataFrame(rscores/rscores.sum(axis=0),columns=topics,
                     index=[f"chr1:{i*100}-{i*100+60}" for i in range(len(rscores))])
    cell=pd.DataFrame(cscores/cscores.sum(axis=1,keepdims=True),columns=topics,
                      index=[f"cell{i:02d}" for i in range(len(cscores))])
    return reg,cell


def case_list():
    for target in ("region","cell"):
        for method in ("otsu","yen","li","ntop"):
            for smooth in (False,True):
                yield f"{target}-{method}-{int(smooth)}",target,method,smooth,5,100
    yield "ties-at-third-rank","region","ntop",False,2,100
    yield "ntop-zero","region","ntop",False,0,100
    yield "last-valid-rank","cell","ntop",False,24,100
    yield "otsu-11-bins","cell","otsu",True,5,11
    yield "yen-30-bins","region","yen",False,5,30


def original(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd
    from pycisTopic.topic_binarization import binarize_topics
    out.mkdir(parents=True,exist_ok=False)
    regions,cells=matrices()
    for target,frame in [("region",regions),("cell",cells)]:
        frame.to_csv(out/(target+".tsv"),sep="\t",index_label=target,float_format="%.17g")
    reference={}
    for name,target,method,smooth,ntop,bins in case_list():
        model=SimpleNamespace(topic_region=regions,cell_topic=cells.T,topic_ass=pd.DataFrame(index=range(3)))
        obj=SimpleNamespace(selected_model=model)
        plt.close("all")
        sets=binarize_topics(obj,target=target,method=method,smooth_topics=smooth,ntop=ntop,nbins=bins,plot=True,num_columns=3)
        # Read the actual cutoffs rendered by upstream. This avoids deriving a threshold from selected rows.
        lines=[ax.get_lines() for ax in plt.gcf().axes]
        assert len(lines)==3 and all(len(l)==1 for l in lines)
        answers={}
        for i,(topic,data) in enumerate(sets.items()):
            pos=lines[i][0].get_xdata()
            assert pos[0]==pos[1] and list(data)==[topic]
            answers[topic]={"threshold":float(pos[0]),"members":{str(k):float(v) for k,v in data[topic].items()}}
        reference[name]=answers
        plt.close("all")
    (out/"threshold-reference.json").write_text(json.dumps(reference,allow_nan=False)+"\n")


def read(path):
    with path.open(newline="") as f:return list(csv.DictReader(f,delimiter="\t"))


def jar_sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(2*1024*1024),b""):h.update(b)
    return h.hexdigest()


def compare(original_dir,jar,out):
    reference=json.loads((original_dir/"threshold-reference.json").read_bytes())
    out.mkdir(parents=True,exist_ok=False)
    measured={}
    for name,target,method,smooth,ntop,bins in case_list():
        dest=out/name
        args=["java","-jar",str(jar),"pycistopic","binarize","--matrix",str(original_dir/(target+".tsv")),
              "--target",target,"--method",method,"--smooth",str(smooth).lower(),"--ntop",str(ntop),"--nbins",str(bins),"--out",str(dest)]
        with (out/(name+".log")).open("w") as log:subprocess.run(args,stdout=log,stderr=subprocess.STDOUT,check=True)
        cuts=read(dest/"results/thresholds.tsv");members=read(dest/"results/members.tsv")
        expected=reference[name]
        assert [v["topic"] for v in cuts]==list(expected)
        delta_thr=delta_score=0.0
        topics={}
        for c in cuts:
            t=c["topic"];e=expected[t]
            cutoff=float(c["threshold"])
            assert math.isclose(cutoff,e["threshold"],rel_tol=1e-11,abs_tol=1e-12),(name,t,"threshold",cutoff,e["threshold"])
            delta_thr=max(delta_thr,abs(cutoff-e["threshold"]))
            matched=[v for v in members if v["topic"]==t];d={v["feature"]:float(v["score"]) for v in matched}
            assert len(d)==len(matched)==int(c["selected"]) and d.keys()==e["members"].keys(),(name,t,d.keys()^e["members"].keys(),cutoff)
            assert list(d.values())==sorted(d.values(),reverse=True)
            for f,val in d.items():
                orig=e["members"][f]
                assert math.isclose(val,orig,rel_tol=1e-11,abs_tol=1e-13),(name,t,f,val,orig)
                delta_score=max(delta_score,abs(val-orig))
            topics[t]={"original_threshold":e["threshold"],"selected":len(d)}
        measured[name]={"target":target,"method":method,"smooth":smooth,"ntop":ntop,"nbins":bins,"topics":topics,
                        "matched_members":len(members),"max_threshold_error":delta_thr,"max_score_error":delta_score}
    (out/"ORIGINAL-BINARIZATION.json").write_text(json.dumps({"jar_sha256":jar_sha(jar),"cases":measured},indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=["original","compare"]);parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--jar",type=Path);parser.add_argument("--original",type=Path)
    args=parser.parse_args()
    if args.action=="original":original(args.out)
    else:compare(args.original,args.jar,args.out)
