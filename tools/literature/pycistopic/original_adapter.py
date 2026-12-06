"""Compare upstream pycisTopic threshold dispatch, including AUCell, with independent original calls."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace
from original_binarization import matrices, jar_sha, read

SCENARIOS=[("region","otsu",True),("region","yen",False),("region","ntop",False),("cell","li",True),
           ("region","aucell",False),("cell","aucell",False)]


def original(out):
    import pandas as pd
    from pycisTopic.topic_binarization import binarize_topics
    out.mkdir(parents=True,exist_ok=False)
    regions,cells=matrices()
    origin={}
    for target,method,smooth in SCENARIOS:
        model=SimpleNamespace(topic_region=regions,cell_topic=cells.T,topic_ass=pd.DataFrame(index=range(3)))
        frame=regions if target=="region" else cells
        frame.to_csv(out/(target+".tsv"),sep="\t",index_label=target,float_format="%.17g")
        groups=binarize_topics(SimpleNamespace(selected_model=model),target=target,method=method,smooth_topics=smooth,ntop=5,nbins=100)
        origin[target+"-"+method]={t:{name:float(v) for name,v in table[t].items()} for t,table in groups.items()}
    (out/"members.json").write_text(json.dumps(origin,allow_nan=False)+"\n")


def compare(ref,jar,out):
    out.mkdir(parents=True,exist_ok=False)
    origin=json.loads((ref/"members.json").read_bytes());result={}
    for target,method,smooth in SCENARIOS:
        key=target+"-"+method;dst=out/key
        cmd=[os.environ.get("OMICSMATIC_JAVA","java"),"-jar",str(jar),"pycistopic","binarize-upstream","--matrix",str(ref/(target+".tsv")),
             "--target",target,"--method",method,"--smooth",str(smooth).lower(),"--ntop","5","--nbins","100",
             "--python",sys.executable,"--out",str(dst)]
        with (out/(key+".log")).open("w") as log:subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
        rows=read(dst/"results/members.tsv");e=origin[key];err=0.0
        for t,w in e.items():
            actual={v["feature"]:float(v["score"]) for v in rows if v["topic"]==t}
            assert actual.keys()==w.keys(),(key,t,actual.keys()^w.keys())
            for f,v in actual.items():
                assert math.isclose(v,w[f],rel_tol=1e-11,abs_tol=1e-13),(key,t,f,v,w[f])
                err=max(err,abs(v-w[f]))
        result[key]={"topics":len(e),"matched_members":len(rows),"max_score_error":err}
    (out/"ORIGINAL-UPSTREAM-BINARIZATION.json").write_text(json.dumps({"jar_sha256":jar_sha(jar),"cases":result},indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("action",choices=["original","compare"])
    p.add_argument("--out",type=Path,required=True);p.add_argument("--original",type=Path);p.add_argument("--jar",type=Path)
    a=p.parse_args()
    if a.action=="original":original(a.out)
    else:compare(a.original,a.jar,a.out)
