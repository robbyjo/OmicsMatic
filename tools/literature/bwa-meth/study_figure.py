"""Read aggregate color-class counts independently from the two branches in published P174 Fig. 6."""
import argparse,hashlib,json
from collections import Counter
from pathlib import Path
import numpy as np
from PIL import Image
from scipy.ndimage import label

def analyze(path):
    im=np.asarray(Image.open(path).convert("RGB")).astype(float)
    assert im.shape==(702,736,3)
    # Below the root bifurcation and above the annotation stripe, each branch is connected.
    tree=im[7:138,:722]
    reconciled=[]
    for threshold in [185,205,225,240,250]:
        mask=(tree.max(axis=2)<threshold)&(np.ptp(tree,axis=2)<36)
        labs,_=label(mask,structure=np.ones((3,3)))
        result=[]
        for trunk in [110,286]:
            component=next(x for x in labs[0,trunk-1:trunk+2] if x)
            tip_pixels=np.where(labs[-2]==component)[0]
            runs=np.split(tip_pixels,np.where(np.diff(tip_pixels)>1)[0]+1)
            tips=[round(float(np.mean(x))) for x in runs]
            colors=Counter()
            for x in tips:
                r,g,b=np.median(im[139:142,x],axis=0)
                if max(r,g,b)-min(r,g,b)<15:group="control"
                elif g-b>60 and r-b>65:group="pLoF"
                elif r-g>25:group="missense"
                else:raise ValueError("Ambiguous source color")
                colors[group]+=1
            result.append(dict(leaves=len(tips),colors=dict(colors)))
        reconciled.append(result)
    assert all(x==reconciled[0] for x in reconciled)
    assert [x["leaves"] for x in reconciled[0]]==[8,21]
    return dict(status="PASS",source_figure="https://pmc-oa-opendata.s3.amazonaws.com/PMC12824617.1/gr6.jpg",
                source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),pixels=[736,702],color_threshold_sensitivity=[185,205,225,240,250],
                primary_branches=reconciled[0],scope="Followed the printed dendrogram and classified the color strip on 29 leaves. No names or individual methylation measurements were exported. The heatmap does not supply the underlying participant-by-region matrix.")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("directory",type=Path);r=p.parse_args().directory
    (r/"STUDY-FIGURE.json").write_text(json.dumps(analyze(r/"gr6.jpg"),indent=2)+"\n")
