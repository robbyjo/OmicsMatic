"""Run true Cellpose 3.0 CPU inference and compare paired R021 image and mask fields."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment
from skimage.segmentation import expand_labels
import tifffile


def dense(labels):
    ids = np.unique(labels)
    ids = np.union1d(np.array([0],dtype=labels.dtype),ids)
    return np.searchsorted(ids,labels)


def compare(deposit,model):
    a,b = dense(deposit),dense(model)
    n,m=int(a.max()),int(b.max())
    tab=np.bincount((a*(m+1)+b).ravel(),minlength=(n+1)*(m+1)).reshape(n+1,m+1)
    union=tab[1:,:].sum(axis=1)[:,None]+tab[:,1:].sum(axis=0)[None,:]-tab[1:,1:]
    iou=np.divide(tab[1:,1:],union,out=np.zeros_like(union,dtype=float),where=union>0)
    nonzero=int(np.count_nonzero(a)+np.count_nonzero(b))
    result={"deposited_labels":n,"predicted_labels":m,
            "foreground_dice":2*np.count_nonzero((a>0)&(b>0))/nonzero if nonzero else None}
    for threshold in (.5,.75):
        if min(n,m):
            row,col=linear_sum_assignment(-(iou>=threshold).astype(float)-iou/(2*min(n,m)))
            tp=int(np.sum(iou[row,col]>=threshold))
        else:
            tp=0
        result[str(threshold)]={"tp":tp,"fp":m-tp,"fn":n-tp,"ap":tp/(n+m-tp) if n+m-tp else None}
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fields",required=True,type=Path)
    p.add_argument("--weights",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--model",required=True,choices=("cyto2","cyto3","nuclei"))
    args=p.parse_args()
    import os
    os.environ["CELLPOSE_LOCAL_MODELS_PATH"] = str(args.weights.resolve().parent)
    import torch
    from cellpose import models,metrics
    from importlib.metadata import version
    assert version("cellpose")=="3.0"
    torch.set_num_threads(2)
    torch.set_num_interop_threads(1)
    model=models.CellposeModel(gpu=False,model_type=args.model)
    assert Path(model.pretrained_model).resolve()==args.weights.resolve(), model.pretrained_model
    scores={}
    for field in sorted(args.fields.iterdir()):
        image=tifffile.imread(str(field/"raw.tif"))
        deposit=tifffile.imread(str(field/"label.tif"))
        masks,_,_=model.eval(image,diameter=70,channels=[0,0],normalize=True,
                             flow_threshold=.4,cellprob_threshold=0,min_size=15,do_3D=False)
        output=args.out/field.name
        output.mkdir(parents=True,exist_ok=True)
        for name,mask in (("raw",masks),("expanded10",expand_labels(masks,distance=10))):
            tifffile.imwrite(str(output/(name+".tif")),mask.astype(np.uint16),photometric="minisblack",metadata=None)
            value=compare(deposit,mask)
            ap,tp,fp,fn=metrics.average_precision(dense(deposit),dense(mask),threshold=[.5,.75])
            for i,t in enumerate((.5,.75)):
                s=value[str(t)]
                assert (s["tp"],s["fp"],s["fn"])==(tp[i],fp[i],fn[i])
                assert abs(s["ap"]-ap[i])<1e-6
            scores[field.name+"-"+name]=value
        print(field.name,scores[field.name+"-raw"]["predicted_labels"],flush=True)
    (args.out/"scores.json").write_text(json.dumps(scores,indent=2,sort_keys=True)+"\n",encoding="utf8")


if __name__=="__main__":
    main()
