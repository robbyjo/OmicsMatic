"""Compare packaged results with direct StarDist API calls on the pinned public inputs."""
import argparse
import json
from pathlib import Path
import zipfile
import cv2
import numpy as np
from scipy.sparse import load_npz
import tifffile
from csbdeep.utils import normalize
from stardist.models import StarDist2D, StarDist3D
from stardist.matching import matching

def check_table(out, labels):
    ids,sizes=np.unique(labels[labels>0],return_counts=True)
    table=np.loadtxt(out/"objects.tsv",skiprows=1,dtype=np.int64,ndmin=2)
    np.testing.assert_array_equal(table,np.column_stack([ids,sizes]))
    assert len(ids)>0
    return int(len(ids)),int(sizes.sum())

def model(root,name,dim):
    folder=root/"direct-models"/name
    folder.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(root/"references"/("python_"+name+".zip")) as z:
        for f in ("config.json","thresholds.json","weights_best.h5"):
            if not (folder/f).is_file():
                (folder/f).write_bytes(z.read(f))
    cls=StarDist3D if dim==3 else StarDist2D
    return cls(None,name=name,basedir=str(folder.parent))

def plane(root,case,im,name,prob,nms,blocks):
    net=model(root,name,2)
    image=cv2.cvtColor(cv2.imread(str(im)),cv2.COLOR_BGR2RGB)
    gray=name=="2D_versatile_fluo"
    if gray:
        image=cv2.cvtColor(image,cv2.COLOR_RGB2GRAY)
    image=image.astype(np.float16)
    low,high=np.percentile(image,[3,99.8])
    x=(image-low)/(high-low+1e-20)
    kw={} if nms is None else {"nms_thresh":nms}
    labels,_=net.predict_instances_big(x,axes="YX" if gray else "YXC",block_size=blocks,
                        min_overlap=128,context=128,prob_thresh=prob,**kw)
    out=root/"runs"/case/"results"
    got=load_npz(out/"labels.npz").toarray()
    np.testing.assert_array_equal(got,labels)
    count,fg=check_table(out,labels)
    summary=json.loads((out/"summary.json").read_text())
    assert (summary["objects"],summary["foreground_pixels"])==(count,fg)
    result=dict(shape=list(labels.shape),compared=int(labels.size),mismatches=0,objects=count,foreground=fg,
                probability=prob,nms=net.thresholds.nms if nms is None else nms,block_size=blocks)
    if gray:
        truth=tifffile.imread(root/"references/mask2d.tif")
        result["ground_truth_iou_0_5"]=matching(truth,labels,thresh=0.5)._asdict()
    return result

def volume(root,case,net,prob=None):
    x=normalize(tifffile.imread(root/"references/img3d.tif"),1,99.8)
    labels,details=net.predict_instances(x,axes="ZYX",prob_thresh=prob)
    out=root/"runs"/case/"results"
    np.testing.assert_array_equal(labels,tifffile.imread(out/"labels.tif"))
    differences={}
    with np.load(out/"detections.npz") as saved:
        for field in ("points","dist","prob"):
            np.testing.assert_allclose(details[field],saved[field],atol=1e-6,rtol=1e-6)
            differences[field]=float(np.max(np.abs(details[field]-saved[field]),initial=0))
    count,fg=check_table(out,labels)
    return dict(shape=list(labels.shape),compared=int(labels.size),mismatches=0,objects=count,foreground=fg,
        max_detection_difference=differences,ground_truth_iou_0_5=matching(tifffile.imread(root/"references/mask3d.tif"),labels,thresh=0.5)._asdict())

def main():
    p=argparse.ArgumentParser()
    p.add_argument("root",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    r=a.root.resolve()
    results={}
    for case,im,name,prob,nms,bs in [
        ("adrenal-male","controls/GSM8874474-0.5.png","2D_versatile_he",0.01,None,1024),
        ("adrenal-female","controls/GSM8874475-0.5.png","2D_versatile_he",0.01,None,1024),
        ("lung-he","controls/GSM8874474-0.38.png","2D_versatile_he",0.1,0.1,768),
        ("lung-gex","controls/fluorescence-8bit.png","2D_versatile_fluo",0.1,0.1,512)]:
        results[case]=plane(r,case,r/im,name,prob,nms,bs)
    results["demo"]=volume(r,"demo",model(r,"3D_demo",3))
    training=r/"runs/train/results"
    custom=StarDist3D(None,name="model",basedir=str(training))
    results["custom"]=volume(r,"custom",custom,0.2)
    history=json.loads((training/"history.json").read_text())
    assert len(history["loss"])==len(history["val_loss"])==2
    assert all(np.all(np.isfinite(values)) for values in history.values())
    results["train"]=dict(training_and_validation_epochs=2,history=history,
            volumes=json.loads((training/"summary.json").read_text())["volumes"])
    a.output.write_text(json.dumps(results,indent=2,default=lambda x:x.item())+"\n")

if __name__=="__main__":
    main()
